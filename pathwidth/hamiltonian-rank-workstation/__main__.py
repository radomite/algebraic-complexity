"""Parallel, resumable Hamiltonian matching-rank experiments over F5."""
import argparse
import fcntl
import hashlib
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import threading
import time
import zipfile

GIB = 1024**3
KNOWN = {"ordinary12": (6, 0, 9890), "holes10": (5, 4, 2355)}
TARGETS = {"holes16": (8, 4, None), "ordinary18": (9, 0, None)}
CASES = {**KNOWN, **TARGETS}
SHORT = [1, 0, 3, 1, 15, 15, 105, 190, 945, 2355, 9890, 29095,
         112125, 359360, 1325740]


def source():
    script = Path(sys.argv[0])
    if script.is_file() and zipfile.is_zipfile(script):
        with zipfile.ZipFile(script) as archive:
            return archive.read("rank.cpp")
    return Path(__file__).with_name("rank.cpp").read_bytes()


def cpus():
    available = len(os.sched_getaffinity(0))
    try:
        quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()
        if quota != "max":
            available = min(available, max(1, math.ceil(int(quota)/int(period))))
    except OSError:
        pass
    return available


def memory():
    with open("/proc/meminfo") as f:
        available = next(int(line.split()[1])*1024 for line in f if line.startswith("MemAvailable:"))
    try:
        limit = Path("/sys/fs/cgroup/memory.max").read_text().strip()
        current = int(Path("/sys/fs/cgroup/memory.current").read_text())
        if limit != "max":
            available = min(available, max(0, int(limit)-current))
    except OSError:
        pass
    return int(0.78*available)


def characters(p, holes):
    for w in range(p+1):
        a, b = w//2, (p-w)//2
        groups = a+b
        flips = (1 << (2*a))-1
        if w%2:
            flips |= 1 << (2*groups)
        for i in range(a+1):
            for j in range(b+1):
                exchange = (1 << i)-1 | (((1 << j)-1) << a)
                chi = flips | (exchange << p) | (32768 if holes else 0)
                yield groups, chi, math.comb(p,w)*math.comb(a,i)*math.comb(b,j)


def size(p, holes):
    return math.comb(2*p,holes)*math.prod(range(1,2*p-holes,2))


def records(directory, name):
    p,h,_ = CASES[name]
    expected = {chi: (g,m) for g,chi,m in characters(p,h)}
    best = {}
    fulls = {}
    lower,upper = 0,size(p,h)
    for path in directory.glob(name+"/cap-*/group-*/*.rank"):
        v = list(map(int,path.read_text().split()))
        if len(v) != 8:
            raise ValueError("invalid checkpoint " + str(path))
        sites,holes,cap,chi,m,d,full,r = v
        if (sites!=2*p or holes!=h or cap<0 or chi not in expected or
                expected[chi]!=(int(path.parent.name[6:]),m) or
                chi!=int(path.stem) or cap!=int(path.parent.parent.name[4:]) or
                d!=(min(cap,full) if cap else full) or not 0<=r<=d<=full):
            raise ValueError("inconsistent checkpoint " + str(path))
        if chi in fulls and fulls[chi]!=full:
            raise ValueError("inconsistent block dimension " + str(path))
        fulls[chi]=full
        lo,hi=best.get(chi,(0,full))
        best[chi]=(max(lo,r),min(hi,r+2*(full-d)))
        if best[chi][0]>best[chi][1]:
            raise ValueError("inconsistent ranks " + str(path))
    complete=0
    for chi,(lo,hi) in best.items():
        m=expected[chi][1]
        lower+=m*lo
        upper-=m*(fulls[chi]-hi)
        complete+=int(lo==hi)
    if len(fulls)==len(expected) and sum(expected[k][1]*d for k,d in fulls.items())!=size(p,h):
        raise ValueError(name+" character dimensions do not add up")
    by_weight=[0]*(p+1)
    for chi,(lo,_) in best.items():
        weight=bin(chi & ((1 << p)-1)).count("1")
        by_weight[weight]+=expected[chi][1]*lo
    return lower,upper,complete,len(expected),by_weight


def complement_bounds():
    # P encodes the actual SO5 module V P(V) in the split representation ring.
    # A tensor product represented by x P Q contains exactly <x P Q,S>
    # split copies of V whenever all the needed return counts are known.
    v = [1]
    def product(p,q):
        coeff=[0]*(len(p)+len(q))
        for i,a in enumerate(p):
            for j,b in enumerate(q):
                coeff[i+j+1]+=a*b
        return coeff
    def strip(p,q):
        coeff=product(p,q)
        if len(coeff)>len(SHORT):
            raise ValueError("unknown moment in an exact complement")
        count=sum(a*b for a,b in zip(coeff,SHORT))
        if count<0:
            raise ValueError("negative split multiplicity")
        coeff[0]-=count
        return coeff
    d=strip(v,strip(v,v))
    residual=d
    for _ in range(3):
        residual=strip(d,residual)
    # W4 has degree 11. At time 15 test V^4 W4 after three exact removals.
    branch=residual
    for _ in range(3):
        branch=strip(v,branch)
    odd=product(v,branch)
    # W5 has degree 14. At time 16 the coefficient of the unknown S15 is zero.
    even=product(v,product(v,strip(d,residual)))
    if len(odd)!=16 or len(even)!=17 or odd[-1]!=1 or even[-2:]!=[0,1]:
        raise ValueError("invalid complement certificate")
    return tuple(-sum(a*b for a,b in zip(poly,SHORT)) for poly in [odd,even])


def return_bound(odd,even):
    first=[0]
    for n in range(1,len(SHORT)):
        first.append(SHORT[n]-sum(first[i]*SHORT[n-i] for i in range(1,n)))
    previous=list(SHORT)
    for n,known in [(15,odd),(16,even)]:
        via=sum(first[i]*previous[n-i] for i in range(1,n))
        first.append(max(0,known-via))
        previous.append(max(known,via))
    # At time 16 the unknown number of returns at time 15 is multiplied by f1=0.
    scale=10**6
    low,high=2*scale,4*scale
    while high-low>1:
        mid=(low+high)//2
        mass=sum(f*(scale**i)*(mid**(16-i)) for i,f in enumerate(first))
        if mass>mid**16:
            low=mid
        else:
            high=mid
    return low,first[15:]


def report(directory,tag):
    lines=["HAMILTONIAN RANK REPORT "+tag+"  field=F5"]
    target={}
    certified=dict(zip(TARGETS,complement_bounds()))
    for name in CASES:
        lo,hi,done,total,by_weight=records(directory,name)
        if name in KNOWN:
            if done==total:
                if lo!=KNOWN[name][2] or lo!=hi:
                    raise ValueError(name+" self-check failed")
                lines.append(f"{name} verified rank={lo}")
            continue
        baseline=certified[name]
        lo=max(lo,baseline)
        if lo>hi:
            raise ValueError(name+" conflicts with the independently established lower bound")
        target[name]=lo
        status=f"exact rank={lo}" if lo==hi else f"rank interval=[{lo},{hi}]"
        lines.append(f"{name} {status}  exact signed blocks={done}/{total}")
        if any(by_weight):
            lines.append("  measured rank contributions by flip weight 0.."+str(len(by_weight)-1)+" = "+",".join(map(str,by_weight)))
    rate,first=return_bound(target["holes16"],target["ordinary18"])
    lines.append(f"certified first returns at 15,16 >= {first[0]},{first[1]}")
    lines.append(f"certified rho_5 > {rate//10**6}.{rate%10**6:06d} (first-return method)")
    return "\n".join(lines)


def save_report(directory,tag):
    content=report(directory,tag)
    tmp=directory/"REPORT.txt.tmp"
    tmp.write_text(content+"\n")
    tmp.replace(directory/"REPORT.txt")
    return content


def duration(s):
    return f"{s:.0f}s" if s<90 else (f"{s/60:.1f} min" if s<5400 else f"{s/3600:.1f} h")


class TimeBudget(Exception):
    pass


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=Path("hamiltonian-rank-results"))
    parser.add_argument("--target",choices=["both",*TARGETS],default="both")
    parser.add_argument("--cpus",type=int,help="default: all CPUs available to this process")
    parser.add_argument("--memory-gib",type=float,help="working memory budget; default 78%% of available RAM")
    parser.add_argument("--hours",type=float,help="stop after this many wall-clock hours; rerun to resume")
    parser.add_argument("--batch-blocks",type=int,help="limit signed blocks per batch for more frequent checkpoints")
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--estimate-only",action="store_true",help="sample the target matrices and exit")
    modes.add_argument("--report",action="store_true",help="print current results, including during a run")
    modes.add_argument("--minors-only",action="store_true",help="finish the quick target minors and save certified intervals")
    modes.add_argument("--smoke-test",action="store_true",help="compile and reproduce two known ranks")
    args=parser.parse_args()
    if not sys.platform.startswith("linux"):
        parser.error("use Linux or WSL2 with Python 3.8+ and g++ with OpenMP")
    if any(x is not None and (not math.isfinite(x) or x<=0) for x in
           [args.cpus,args.memory_gib,args.hours,args.batch_blocks]):
        parser.error("resource limits must be positive")
    code=source()
    tag=hashlib.sha256(code).hexdigest()[:12]
    directory=args.out.resolve()
    directory.mkdir(parents=True,exist_ok=True)
    schema=directory/"worker-version"
    if schema.exists() and schema.read_text().strip()!=tag:
        parser.error("these results use a different worker version; select another --out directory")
    if args.report:
        print(report(directory,tag))
        return
    lock=(directory/"run.lock").open("a")
    try:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError:
        parser.error("a run in this output directory is active; use --report to inspect it")
    schema.write_text(tag+"\n")
    jobs=args.cpus or cpus()
    ram=int(args.memory_gib*GIB) if args.memory_gib else memory()
    env={**os.environ,"OMP_NUM_THREADS":str(jobs),"OMP_DYNAMIC":"FALSE",
         "HC_BATCH_BLOCKS":str(args.batch_blocks or 1000)}
    log=(directory/"run.log").open("a",buffering=1)
    def say(msg):
        print(msg,flush=True)
        print(msg,file=log)
    say(f"Using {jobs} CPUs, {ram/GIB:.2f} GiB working budget. Output {directory}")
    stop=time.monotonic()+args.hours*3600 if args.hours else None
    estimates=[]
    def worker(command,on_line):
        remaining=stop-time.monotonic() if stop else None
        if remaining is not None and remaining<=0:
            raise TimeBudget
        with subprocess.Popen(command,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                              env=env,text=True,bufsize=1) as proc:
            timer=threading.Timer(remaining,proc.terminate) if remaining is not None else None
            if timer:
                timer.start()
            try:
                for line in proc.stdout:
                    print(line.rstrip(),file=log)
                    on_line(line.strip())
                result=proc.wait()
            except BaseException:
                proc.terminate()
                raise
            finally:
                if timer:
                    timer.cancel()
            if result:
                if stop and time.monotonic()>=stop:
                    raise TimeBudget
                raise RuntimeError(f"worker exited with status {result}; see {directory/'run.log'}")
    src=directory/"rank.cpp"
    src.write_bytes(code)
    # Recompile on each invocation so the checkpoint directory can move between CPUs.
    compiler=shlex.split(os.environ.get("CXX","g++"))
    if not shutil.which(compiler[0]):
        parser.error("install g++ with OpenMP, or set CXX to an OpenMP-enabled compiler")
    exe=directory/"rank-worker"
    started=time.monotonic()
    try:
        worker([*compiler,"-std=c++17","-O3","-march=native","-fopenmp",str(src),"-o",str(exe)],say)
        cal=[]
        def read_cal(line):
            if line.startswith("CAL "):
                _,wall,rank=line.split()
                if int(rank)<1528:
                    raise RuntimeError("dense calibration matrix rank unexpectedly low")
                cal.append(float(wall))
            elif line:
                say(line)
        worker([str(exe),"calibrate"],read_cal)
        if not cal:
            raise RuntimeError("missing calibration")
        say(f"Dense 1,536-square elimination took {cal[0]:.2f}s.")
        def stage(name,cap,estimate):
            p,h,known=CASES[name]
            label=f"{name} / "+(f"principal minors up to {cap}" if cap else "full signed blocks")
            cfg=list(characters(p,h))
            base=directory/name/("cap-"+str(cap))
            groups=sorted({g for g,_,_ in cfg})
            # Store each matching once plus its sign. Orbit sizes are powers of two.
            # Allow extra room for group metadata, block indexes, vectors and allocator overhead.
            reserve=(size(p,h)*24+160*1024**2)
            budget=ram-reserve
            if budget<=0:
                raise RuntimeError(f"{name} needs more RAM: working budget {ram/GIB:.2f} GiB, orbit allowance {reserve/GIB:.2f} GiB")
            bounds=[0.,0.]
            for g in groups:
                out=base/("group-"+str(g))
                out.mkdir(parents=True,exist_ok=True)
                if all((out/(str(c)+".rank")).exists() for group,c,_ in cfg if group==g):
                    continue
                say(f"{label}, interchange count {g}")
                def line(s):
                    parts=s.split()
                    if not parts:
                        return
                    if parts[0]=="EST":
                        build,elim=map(float,parts[1:3])
                        bounds[0]+=build; bounds[1]+=elim
                        say(f"  {parts[3]} blocks, {parts[4]} MiB. Sampled matrix build {duration(build)}, cubic elimination estimate {duration(elim)}.")
                    elif parts[0]=="RANK":
                        save_report(directory,tag)
                    elif parts[0]=="PROGRESS":
                        k,n=map(int,parts[1:3])
                        say(f"  Matrix build {100*k*(k+1)/(n*(n+1)):.1f}% by orbit-pair count, elapsed {duration(float(parts[3]))}.")
                    elif parts[0]=="BUILT":
                        say("  Matrix built in "+duration(float(parts[1]))+". Eliminating and checkpointing blocks.")
                    elif parts[0]!="GROUP":
                        say(s)
                worker([str(exe),*map(str,[p,h,g,cap,budget,int(estimate),cal[0],out])],line)
            if estimate:
                estimates.append((label,sum(bounds)))
            else:
                lo,hi,done,total,by_weight=records(directory,name)
                if not cap and (lo!=hi or done!=total or (known is not None and lo!=known)):
                    raise RuntimeError(f"{name}: incomplete or incorrect full-rank total")
                say(f"{label} complete. Rank interval [{lo}, {hi}].")
        for name in KNOWN:
            stage(name,0,False)
        targets=list(TARGETS) if args.target=="both" else [args.target]
        if not args.smoke_test:
            for name in targets:
                stage(name,1024,args.estimate_only)
            if not args.minors_only:
                for name in targets:
                    stage(name,0,args.estimate_only)
        if estimates:
            for label,val in estimates:
                say(f"Estimated remaining {label}: {duration(val)}")
            say(f"Total model estimate {duration(sum(x for _,x in estimates))}. Allow for cache, memory bandwidth, rank profile and other load.")
    except TimeBudget:
        say("Wall-clock budget reached. Finished blocks are saved. The interrupted batch will be rebuilt on resume.")
    except KeyboardInterrupt:
        say("Interrupted. Finished blocks are saved.")
    finally:
        say(save_report(directory,tag))
        say(f"Elapsed {duration(time.monotonic()-started)}. Paste {directory/'REPORT.txt'}.")
        lock.close()
        log.close()


if __name__=="__main__":
    try:
        main()
    except (OSError, RuntimeError, ValueError) as error:
        sys.exit(str(error))
