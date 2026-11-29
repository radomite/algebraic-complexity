// Exact signed orbit blocks of the one-cycle and alternating four-hole matrices.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

using Match = std::array<uint8_t,18>;
using Row = std::vector<uint8_t>;
namespace fs = std::filesystem;
constexpr unsigned exterior = 1u << 15;
unsigned bits(int n) { return (1u << n)-1; }
int pop(unsigned x) { return __builtin_popcount(x); }
int first(unsigned x) { return __builtin_ctz(x); }
long long choose(int n,int k) {
    long long v=1;
    for(int i=1;i<=k;++i) v=v*(n-i+1)/i;
    return v;
}
uint32_t matching_count(int sites) {
    uint32_t n=1;
    for(int i=1;i<sites;i+=2) n*=i;
    return n;
}

struct Orbit {
    Match rep{};
    std::array<int,4> holes{};
    std::vector<Match> elements;
    std::vector<uint16_t> signs, stabilizer;
};
struct Action { Match perm{}; uint16_t sign; };
struct Universe {
    int sites, holes;
    uint32_t count;
    std::vector<Action> group;
    std::vector<uint32_t> offsets;
    std::vector<uint64_t> seen;
    std::vector<Orbit> orbits;
    uint64_t covered=0;
    Universe(int pairs,int h,int exchanges): sites(2*pairs),holes(h),
        count(choose(sites,h)*matching_count(sites-h)),offsets(1u<<sites),
        seen((count+63)/64) {
        for(unsigned g=0;g<(1u<<(pairs+exchanges));++g) {
            Action a{};
            a.sign=g;
            for(int i=0;i<sites;++i) {
                int flip=(g>>(i/2))&1;
                int swap=(g>>(pairs+i/4))&1;
                a.perm[i]=i^flip^(2*swap);
            }
            group.push_back(a);
        }
        Match m{};
        uint32_t base=0;
        for(unsigned hmask=0;hmask<=bits(sites);++hmask) if(pop(hmask)==holes) {
            offsets[hmask]=base;
            base+=matching_count(sites-holes);
        }
        for(unsigned hmask=0;hmask<=bits(sites);++hmask) if(pop(hmask)==holes) {
            for(int i=0;i<sites;++i) m[i]=i;
            enumerate(m,bits(sites)^hmask,hmask,0);
        }
        if(covered!=count) throw std::runtime_error("orbit coverage mismatch");
        std::vector<uint64_t>().swap(seen);
    }
    uint32_t index(const Match &m,unsigned hmask) const {
        uint32_t id=0;
        unsigned free=bits(sites)^hmask;
        for(int k=sites-holes;k>0;k-=2) {
            int i=first(free),j=m[i];
            free ^= 1u<<i;
            id=id*(k-1)+pop(free&bits(j));
            free ^= 1u<<j;
        }
        return offsets[hmask]+id;
    }
    void enumerate(Match &m,unsigned free,unsigned hmask,uint32_t id) {
        if(free) {
            int k=pop(free),i=first(free),pos=0;
            free^=1u<<i;
            for(unsigned choices=free;choices;choices&=choices-1,++pos) {
                int j=first(choices);
                m[i]=j; m[j]=i;
                enumerate(m,free^(1u<<j),hmask,id*(k-1)+pos);
            }
            return;
        }
        uint32_t key=offsets[hmask]+id;
        if((seen[key/64]>>(key%64))&1) return;
        Orbit o;
        o.rep=m;
        int nh=0;
        for(unsigned h=hmask;h;h&=h-1) o.holes[nh++]=first(h);
        for(const Action &a:group) {
            Match z{};
            for(int i=0;i<sites;++i) z[a.perm[i]]=a.perm[m[i]];
            unsigned h=0,sign=a.sign;
            for(int t=0;t<nh;++t) {
                int j=a.perm[o.holes[t]];
                if(pop(h>>j)&1) sign^=exterior;
                h|=1u<<j;
            }
            uint32_t other=index(z,h);
            if(other==key) o.stabilizer.push_back(sign);
            uint64_t mask=uint64_t(1)<<(other%64);
            if(seen[other/64]&mask) continue;
            seen[other/64]|=mask;
            o.elements.push_back(z);
            o.signs.push_back(sign);
        }
        if(o.elements.size()*o.stabilizer.size()!=group.size())
            throw std::runtime_error("orbit-stabilizer mismatch");
        covered+=o.elements.size();
        orbits.push_back(std::move(o));
    }
};

struct Block {
    unsigned chi;
    long long copies;
    int dim=0,full=0;
    std::vector<int> index;
    std::vector<std::vector<uint64_t>> negatives;
    std::vector<Row> matrix;
    size_t bytes=0;
    Block(unsigned c,long long mult,const Universe &u,int cap):chi(c),copies(mult),index(u.orbits.size(),-1) {
        for(size_t i=0;i<u.orbits.size();++i) {
            const auto &o=u.orbits[i];
            if(std::any_of(o.stabilizer.begin(),o.stabilizer.end(),
                           [c](unsigned h){return __builtin_parity(c&h);})) continue;
            ++full;
            if(cap && dim>=cap) continue;
            index[i]=dim++;
            bytes+=8*((o.signs.size()+63)/64)+32;
        }
        bytes+=size_t(dim)*dim+64*dim+32*u.orbits.size();
    }
    void prepare(const Universe &u,bool allocate) {
        negatives.resize(u.orbits.size());
        for(size_t i=0;i<u.orbits.size();++i) if(index[i]>=0) {
            const auto &s=u.orbits[i].signs;
            auto &neg=negatives[i];
            neg.resize((s.size()+63)/64);
            for(size_t t=0;t<s.size();++t) if(__builtin_parity(chi&s[t]))
                neg[t/64]|=uint64_t(1)<<(t%64);
        }
        if(allocate) matrix.assign(dim,Row(dim));
    }
    void release() {
        std::vector<std::vector<uint64_t>>().swap(negatives);
        std::vector<Row>().swap(matrix);
    }
};

int compatibility(const Orbit &a,const Match &b,int sites,int holes) {
    if(!holes) {
        int v=0,length=0;
        do { v=a.rep[b[v]]; ++length; } while(v);
        return length==sites/2;
    }
    unsigned ends=0;
    int visited=0,parity=0;
    for(int start:a.holes) {
        int v=start;
        ++visited;
        while(b[v]!=v) {
            int w=b[v];
            if(a.rep[w]==w) return 0;
            v=a.rep[w]; visited+=2;
        }
        parity^=__builtin_parity(ends>>v);
        ends|=1u<<v;
    }
    return visited==sites ? (parity?-1:1) : 0;
}

// Weight by the size of the representative's orbit to obtain a symmetric
// form, differing from the operator matrix by invertible row scaling.
uint64_t pair_entries(const Universe &u,const std::vector<Block*> &batch,int i,int j,bool store) {
    bool live=false;
    for(auto b:batch) if(b->index[i]>=0 && b->index[j]>=0) { live=true; break; }
    if(!live) return 0;
    const auto &a=u.orbits[i],&o=u.orbits[j];
    // The largest supported permutation group has 8192 elements.
    std::array<uint64_t,128> hits,minus;
    const size_t words=(o.elements.size()+63)/64;
    std::fill_n(hits.begin(),words,0);
    std::fill_n(minus.begin(),words,0);
    int total=0;
    for(size_t t=0;t<o.elements.size();++t) {
        int v=compatibility(a,o.elements[t],u.sites,u.holes);
        if(v) {
            uint64_t bit=uint64_t(1)<<(t%64);
            hits[t/64]|=bit;
            if(v<0) minus[t/64]|=bit;
            total+=v;
        }
    }
    uint64_t checksum=0;
    for(Block *b:batch) {
        int r=b->index[i],c=b->index[j];
        if(r<0 || c<0) continue;
        int v=total;
        const auto &neg=b->negatives[j];
        for(size_t k=0;k<words;++k) {
            v-=2*__builtin_popcountll(hits[k]&neg[k]);
            if(u.holes) v+=4*__builtin_popcountll(minus[k]&neg[k]);
        }
        int residue=((v%5+5)*int(a.elements.size()%5))%5;
        if(store) { b->matrix[r][c]=residue; b->matrix[c][r]=residue; }
        checksum+=residue;
    }
    return checksum;
}

int rank5(std::vector<Row> &rows) {
    int n=rows.size(),rank=0;
    std::array<Row,5> table;
    for(auto &r:table) r.resize(n);
    bool active=false;
    #pragma omp parallel if(n>=768) shared(rank,active)
    {
        for(int col=0;col<n;++col) {
            #pragma omp single
            {
                int pivot=rank;
                while(pivot<n && !rows[pivot][col]) ++pivot;
                active=pivot<n;
                if(active) {
                    std::swap(rows[pivot],rows[rank]);
                    for(int m=1;m<5;++m) {
                        auto &v=table[m*rows[rank][col]%5];
                        for(int k=col;k<n;++k) v[k]=m*rows[rank][k]%5;
                    }
                    ++rank;
                }
            }
            if(active) {
                #pragma omp for schedule(static)
                for(int r=rank;r<n;++r) {
                    int m=rows[r][col];
                    if(!m) continue;
                    auto &row=rows[r];
                    const auto &v=table[m];
                    #pragma omp simd
                    for(int k=col;k<n;++k) {
                        int z=row[k]-v[k];
                        row[k]=z<0?z+5:z;
                    }
                }
            }
            // Also synchronize all workers on a skipped column.
            #pragma omp barrier
        }
    }
    return rank;
}

struct Record { int sites,h,cap,chi; long long copies; int dim,full,rank; };
bool operator==(const Record &a,const Record &b) {
    return a.sites==b.sites && a.h==b.h && a.cap==b.cap && a.chi==b.chi &&
        a.copies==b.copies && a.dim==b.dim && a.full==b.full && a.rank==b.rank;
}
std::ostream &operator<<(std::ostream &s,const Record &r) {
    return s<<r.sites<<' '<<r.h<<' '<<r.cap<<' '<<r.chi<<' '<<r.copies<<' '<<r.dim<<' '<<r.full<<' '<<r.rank;
}
int experiment(int argc,char **argv) {
    if(argc!=9) throw std::runtime_error("worker requires pairs holes groups cap matrix_budget estimate rank_seconds output");
    int p=std::stoi(argv[1]),h=std::stoi(argv[2]),g=std::stoi(argv[3]),cap=std::stoi(argv[4]);
    if(p<2 || p>9 || (h!=0 && h!=4) || g<0 || g>p/2 || cap<0)
        throw std::runtime_error("unsupported universe");
    size_t budget=std::stoull(argv[5]);
    bool estimate=std::stoi(argv[6])!=0;
    double ranksec=std::stod(argv[7]);
    fs::path dir=argv[8];
    auto file=[&](const Block &b) {return dir/(std::to_string(b.chi)+".rank");};
    double start=omp_get_wtime();
    Universe u(p,h,g);
    std::vector<Block> all;
    for(int w=0;w<=p;++w) {
        int a=w/2,b=(p-w)/2;
        if(g!=a+b) continue;
        unsigned flips=bits(2*a) | (w%2 ? 1u<<(2*g):0);
        for(int i=0;i<=a;++i) for(int j=0;j<=b;++j) {
            unsigned chi=flips|((bits(i)|(bits(j)<<a))<<p)|(h?exterior:0);
            all.emplace_back(chi,choose(p,w)*choose(a,i)*choose(b,j),u,cap);
        }
    }
    std::sort(all.begin(),all.end(),[](const Block &a,const Block &b) {
        return a.copies*a.dim>b.copies*b.dim;
    });
    std::vector<Block*> todo;
    uint64_t group_dim=0;
    for(auto &b:all) {
        group_dim+=uint64_t(b.copies)*b.full;
        if(fs::exists(file(b))) {
            Record got{};
            std::ifstream in(file(b));
            if(!(in>>got.sites>>got.h>>got.cap>>got.chi>>got.copies>>got.dim>>got.full>>got.rank)
               || !(got==Record{2*p,h,cap,int(b.chi),b.copies,b.dim,b.full,got.rank})
               || got.rank<0 || got.rank>b.dim)
                throw std::runtime_error("invalid checkpoint: "+file(b).string());
            continue;
        }
        if(b.bytes>budget) throw std::runtime_error("one signed block needs "+
            std::to_string((b.bytes>>20)+1)+" MiB of matrix budget; raise --memory-gib or use --target holes16");
        todo.push_back(&b);
    }
    std::cout<<"GROUP "<<u.orbits.size()<<" "<<all.size()<<" "<<group_dim<<" "<<omp_get_wtime()-start<<std::endl;
    for(size_t begin=0;begin<todo.size();) {
        std::vector<Block*> batch;
        size_t used=0;
        const char *limit=std::getenv("HC_BATCH_BLOCKS");
        size_t max_blocks=limit ? std::stoul(limit) : 1000;
        if(!max_blocks) throw std::runtime_error("empty batch limit");
        while(begin<todo.size() && batch.size()<max_blocks && todo[begin]->bytes<=budget-used) {
            auto *b=todo[begin++];
            batch.push_back(b); used+=b->bytes;
            b->prepare(u,!estimate);
        }
        std::vector<int> live;
        for(size_t j=0;j<u.orbits.size();++j) {
            for(const auto *b:batch) if(b->index[j]>=0) {live.push_back(j);break;}
        }
        int n=live.size();
        uint64_t count=uint64_t(n)*(n+1)/2;
        int samples=std::min<uint64_t>(count,std::max(8192,std::min(65536,omp_get_max_threads()*256)));
        std::mt19937_64 rng(5179+begin+g*13);
        std::vector<std::pair<int,int>> pairs;
        for(int k=0;k<samples;++k) {
            uint64_t z=std::uniform_int_distribution<uint64_t>(0,count-1)(rng);
            int i=int((std::sqrt(8.0*z+1)-1)/2);
            int j=z-uint64_t(i)*(i+1)/2;
            pairs.emplace_back(live[i],live[j]);
        }
        uint64_t sum=0;
        double t=omp_get_wtime();
        #pragma omp parallel for schedule(dynamic,16) reduction(+:sum)
        for(int k=0;k<samples;++k)
            sum+=pair_entries(u,batch,pairs[k].first,pairs[k].second,false);
        double sample_sec=omp_get_wtime()-t;
        double build=samples ? sample_sec*count/samples : 0;
        double eliminate=0;
        for(auto b:batch) eliminate+=ranksec*std::pow(b->dim/1536.0,3);
        std::cout<<"EST "<<build<<" "<<eliminate<<" "<<batch.size()<<" "<<(used>>20)
                 <<" "<<samples<<" "<<sum<<std::endl;
        if(!estimate) {
            double build_start=omp_get_wtime(),last=build_start;
            int stripe=std::max(1,std::min(512,int(30.0*n/std::max(1.0,build))));
            // Stripes give progress at the terminal during a long construction.
            for(int first_row=0;first_row<n;first_row+=stripe) {
                int end=std::min(first_row+stripe,n);
                #pragma omp parallel for schedule(dynamic,1)
                for(int row=first_row;row<end;++row)
                    for(int col=0;col<=row;++col)
                        pair_entries(u,batch,live[row],live[col],true);
                double now=omp_get_wtime();
                if(now-last>=45) {
                    std::cout<<"PROGRESS "<<end<<" "<<n<<" "<<now-build_start<<std::endl;
                    last=now;
                }
            }
            std::cout<<"BUILT "<<omp_get_wtime()-build_start<<std::endl;
            for(auto b:batch) {
                double before=omp_get_wtime();
                int rank=rank5(b->matrix);
                Record r{2*p,h,cap,int(b->chi),b->copies,b->dim,b->full,rank};
                fs::path path=file(*b),tmp=path.string()+".tmp";
                { std::ofstream out(tmp); out.exceptions(std::ios::badbit|std::ios::failbit); out<<r<<'\n'; out.close(); }
                fs::rename(tmp,path);
                std::cout<<"RANK "<<r<<" "<<omp_get_wtime()-before<<std::endl;
            }
        }
        for(auto b:batch) b->release();
    }
    return 0;
}
int main(int argc,char **argv) {
    try {
        if(argc==2 && std::string(argv[1])=="calibrate") {
            std::mt19937 gen(224131);
            std::vector<Row> rows(1536,Row(1536));
            for(auto &r:rows) for(auto &v:r) v=gen()%5;
            double t=omp_get_wtime();
            int rank=rank5(rows);
            std::cout<<"CAL "<<omp_get_wtime()-t<<" "<<rank<<std::endl;
            return 0;
        }
        return experiment(argc,argv);
    } catch(const std::exception &e) { std::cerr<<e.what()<<'\n'; return 1; }
}
