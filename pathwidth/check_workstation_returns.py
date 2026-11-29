"""Verify the F5 return certificate using the two user-reported exact ranks."""
from fractions import Fraction
from runpy import run_path
from pathlib import Path

driver = Path(__file__).parent / "hamiltonian-rank-workstation" / "__main__.py"
moments = run_path(str(driver))["SHORT"] + [4444924, 16045535]

def strip(p, q):
    coefficients = [0] * (len(p) + len(q))
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            coefficients[i+j+1] += a*b
    assert len(coefficients) <= len(moments)
    copies = sum(a*b for a, b in zip(coefficients, moments))
    assert copies >= 0
    coefficients[0] -= copies
    return coefficients

v = [1]
d = strip(v, strip(v, v))
w = d
for _ in range(4):
    w = strip(d, w)
w = strip(v, strip(v, w))
for shift, expected in [(1, 45901128), (2, 165614753)]:
    coefficients = [0]*shift + w
    assert coefficients[-1] == 1 and coefficients[-2] == 0
    assert -sum(a*b for a, b in zip(coefficients, moments)) == expected

returns = [0]
counts = moments + [45901128, 165614753]
for n in range(1, len(counts)):
    returns.append(counts[n] - sum(returns[i]*counts[n-i] for i in range(1,n)))
assert returns[-4:] == [1836998, 6412752, 12660255, 44851155]
v = Fraction("3.165456")
assert sum(f/v**i for i,f in enumerate(returns)) > 1
print("rho_5 > 3.165456")
