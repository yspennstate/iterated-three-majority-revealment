"""Exact check of  a*P(m) <= b*(P(x)+P(y)+P(z)) + cross*(xy+yz+zx)  on [-1,1]^3,
m=(x+y+z-xyz)/2, P(t)=sum_j phi_j t^(2j), using the integer Bernstein verifier
code/ordered_lower.py (imported unchanged).  Input: rationals r=a/b, cross/... .
Usage: verify_deep.py R CROSS PHI1,PHI2,...   (P(m) <= (1/R) sum P + CROSS*B, i.e. CROSS = lam/R)"""
import sys, os
from fractions import Fraction as F
from math import lcm
from itertools import product
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ordered_lower as ol

def integer_params(R, cross, phi):
    # R*P(m) <= sum P + R*cross*B.  Clear denominators.
    R, cross, phi = F(R), F(cross), [F(p) for p in phi]
    L = lcm(*(p.denominator for p in phi), (R * cross).denominator, R.denominator)
    P = [int(p * L) for p in phi]
    a = R * 1; b = F(1)
    # a*L*P(m) <= b*L*sumP + R*cross*L*B; scale by R.denominator
    s = R.denominator
    parent, children, cr = int(R * s), s, R * cross * L * s
    assert cr.denominator == 1
    return parent, children, int(cr), tuple(P)

if __name__ == '__main__':
    R, cross, phi = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
    params = integer_params(R, cross, phi)
    print('parent', params[0], 'children', params[1], 'cross', params[2])
    print('P coefficients', params[3])
    assert sum(F(p) for p in phi) == 1, 'P(1) must be 1'
    for s, t in product([1, -1], repeat=2):
        degree, leaves, depth = ol.certify(ol.monomials(s, t, *params))
        print(f'signs {s:+},{t:+} | degree {degree} | {leaves} boxes | depth {depth}', flush=True)
    print('CERTIFIED')
