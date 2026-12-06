"""Exact lower bound kappa <= P(t)/t^2 on [-1,1] via Bernstein coefficients of q(u)=P/t^2 in u=t^2,
with bisection. Usage: kappa.py PHI1,...  KAPPA"""
import sys
from fractions import Fraction as F
from math import comb
phi = [F(p) for p in sys.argv[1].split(',')]; k = F(sys.argv[2])
q = [phi[0] - k] + phi[1:]            # coefficients of q(u)-kappa in u
d = len(q) - 1
b = [sum(F(comb(i, j), comb(d, j)) * q[j] for j in range(i + 1)) for i in range(d + 1)]
def split(b):
    L, R, v = [], [], b[:]
    for i in range(len(b)):
        L.append(v[0]); R.append(v[-1]); v = [(x + y) / 2 for x, y in zip(v, v[1:])]
    return L, R[::-1]
todo, boxes = [(b, 0)], 0
while todo:
    c, lev = todo.pop()
    if min(c) >= 0: boxes += 1; continue
    if c[0] < 0 or c[-1] < 0 or lev > 40: raise SystemExit(f'FAIL at level {lev}')
    todo += [(h, lev + 1) for h in split(c)]
print(f'P(t) >= {k} t^2 on [-1,1] certified, {boxes} boxes')
