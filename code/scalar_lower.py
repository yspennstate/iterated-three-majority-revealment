"""Exact check of a polynomial inequality for the three child posterior means.

The proof uses rational numbers to initialize the cube, then integer Bernstein
coefficients throughout subdivision. No fitted table is an input.
"""
import argparse
import itertools
import math
from fractions import Fraction as F


def inverse_evaluation_matrix(degree):
    # The integer matrix maps Bernstein coefficients to degree^degree times
    # the values at 0,1/degree,...,1. Invert it up to one positive factor.
    d=degree
    rows=[[F(math.comb(d,j)*i**j*(d-i)**(d-j)) for j in range(d+1)]
          +[F(int(i==j)) for j in range(d+1)] for i in range(d+1)]
    for i in range(d+1):
        pivot=next(k for k in range(i,d+1) if rows[k][i])
        rows[pivot], rows[i]=rows[i],rows[pivot]
        factor=rows[i][i]
        rows[i]=[v/factor for v in rows[i]]
        for k in range(d+1):
            if k!=i:
                factor=rows[k][i]
                rows[k]=[v-factor*w for v,w in zip(rows[k],rows[i])]
    inv=[r[d+1:] for r in rows]
    multiple=math.lcm(*(a.denominator for r in inv for a in r))
    return [[int(multiple*a) for a in r] for r in inv]


def map_lines(net, matrix, axis):
    # Apply a matrix along one tensor coordinate.
    n=len(matrix)
    if axis==0:
        return [[[sum(row[h]*net[h][j][k] for h in range(n))
                  for k in range(n)] for j in range(n)] for row in matrix]
    if axis==1:
        return [[[sum(row[h]*net[i][h][k] for h in range(n))
                  for k in range(n)] for row in matrix] for i in range(n)]
    return [[[sum(row[h]*net[i][j][h] for h in range(n))
              for row in matrix] for j in range(n)] for i in range(n)]


def check(c, cross, coefficients, core=F(1,32)):
    assert sum(coefficients)==1 and 0<c<F(4,9)
    d=2*len(coefficients)
    ids=range(d+1)
    p0=coefficients[0]
    def phi(x):
        return sum(p*x**(2*j) for j,p in enumerate(coefficients,1))
    # Inside the core use an ordinary quadratic bound so that mixed power
    # coefficients at the common zero at the origin need no special sign.
    assert 0 < core <= 1
    M=(3*core+core**3)/2
    assert 0 < cross <= p0/2
    small=p0*(F(3,4)-c+core**2/2+core**4/12)-cross
    small+=sum(abs(p)*(M**(2*j-2)*(3+core**2)**2/12+c*core**(2*j-2))
               for j,p in enumerate(coefficients[1:],2))
    assert small<=0, small
    inv=inverse_evaluation_matrix(d)
    # The two half-interval de Casteljau matrices, scaled by 2^d.
    left=[[math.comb(i,j)*2**(d-i) if j<=i else 0 for j in ids] for i in ids]
    right=[r[::-1] for r in left[::-1]]
    def initial(sign):
        samples=[]
        for i,j,k in itertools.product(ids,repeat=3):
            x,y,z=F(i,d),F(j,d),sign*F(k,d)
            m=(x+y+z-x*y*z)/2
            samples.append(c*(phi(x)+phi(y)+phi(z))+cross*(x*y+x*z+y*z)-phi(m))
        denom=math.lcm(*(v.denominator for v in samples))
        vals=iter([int(v*denom) for v in samples])
        net=[[[next(vals) for _ in ids] for _ in ids] for _ in ids]
        for axis in range(3):
            net=map_lines(net,inv,axis)
        return net
    tested=central=deepest=0
    def recurse(net,origin,level):
        nonlocal tested,central,deepest
        if all(v>=0 for slab in net for row in slab for v in row):
            tested+=1
            deepest=max(deepest,level)
            return
        width=2**level
        if max(origin)+1<=width*core:
            central+=1
            return
        assert level<14, (origin,level)
        def split(box,axis,new_origin):
            if axis==3:
                recurse(box,new_origin,level+1)
                return
            for side,mat in enumerate((left,right)):
                child=new_origin+(2*origin[axis]+side,)
                split(map_lines(box,mat,axis),axis+1,child)
        split(net,0,())
    # Permuting the three inputs and reversing all signs reduces eight
    # octants to the all-positive octant and the one-negative octant.
    for sign in (1,-1):
        recurse(initial(sign),(0,0,0),0)
    print(f'c={c}, cross={cross}, phi coefficients={coefficients}')
    print(f'{tested} boxes by coefficients; {central} by the origin bound; maximum depth {deepest}')
    print(f'expected queries >= ({1/c})^h; revealment exponent <= {1-math.log(float(1/c),3):.10f}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--c',type=F,default=F(11,25))
    parser.add_argument('--cross',type=F,default=F(8,25))
    parser.add_argument('--phi',type=lambda s: [F(x) for x in s.split(',')],
                        default=[F(16,17),F(16,17),-F(15,17)])
    parser.add_argument('--core',type=F,default=F(1,32))
    args=parser.parse_args()
    check(args.c,args.cross,args.phi,args.core)
