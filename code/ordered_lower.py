"""Exact polynomial check on the four cubes obtained by sorting magnitudes.

Use the integer polynomial P(x) and the inequality as printed in the paper.
Expand in monomials, divide out u^2, and convert to the tensor Bernstein
basis by the power-to-Bernstein identity. Subdivide at midpoints if needed.
"""
import argparse
from collections import defaultdict
from itertools import product
from math import comb, lcm


def multiply(left, right):
    result = defaultdict(int)
    for (i, j, k), v in left.items():
        for (a, b, c), w in right.items():
            result[i+a, j+b, k+c] += v*w
    return result


def monomials(s,t,parent=25,children=11,cross=136,coefficients=(16,16,-15)):
    # Let x=u, y=s*u*v, z=t*u*v*w. Then 2*m/u is the polynomial below.
    twice_mean = {(0,0,0): 1, (0,1,0): s, (0,1,1): t, (2,2,1): -s*t}
    power = {(0,0,0): 1}
    # A positive power of two clears the denominator of the parent mean.
    degree = 2*len(coefficients)
    scale = 2**degree
    result = defaultdict(int)
    for key, sign in [((0,1,0),s), ((0,1,1),t), ((0,2,1),s*t)]:
        result[key] += scale*cross*sign
    for d in range(1,degree+1):
        power = multiply(power, twice_mean)
        if d % 2:
            continue
        p = coefficients[d//2-1]
        for key in [(d-2,0,0), (d-2,d,0), (d-2,d,d)]:
            result[key] += scale*children*p
        for (i,j,k), v in power.items():
            result[i+d-2,j,k] -= 2**(degree-d)*parent*p*v
    return result


def lines(shape, axis):
    fixed_shape = [range(n) if i != axis else [0] for i,n in enumerate(shape)]
    for fixed in product(*fixed_shape):
        start = list(fixed)
        indices = []
        for k in range(shape[axis]):
            start[axis] = k
            indices.append(tuple(start))
        yield indices


def to_bernstein(polynomial, shape):
    net = polynomial
    for axis,n in enumerate(shape):
        # x^j = sum_i B_i^d(x) * binom(i,j)/binom(d,j). One common
        # positive multiple on every line clears all denominators.
        d = n-1
        scale = lcm(*(comb(d,j) for j in range(n)))
        weights = [[comb(i,j)*(scale//comb(d,j)) for j in range(i+1)]
                   for i in range(n)]
        transformed = {}
        for keys in lines(shape,axis):
            values = [net.get(key,0) for key in keys]
            for key,row in zip(keys,weights):
                transformed[key] = sum(w*v for w,v in zip(row,values))
        net = transformed
    return net


def halves(net,shape,axis):
    left,right = {},{}
    for keys in lines(shape,axis):
        values = [net[key] for key in keys]
        for i in range(len(keys)):
            scale = 2**(len(values)-1)
            left[keys[i]] = values[0]*scale
            right[keys[-1-i]] = values[-1]*scale
            values = [a+b for a,b in zip(values,values[1:])]
    return left,right


def certify(polynomial):
    shape = tuple(1+max(key[i] for key in polynomial) for i in range(3))
    todo = [((),to_bernstein(polynomial,shape))]
    leaves = deepest = 0
    while todo:
        path,net = todo.pop()
        level = len(path)
        if min(net.values()) >= 0:
            leaves += 1
            deepest = max(deepest,level)
        else:
            if level>=30:
                lo = [sum(bit*2**(-1-j) for j,bit in enumerate(path[i::3])) for i in range(3)]
                raise ArithmeticError(f'unresolved box at {lo}, path length {level}')
            for side,child in enumerate(halves(net,shape,level%3)):
                todo.append((path+(side,),child))
    return tuple(n-1 for n in shape),leaves,deepest


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--decic',action='store_true',help='use the degree-ten local-witness bound')
    args = parser.parse_args()
    params = (41,18,779,(61,12,110,-213,90)) if args.decic else ()
    for s,t in product([1,-1],repeat=2):
        degree,leaves,depth = certify(monomials(s,t,*params))
        print(f'signs {s:+},{t:+} | degree {degree} | {leaves} boxes | depth {depth}')
