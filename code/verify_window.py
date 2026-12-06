"""Independent integer verifier using recursive tuples for restricted Boolean trees."""
import argparse
from functools import cache
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path

# Leaves 0 and 1 are fixed. U is an untouched block, L and H a block after
# one grandchild is inspected, and I a block whose first two grandchildren differ.
U, L, H, I = range(2, 6)


@cache
def key(t):
    return (t,) if isinstance(t, int) else (6, tuple(map(key,t)))


def maj(*t):
    for b in (0, 1):
        if t.count(b) >= 2:
            return b
    return tuple(sorted(t, key=key))


@cache
def expand(t):
    if isinstance(t, int):
        return {0:0, 1:1, U:(U,U,U), L:(0,U,U), H:(1,U,U), I:(0,1,U)}[t]
    return maj(*map(expand,t))


@cache
def marked(t):
    if isinstance(t, int):
        return int(t in (L,H,I))
    return sum(map(marked,t))


@cache
def p_one(t):
    if isinstance(t, int):
        return (Fraction(0),Fraction(1),Fraction(1,2),Fraction(1,4),Fraction(3,4),Fraction(1,2))[t]
    # Condition on the first child to get two ordinary independent events.
    a,b,c = map(p_one,t)
    return a*(1-(1-b)*(1-c))+(1-a)*b*c


def all_type(depth,retain=False,cap=1,cluster=False):
    group = [0,1,U,L,H,I] if retain else [0,1,U]
    for h in range(1,depth+1):
        group = sorted({maj(*t) for t in combinations_with_replacement(group,3)
                        if sum(map(marked,t))<=(cap if retain else 0)
                        and (not cluster or h==1 or sum(marked(x)>0 for x in t)<=1)},key=key)
    return group


def check(weights, rho, allow_hint, retain=False, cluster=False):
    def ceiling(n,d):
        return (n+d-1)//d
    types = all_type(2,retain,allow_hint,cluster)
    assert len(weights)==len(types) and weights[:2]==[0,0] and min(weights[2:])>0
    table = dict(zip(types,weights))
    full = expand(expand(U))
    @cache
    def query_price(t,depth):
        form=t
        for _ in range(depth-1):
            form=expand(form)
        if form not in table:
            return None
        return ceiling(table[form]*rho.denominator**depth,rho.numerator**depth)

    @cache
    def local(t,depth):
        """Query any relevant descendant, including t, with the root at depth 0."""
        if t in (0,1):
            return ()
        out=[]
        price=query_price(t,depth)
        if price is not None:
            p=p_one(t)
            out.append((price,p.numerator,p.denominator,0,1))
        if isinstance(t,int):
            fee=ceiling(table[full]*rho.denominator**4,rho.numerator**4)
            if allow_hint:
                a,b={U:(L,H),L:(0,I),H:(I,1),I:(0,1)}[t]
                out.append((fee,1,2,a,b))
        else:
            out.extend(child_moves(t,depth))
        return tuple(out)

    def child_moves(t,depth):
        for i,c in enumerate(t):
            if i and c==t[i-1]:
                continue
            rest=t[:i]+t[i+1:]
            for fee,n,d,a,b in local(c,depth+1):
                lo,hi=maj(*rest,a),maj(*rest,b)
                if max(marked(lo),marked(hi))>allow_hint:
                    continue
                if cluster and depth<2 and any(
                        isinstance(child,tuple) and sum(marked(x)>0 for x in child)>1
                        for child in (lo,hi)):
                    continue
                yield fee,n,d,lo,hi

    @cache
    def upper(root):
        if root in (0,1):
            return 0
        return min(fee+ceiling((d-n)*upper(a)+n*upper(b),d)
                   for fee,n,d,a,b in child_moves(root,0))

    if cluster:
        # The root has many more states than a child. Store just three
        # child indices in its memo key. Invalid roots never enter a cache.
        ids = {t:i for i,t in enumerate(types)}
        count = len(types)
        marks = [marked(t) for t in types]
        moves = [[(fee,n,d,ids[a],ids[b]) for fee,n,d,a,b in local(t,1)] for t in types]
        def root_id(i,j,k):
            i,j,k = sorted((i,j,k))
            if i==j and i<2:
                return i
            if j==k and j<2:
                return j
            if (marks[i]>0)+(marks[j]>0)+(marks[k]>0)>1:
                return -1
            return 2+(i*count+j)*count+k
        @cache
        def packed(code):
            if code<2:
                return 0
            ij,k = divmod(code-2,count)
            i,j = divmod(ij,count)
            best = None
            previous = -1
            for child,other1,other2 in ((i,j,k),(j,i,k),(k,i,j)):
                if child==previous:
                    continue
                previous = child
                for fee,n,d,a,b in moves[child]:
                    lo = root_id(other1,other2,a)
                    hi = root_id(other1,other2,b)
                    if lo<0 or hi<0:
                        continue
                    cost = fee+ceiling((d-n)*packed(lo)+n*packed(hi),d)
                    if best is None or cost<best:
                        best = cost
            assert best is not None
            return best
        def price(t):
            return packed(root_id(*map(ids.__getitem__,expand(t))))
        residuals = [w-price(t) for t,w in zip(types[2:],weights[2:])]
        states = packed.cache_info().currsize
    else:
        residuals=[w-upper(expand(t)) for t,w in zip(types[2:],weights[2:])]
        states = upper.cache_info().currsize
    print('types',len(types),'states evaluated',states,
          'least slack',min(residuals),'rho',rho)
    assert min(residuals)>=0


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    p.add_argument('rho',type=Fraction)
    p.add_argument('--allow-hint',type=int,choices=range(4),default=1)
    p.add_argument('--retain',action='store_true',help='price subtrees with a partially inspected grandchild')
    p.add_argument('--cluster',action='store_true',help='allow marks in a single sibling group')
    args=p.parse_args()
    check([int(x) for x in args.file.read_text().split()],args.rho,args.allow_hint,args.retain or args.cluster,args.cluster)
