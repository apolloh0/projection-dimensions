# SPDX-License-Identifier: Apache-2.0
"""Exact independent low-twist checks. Python 3.10+, assertions enabled.
A sparse key (i,a,b) represents the ith output times t^a (b=0) or x^a*y^b.
The two original characteristic-two models are retained with corrected labels.
"""
from math import comb
from fractions import Fraction as Q


def echelon(vectors, p):
    pivots = {}
    for v in vectors:
        w = {k: b % p for k, b in v.items() if b % p}
        while w:
            key = min(w)
            c = w[key]
            if key not in pivots:
                t = pow(c, -1, p)
                pivots[key] = {k: b*t % p for k, b in w.items()}
                break
            for k, b in pivots[key].items():
                a = (w.get(k, 0)-c*b) % p
                if a:
                    w[k] = a
                else:
                    w.pop(k, None)
    return list(pivots.values())


def data(kind, p, r):
    # x,y are the nonconstant entries in the extra column. The last integer
    # in each triple is the coefficient. rel is the expansion of y^2.
    one = [(0, 0, 1)]
    rel = []
    if kind == 'conic':
        x, y = [(1,0,1)], [(2,0,1)]
    elif kind == 'cusp':
        x, y = [(2,0,1)], [(3,0,1)]
    elif kind == 'ref-param':
        x, y = [(2,0,1),(0,0,-1)], [(3,0,1),(1,0,-1)]
    elif kind == 'node-char2':
        x, y = [(2,0,1),(1,0,1)], [(3,0,1),(2,0,1)]
    elif kind in ('ref-weierstrass', 'elliptic-char2'):
        x, y = [(1,0,1)], [(0,1,1)]
        rel = [(3,0,1),(1,0,1),(0,0,1)] if kind == 'ref-weierstrass' else [(3,0,1),(0,1,-1)]
    else:
        raise ValueError(kind)
    cols = [[(i,one)] for i in range(r)]
    if r == 3:
        cols.append([(0,one),(1,x),(2,y)])
    else:
        cols.append([(0,x),(1,y)])
    D = [[(0,z)] for z in (one,x,y)]
    return D, cols, rel


def tensor(v, column, width, rel):
    ans = {}
    for (i,a,b), c in v.items():
        for j, poly in column:
            for l,q,h in poly:
                terms = rel if b+q == 2 else [(0,b+q,1)]
                for m,s,t in terms:
                    key = (i*width+j, a+l+m, s)
                    ans[key] = ans.get(key, 0) + c*h*t
    return ans


def multiply(space, columns, width, rel, p):
    return echelon((tensor(v,col,width,rel) for v in space for col in columns),p)


def prefix2(space, p):
    def project(v):
        w = {}
        for (i,a,b),c in v.items():
            # rows det and coordinate 11
            if i in (0,1,2):
                key = (int(i==0),a,b)
                w[key] = w.get(key,0) + (-c if i==2 else c)
        return w
    return len(echelon(map(project,space),p))


def expected(kind,r,u,j):
    if kind == 'conic':
        euler = r**u*(1+2*j+Q(2*u,r))
        gap = (r-1)**u*(Q(u,r-1)+Q(comb(u,2),(r-1)**2)) if j==0 else 0
        return euler-gap
    # Empirical finite-range comparison. No interpolation
    # or curve formula is used to construct a basis or compute a rank.
    euler = 2**u*(3*j+Q(3*u,2))
    if j == 0:
        return euler+(Q(-u**3+2*u*u-5*u+4,2) if u else 1)
    if j == 1:
        return euler-comb(u+1,2)
    return euler


def trial(kind,p,r):
    D, cols, rel = data(kind,p,r)
    scalar = [{(0,0,0):1}]
    count = 0
    for j in range(4):
        if j:
            scalar = multiply(scalar,D,1,rel,p)
        space = scalar
        maximum = (6 if r==2 else 4)
        if p==2:
            maximum = 8 if r==2 else 5
        for u in range(maximum+1):
            if u:
                space = multiply(space,cols,r,rel,p)
            rank = len(space)
            target = expected(kind,r,u,j)
            assert rank == target, (kind,p,r,u,j,rank,target)
            if kind=='conic' and r==2 and u==2 and j==0:
                prefix = prefix2(space,p)
                assert prefix == (5 if p==2 else 6)
                print(f'conic prefix n=i=2, p={p}: {prefix}')
            count += 1
    print(f'{kind}, p={p}, r={r}, u=0..{maximum}, j=0..3: {count} ranks passed')
    return count


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O.')
    tests = 0
    for p in (2,3,5,32003):
        for family in ('conic','cusp','ref-param','ref-weierstrass'):
            tests += trial(family,p,2)
        tests += trial('conic',p,3)
        if p==2:
            tests += trial('node-char2',p,2)
            tests += trial('elliptic-char2',p,2)
    print(f'Passed {tests} low-twist ranks and 4 conic prefix checks.')
