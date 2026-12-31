# SPDX-License-Identifier: Apache-2.0
"""Independent sparse linear-algebra tests for Projection dimensions of tensor powers.
Run with Python 3.10+ without -O. Standard library only. Polynomial variables
are independent. A tuple records the exponents of a single monomial.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import comb, gcd


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def system(kind, r=2, a=1, b=3):
    z = (0,) * (r if kind in ('plane', 'surface') else 1)
    units = [tuple(int(i == j) for j in range(r)) for i in range(r)]
    cols = [[(i, z)] for i in range(r)]
    if kind == 'plane':
        cols.append(list(enumerate(units)))
        D = [z] + units
    elif kind == 'surface':
        cols.extend([[(0, units[0])], [(1, units[1])]])
        D = [z, *units, (1,1)]
    elif kind == 'cubic':
        cols.extend([[(0, (1,))], [(0, (3,))]])
        D = [z, (1,), (3,)]
    elif kind == 'curve':
        cols.append([(0, (a,)), (1, (b,))])
        D = [z, (a,), (b,)]
    else:
        raise ValueError(kind)
    # D lists all distinct monomials among signed maximal minors.
    return tuple(tuple(c) for c in cols), tuple(D)


@lru_cache(None)
def powers(D, j):
    if not j:
        return {D[0]}
    return {add(x,y) for x in powers(D, j-1) for y in D}


@lru_cache(None)
def block(r):
    # Express each original output basis vector in the coordinates read by
    # an alternator and the ordinary rows except the increasing word.
    ans = {}
    perm = {p: (-1)**sum(u > v for i,u in enumerate(p) for v in p[i+1:])
            for p in permutations(range(r))}
    slot = 1
    for w in product(range(r), repeat=r):
        ans[w] = [(0, perm[w])] if w in perm else []
        if w != tuple(range(r)):
            ans[w].append((slot, 1))
            slot += 1
    assert slot == r**r
    return ans


@lru_cache(None)
def transform(w, r):
    if len(w) < r:
        return [(sum(x*r**i for i,x in enumerate(w[::-1])), 1)]
    return [(idx*r**(len(w)-r)+tail, s*t) for idx,s in block(r)[w[:r]]
            for tail,t in transform(w[r:],r)]


def flag_ranks(cols, D, r, u, j, prime, reorder=False):
    # Eliminate columns using the smallest (output, monomial) pivot first.
    # This gives all ranks of successive row prefixes simultaneously.
    pivots, hist = {}, [0]*(r**u)
    for letters in product(cols, repeat=u):
        source = []
        for chosen in product(*letters):
            word = tuple(a[0] for a in chosen)
            exp = tuple(map(sum,zip(*(a[1] for a in chosen)))) if u else D[0]
            rows = transform(word, r) if reorder else [
                (sum(x*r**i for i,x in enumerate(word[::-1])), 1)]
            source.extend((out, exp, sign) for out,sign in rows)
        for factor in powers(D,j):
            x = Counter()
            for out,e,sign in source:
                x[out,add(e,factor)] += sign
            x = {key:v%prime for key,v in x.items() if v%prime}
            while x:
                h = min(x)
                if h not in pivots:
                    inv = pow(x[h], -1, prime)
                    pivots[h] = {key:(v*inv)%prime for key,v in x.items()}
                    hist[h[0]] += 1
                    break
                scale = x[h]
                for key,v in pivots[h].items():
                    y = (x.get(key,0)-scale*v)%prime
                    if y:
                        x[key] = y
                    else:
                        x.pop(key,None)
    counts, cumulative = [], 0
    for x in hist:
        cumulative += x
        counts.append(cumulative)
    return counts


def exact(kind,r,u,j):
    if kind == "plane":
        return sum(Q(comb(u,s)*comb(j+r-s,r-s), r**s)
                   for s in range(min(r,u)+1))
    if kind == "surface":
        return (1+j+Q(u,2))**2-Q(u,4)
    if kind == "cubic":
        return 3*(j+Q(u,2))+Q(int(j==0),2**u)
    raise ValueError(kind)


def prefix_bound(kind,r,n,i):
    # Sum the upper bounds for the separate parts of an initial segment.
    # Each complete block consumes r sites. The final short block is included.
    u, j, charge, mass, extra = n, 0, Q(0), 0, 0
    while r**u > i and u >= r and r**(u-r) >= i:
        u -= r
        j += 1
    original = u
    while i:
        if r**u == i:
            charge += i*exact(kind,r,u,j)
            mass += i
            extra += i*(original-u)
            break
        step = min(r,u)
        u -= step
        j += step
        groups, i = divmod(i,r**u)
        charge += groups*r**u*exact(kind,r,u,j)
        mass += groups*r**u
        extra += groups*r**u*(original-u)
    return charge, mass, Q(extra,mass)


def run():
    assert __debug__
    mixed, flags, curves = 0, 0, 0
    for kind, r, nmax in [('plane',2,6),('plane',3,4),
                          ('surface',2,5),('cubic',2,5)]:
        cols, D = system(kind,r)
        worst_depth = 0
        for p in (2,3,5):
            for u in range(nmax+1):
                for j in sorted({0,1,3, 12 if u <= 1 else 2}):
                    if u >= 4 and j > 1:
                        continue
                    rank = flag_ranks(cols,D,r,u,j,p)[-1]
                    assert rank == r**u*exact(kind,r,u,j), (kind,p,u,j,rank)
                    mixed += 1
                if not u:
                    continue
                ranks = flag_ranks(cols,D,r,u,0,p,True)
                assert ranks[-1] == r**u*exact(kind,r,u,0)
                for i,rank in enumerate(ranks,1):
                    bound, mass, depth = prefix_bound(kind,r,u,i)
                    assert mass == i and rank <= bound
                    worst_depth = max(worst_depth,depth)
                    flags += 1
        print(f"{kind}, r={r}, n<={nmax}: largest mean extra prefix length {worst_depth}")
    for b in range(2,8):
        for a in range(1,b):
            if gcd(a,b)>1:
                continue
            cols,D = system('curve',2,a,b)
            for p in (2,3):
                for u in range(5):
                    for j in (b, b+1, 4*b if u<=1 else b+3):
                        rank = flag_ranks(cols,D,2,u,j,p)[-1]
                        polynomial = b*(j+Q(u,2))+1-(b-1)*(b-2)//2
                        assert rank == 2**u*polynomial, (a,b,p,u,j,rank)
                        curves += 1
    print(f"Passed {mixed} mixed dimensions, {flags} flag prefixes, {curves} curve tests.")


if __name__ == "__main__":
    run()

