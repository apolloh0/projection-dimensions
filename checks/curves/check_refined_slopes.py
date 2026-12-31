# SPDX-License-Identifier: Apache-2.0
"""Reproduce Sections 5.2--5.4. Python 3.10+ and standard library, no -O.
The rank tests use the independent-coordinate argument of Section 5.1.
No asymptotic statement is inferred from finitely many tests.
"""
from functools import lru_cache
from itertools import product
from math import comb


def coordinate_gap(b, n, j):
    if j <= b:
        return (2*b+1-2*j)*n+j*(j-1)
    return max(0, 2*b-j)*max(0, 2*b+1-j)


def count(r, n, j):
    return comb(n, j)*(r-1)**(n-j)


def power_masks(b, n):
    # Bit position k indicates exponent k. Form actual products by shifts.
    a = 2*b+2
    powers = [1]
    for _ in range(n):
        z = powers[-1]
        powers.append(z | (z << 1) | (z << (a-1)) | (z << a))
    for j, z in enumerate(powers):
        for _ in range(n-j):
            z |= z << a
        yield z.bit_count()


def check_coordinate_gaps():
    tested = 0
    for b in range(14):
        n0 = max(1, 2*b)
        for n in range(n0, n0+24):
            defects = [(2*b+2)*n+1-s for s in power_masks(b, n)]
            assert defects == sorted(defects, reverse=True)
            for j, actual in enumerate(defects):
                assert actual == coordinate_gap(b,n,j), (b,n,j,actual)
                tested += 1
    print(f'Equation (5.2) matched {tested} exponent counts, b = 0..13.')
    assert tested == 8592
    for b in range(1, 25):
        n = 2*b-1
        a = 2*b+2
        vals = list(power_masks(b, n))
        assert vals[n] < n*a+1
        for r in (2,3,5):
            total = sum((n*a+1-v)*count(r,n,j) for j,v in enumerate(vals))
            assert total >= count(r,n,2*b-1)
    print('Binomial lower bound at n=2b-1 passed for b=1..24 and r=2,3,5.')


@lru_cache(None)
def word_cost(a, word):
    # Retain only whether a letter belongs to the last direction.
    exps = {0}
    for rich in word:
        terms = {0,1,a-1,a} if rich else {0,a}
        exps = {e+t for e in exps for t in terms}
    return len(exps)


def check_all_ranks():
    cases = ranks = 0
    for r,nmax in [(2,12),(3,9),(4,7)]:
        for n in range(1,nmax+1):
            for b in range(n//2+1):
                a = 2*b+2
                # Each word is present explicitly, including repetitions.
                costs = sorted(word_cost(a,tuple(x==r-1 for x in w))
                               for w in product(range(r),repeat=n))
                mass = [count(r,n,j) for j in range(n+1)]
                J = sum(mass[:b+1])
                h = total_gap = w = i = 0
                for j, num in enumerate(mass):
                    d = coordinate_gap(b,n,j)
                    for offset in range(1,num+1):
                        i = h+offset
                        w += costs[i-1]
                        loss = i*(a*n+1)-w
                        assert loss == total_gap+offset*d, (r,n,b,i)
                        assert n*min(i,J) <= loss
                        assert loss <= (2*b+1)*n*min(i,J)+b*(b-1)*max(0,i-J)
                        ranks += 1
                    total_gap += num*d
                    h += num
                assert h == r**n
                assert total_gap == (a*n+1)*h-sum(costs)
                cases += 1
    print(f'Equations (5.3), (5.5), (5.6) passed at {ranks} ranks in {cases} systems and lengths.')


def check_boundary():
    # Check both sides of every rank cut even for exponentially large ranks.
    cuts = 0
    for r in (2,3,5):
        for b in (0,1,2,3,4,7):
            for n in (20,40,80,160,400,800):
                a = 2*b+2
                mass = [count(r,n,j) for j in range(n+1)]
                J = sum(mass[:b+1])
                gaps = [a*n+1-x for x in power_masks(b,n)]
                assert gaps == [coordinate_gap(b,n,j) for j in range(n+1)]
                previous = total = 0
                for m,d in zip(mass,gaps):
                    for z in {1,m}:
                        i, loss = previous+z, total+z*d
                        assert n*min(i,J) <= loss
                        assert loss <= (2*b+1)*n*min(i,J)+b*(b-1)*max(i-J,0)
                        cuts += 1
                    total += d*m
                    previous += m
                assert previous == r**n
                if b:
                    assert total >= count(r,n,2*b-1)
                if (b,r,n)==(3,3,800):
                    print('b=3, r=3, n=800. delta/(n^5 2^n) = %.8f' % (total/(n**5*2**n)))
    print(f'Exact loss bounds verified at {cuts} block endpoints through n=800.')


# For the genus-one check, use a different normal form from the proof.
# Homogeneous monomial X^x Y^y Z^z has fixed total degree. Reduce Y^2 Z
# to Y Z^2 + X^3 over F_2. A bit vector indexes standard monomials.
@lru_cache(None)
def reduce_cubic(x,y,z):
    if y>=2 and z>=1:
        return reduce_cubic(x,y-1,z+1) ^ reduce_cubic(x+3,y-2,z-1)
    return 1 << (x*(x+y+z+1)+y)


def rank_mod_two(columns):
    pivots = {}
    for v in columns:
        while v:
            p = v.bit_length()-1
            if p not in pivots:
                pivots[p]=v
                break
            v ^= pivots[p]
    return len(pivots)


@lru_cache(None)
def elliptic_products(word):
    if not word:
        return frozenset({(0,0,0)})
    terms = [(0,1,0),(0,0,1)]
    if word[-1]:
        terms.append((1,0,0))
    return frozenset((x+u,y+v,z+w) for x,y,z in elliptic_products(word[:-1])
                     for u,v,w in terms)


def check_elliptic():
    ranks = 0
    for n in range(1,11):
        costs = []
        for word in product((0,1),repeat=n):
            cols = (reduce_cubic(*key) for key in elliptic_products(word))
            d = rank_mod_two(cols)
            j = sum(word)
            assert d == (n+1 if j==0 else 2*n+1 if j==1 else 3*n)
            costs.append(d)
        w = 0
        for i,d in enumerate(sorted(costs),1):
            w += d
            assert w == 3*n*i-(2*n-1)-(n-1)*min(n,i-1), (n,i)
            ranks += 1
        assert 3*n*2**n-w == n*n+n-1
    print(f'Equation (5.9) matched {ranks} ranks on the smooth cubic over F_2, n=1..10.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled.')
    check_coordinate_gaps()
    check_all_ranks()
    check_boundary()
    check_elliptic()
