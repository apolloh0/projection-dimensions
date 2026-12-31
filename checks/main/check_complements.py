# SPDX-License-Identifier: Apache-2.0
"""Exact complement, flag, finite-field and split tests. Python 3.10+, assertions on."""
from itertools import product, combinations, accumulate
from math import comb, factorial
from fractions import Fraction
from functools import lru_cache


def rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            k = v.bit_length()
            if k not in basis:
                basis[k] = v
                break
            v ^= basis[k]
    return len(basis)


# Integers 0,1,2,3 represent 0,1,w,w+1 with w^2=w+1.
def mul(a, b):
    return 0 if not a or not b else 1 + ((a + b - 2) % 3)


assert [mul(2, j) for j in range(4)] == [0, 2, 3, 1]
# A coordinate is either zero (None), or c*x^a*y^b for a triple (c,a,b).
one, x, y = (1, 0, 0), (1, 1, 0), (1, 0, 1)
systems = {'plane': (x, y), 'constants': ((2, 1, 0), (1, 2, 0)),
           'finite': ((2, 0, 0), (3, 0, 0))}


def times(a, b):
    return mul(a[0], b[0]), a[1]+b[1], a[2]+b[2]


@lru_cache(None)
def words(kind, n):
    if n == 0:
        return (((0, one),),)
    cols = ((one, None), (None, one), systems[kind])
    return tuple(tuple((2*i+j, times(a, b)) for i, a in w
                       for j, b in enumerate(col) if b)
                 for w in words(kind, n-1) for col in cols)


@lru_cache(None)
def minors(kind, j):
    if not j:
        return {one}
    return {times(a, b) for a in minors(kind, j-1) for b in (one, *systems[kind])}


def slot(c, length):
    # Direct product of F_2-bases indexed by (x degree, y degree, 1 or w).
    v, a, b = c
    assert 0 <= a <= 2*length and 0 <= b <= length
    return v << (2*(a*(length+1)+b))


@lru_cache(None)
def mixed(kind, n, j):
    L = n+j
    width = 2*(2*L+1)*(L+1)
    return rank(sum(slot(times(t, a), L) << (i*width) for i, a in w)
                for w in words(kind, n) for t in minors(kind, j))


@lru_cache(None)
def rows(n):
    # Independent enumeration of row supports in characteristic two.
    if n < 2:
        return tuple((j,) for j in range(2**n))
    return tuple(tuple(a*2**(n-2)+b for a in block for b in tail)
                 for block in ((1, 2), (0,), (2,), (3,)) for tail in rows(n-2))


def flag(kind, n):
    # Transpose each output row to binary equations on the input columns.
    eqs = []
    for mask in rows(n):
        equations = {}
        for col, w in enumerate(words(kind, n)):
            for i, a in w:
                if i not in mask:
                    continue
                value = slot(a, n)
                while value:
                    bit = value & -value
                    equations[bit] = equations.get(bit, 0) ^ (1 << col)
                    value ^= bit
        eqs.extend(equations.values())
        yield rank(eqs)


def prefix_bound(kind, n, i):
    b = 0
    while n-2*b >= 2 and i <= 2**(n-2*b-2):
        b += 1
    u = n-2*b

    def cover(left, take):
        if not take:
            return 0
        if take == 2**left:
            return mixed(kind, left, b+u-left)
        child = max(0, left-2)
        full, partial = divmod(take, 2**child)
        return full*mixed(kind, child, b+u-child)+cover(child, partial)
    return cover(u, i)


def costs(kind, n):
    a = []
    for w in product(range(2), repeat=n):
        unmatched = matched = 0
        for c in w:
            if c == 0:
                unmatched += 1
            elif unmatched:
                unmatched -= 1
                matched += 1
        a.append(matched)
    low = sorted(mixed(kind, 0, j) for j in a)
    top = sorted((mixed(kind, 0, n-j) for j in a), reverse=True)
    total = mixed(kind, n, 0)
    discarded = [0, *accumulate(top)]
    return list(accumulate(low)), [total-discarded[2**n-i] for i in range(1, 2**n+1)]


def flag_tests():
    for kind in systems:
        count = wins = 0
        for n in range(1, 7):
            low, dual = costs(kind, n)
            f = list(flag(kind, n))
            assert len(f) == 2**n and f[-1] == mixed(kind, n, 0)
            for i, (l, d, v) in enumerate(zip(low, dual, f), 1):
                assert max(l, d) <= v <= prefix_bound(kind, n, i)
                if kind == 'finite':
                    assert d == 2*i-1
                count += 1
                wins += d > l
        print(f'{kind}: {count} prefixes, dual improves the word bound at {wins}')


def normalized(n):
    for j in range(n):
        for tail in product(range(4), repeat=n-j-1):
            yield (0,)*j + (1,) + tail


def finite_tests():
    # Exhaust rank-one maps by rows and codimension-one maps by their kernels.
    # A line spanned by v gives the quotient x -> (x_j + v_j*x_p)_{j != p}.
    for n in [2, 3]:
        m = 2**n
        a = []
        for w in words('finite', n):
            t = [0]*m
            for i, c in w:
                t[i] = c[0]
            a.append(t)
        best1 = bestlast = 2*m
        total = 0
        for v in normalized(m):
            p = next(j for j, t in enumerate(v) if t)
            def dot(w):
                val = 0
                for t, u in zip(v, w):
                    val ^= mul(t, u)
                return val
            best1 = min(best1, rank(dot(w) for w in a))
            bestlast = min(bestlast, rank(sum((w[j] ^ mul(v[j], w[p])) << (2*j)
                                                for j in range(m) if j != p) for w in a))
            total += 1
        assert total == (4**m-1)//3
        dual = costs('finite', n)[1]
        assert best1 == dual[0] == 1 and bestlast == dual[-2] == 2*m-3
        print(f'GF(4), n={n}: {total} rows and {total} kernel lines, minima {best1}, {bestlast}')


def split_tests():
    checked = 0
    for r in range(2, 6):
        for n in range(1, 7):
            for d in (1, 2, 3):
                observed = sorted(comb(w.count(0)+d, d)
                                  for w in product(range(r), repeat=n))
                predicted = [comb(j+d, d) for j in range(n+1)
                             for _ in range(comb(n, j)*(r-1)**(n-j))]
                assert observed == predicted
                checked += len(observed)
    print(f'Biased binomial costs: {checked} ordered entries')
    total = 0
    for n in range(1, 15):
        m = 2**n
        w = [0, *accumulate(sorted(i.bit_count()+1 for i in range(m)))]
        for q in range(m//2+1):
            assert 2*(w[m-q]-w[q]) == (m-2*q)*(n+2)
            total += 1
    print(f'Reflection with ties and q=0: {total} equalities')
    cases = 0
    for d in range(1, 5):
        units = [tuple(int(j == k) for j in range(d)) for k in range(d+1)]
        images = [{(0,)*d}]
        for _ in range(8):
            images.append({tuple(a+b for a, b in zip(u, v))
                           for u in images[-1] for v in units})
        for r in range(1, 5):
            products = {(0,)*d}
            for j in range(1, 3):
                products = {tuple(a+b for a, b in zip(u, v))
                            for u in products for v in images[r]}
                assert len(products) == comb(r*j+d, d)
            for n in range(1, 6):
                scalar = len(images[n])
                for i in range(1, r**n+1):
                    assert Fraction(i*scalar*factorial(d), i*n**d) == Fraction(
                        factorial(n+d), factorial(n)*n**d)
                    cases += 1
    print(f'Balanced monomial spaces and normalized costs: {cases} ranks')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions.')
    flag_tests()
    finite_tests()
    split_tests()
