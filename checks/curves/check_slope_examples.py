# SPDX-License-Identifier: Apache-2.0
"""Exact examples for the companion slope note. Python 3.10+, no -O.
Enumerate all output words and exponent sets, without any probability law
or asserted formula as input. The only floating point output is the final
illustration of convergence, after computing the trimmed mean exactly.
"""
from itertools import product
from math import comb, pi, sqrt
from functools import lru_cache
from fractions import Fraction as Q


@lru_cache(None)
def add_exponents(exponents, new):
    return frozenset(x+y for x in exponents for y in new)


def ordered_spaces(sets, n):
    for word in product(range(len(sets)), repeat=n):
        exps = frozenset({0})
        for j in word:
            exps = add_exponents(exps, sets[j])
        yield word, len(exps)


def checks():
    total = witnesses = 0
    for r in (2,3,4):
        for n in range(1,8):
            for a in (2,3,5,7):
                full = tuple(range(a+1))
                sparse = ((0,a),)*(r-1)
                values = sorted(d for _,d in ordered_spaces(sparse+(full,),n))
                dense = {d for _,d in ordered_spaces((full,)*r,n)}
                assert dense == {a*n+1}
                w = 0
                for i,dim in enumerate(values,1):
                    w += dim
                    assert w == i*(a*n+1)-(a-1)*n*min(i,(r-1)**n)
                    total += 1
            for b in range(min(n,4)+1):
                a = 2*b+2
                systems = ((0,a),)*(r-1)+(tuple(sorted({0,1,a-1,a})),)
                data = list(ordered_spaces(systems,n))
                special = [d for word,d in data if word.count(r-1) == b]
                i = comb(n,b)*(r-1)**(n-b)
                assert len(special) == i
                assert max(special) <= (a-1)*(n+1)
                assert sum(d for _,d in data) <= (n*a+1)*r**n-(n-a+2)*i
                witnesses += 1
    print(f'Exact minima verified at {total} ranks in the two presentations.')
    print(f'Checked {witnesses} sparse boundary examples, b = 0 through 4.')


def half():
    print('Line with slopes 0,1. Half-rank deficit divided by sqrt(n).')
    for n in (6,7,32,128,512,2048):
        # Exact lower half, breaking a tie at the median if needed.
        count = 2**(n-1)
        left = count
        w = 0
        for j in range(n+1):
            k = min(left,comb(n,j))
            w += (1+j)*k
            left -= k
            if not left:
                break
        s = (n+1)//2
        gap = Q(n,2)-Q(w,count)
        assert gap == Q(s*comb(2*s,s),4**s)-1
        assert (gap>0) == (n>=7)
        print(f'n={n:4}, scaled deficit {float(gap)/sqrt(n):.7f}')
    print(f'Predicted limit {1/sqrt(2*pi):.7f}.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O.')
    checks()
    half()
