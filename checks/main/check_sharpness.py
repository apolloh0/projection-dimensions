# SPDX-License-Identifier: Apache-2.0
"""Independent checks for Section 5.1. Python 3.10+, no -O."""
from math import comb, factorial
from fractions import Fraction as Q
from itertools import product


def multiply_by_root(polynomial, root):
    out = [Q(0)]*(len(polynomial)+1)
    for j,c in enumerate(polynomial):
        out[j] -= root*c
        out[j+1] += c
    return out


def lagrange(values):
    result = [Q(0)]*len(values)
    for j,y in enumerate(values):
        L = [Q(y)]
        for k in range(len(values)):
            if j != k:
                L = multiply_by_root(L,k)
                L = [c/(j-k) for c in L]
        result = [a+b for a,b in zip(result,L)]
    return result


def mean(d,n):
    return Q(sum(comb(n,j)*comb(j+d,d) for j in range(n+1)), 2**n)


def run():
    # Recover the two highest coefficients from sample means. Confirm on
    # further inputs disjoint from those used by interpolation.
    for d in range(1,13):
        coefs = lagrange([mean(d,n) for n in range(d+1)])
        assert coefs[d] == Q(1,2**d*factorial(d))
        assert coefs[d-1]/coefs[d] == Q(d*(3*d+1),2)
        for n in range(d+1,2*d+5):
            assert sum(c*n**j for j,c in enumerate(coefs)) == mean(d,n)
    print('Full-rank coefficients checked by interpolation in dimensions 1..12.')

    # Enumerate monomial exponent vectors from the actual extra columns.
    count = 0
    for d in range(1,6):
        space = {(0,)*d}
        factors = space | {tuple(int(j==h) for j in range(d)) for h in range(d)}
        costs = []
        for j in range(9):
            costs.append(len(space))
            space = {tuple(x+y for x,y in zip(u,v)) for u in space for v in factors}
        for n in range(1,9):
            direct = sorted(costs[sum(w)] for w in product((0,1), repeat=n))
            expected = [comb(j+d,d) for j in range(n+1) for _ in range(comb(n,j))]
            assert direct == expected
            count += len(direct)
    print(f'Checked {count} ordered coordinate costs in dimensions 1..5.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python without -O.')
    run()
