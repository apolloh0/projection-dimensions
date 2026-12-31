# SPDX-License-Identifier: Apache-2.0
"""Finite tests of the multilinear coefficient in (B.2). Python 3.10+.

For s>0, use a line on Gr_s(C^{s+1}) along which the quotient is
O(1) + (s-1)O. Push O(b) forward from that line. For s=0 use the
structure sheaf of the one point. All counts are signed Euler values.
"""
from collections import Counter
from functools import lru_cache
from itertools import permutations, product
from math import comb, factorial, prod


@lru_cache(None)
def fillings(shape, labels):
    """Count fillings of the specified shape that increase across and down."""
    cells = [(row, col) for row, size in enumerate(shape) for col in range(size)]
    required = [(j, k) for j, (r, c) in enumerate(cells)
                for k, cell in enumerate(cells) if cell in ((r+1, c), (r, c+1))]
    return sum(all(p[j] < p[k] for j, k in required) for p in permutations(labels))


def hooks(shape):
    """Specht dimension by the hook length formula, independent of fillings()."""
    sizes = [length - col + sum(t > col for t in shape[row+1:])
             for row, length in enumerate(shape) for col in range(length)]
    return factorial(sum(shape)) // prod(sizes)


def weights(s, u):
    """Enumerate one use of each label. 0 marks Schur, 1 marks O(1)."""
    rows = {}
    for colors in product(range(s+1), repeat=u):
        labels = tuple(i for i, c in enumerate(colors) if c == 0)
        bucket = rows.setdefault(len(labels), Counter())
        bucket[labels, colors.count(1)] += 1
    return rows


def formula(s, u, b, shape):
    v = sum(shape)
    if u < v:
        return 0
    t = u-v
    if s == 0:
        return hooks(shape) if t == 0 else 0
    # rank s^t, degree t*s^(t-1). Include t=0 without negative powers.
    chi = (b+1)*s**t + (t*s**(t-1) if t else 0)
    return comb(u, v)*hooks(shape)*chi


def main():
    shapes = [(), (1,), (2,), (1, 1), (2, 1), (3, 1), (2, 2), (3, 2), (3, 2, 1)]
    tested = negative = 0
    for s in range(4):
        for u in range(8):
            rows = weights(s, u)
            for shape in shapes:
                terms = rows.get(sum(shape), {})
                for b in ((0,) if s == 0 else (-4, -1, 0, 3)):
                    # Each summand is O(b+degree) on the line, or C on the point.
                    observed = sum(mult * fillings(shape, labels) * (b+degree+1)
                                   for (labels, degree), mult in terms.items())
                    expected = formula(s, u, b, shape)
                    assert observed == expected, (s, u, shape, b, observed, expected)
                    tested += 1
                    negative += observed < 0
    assert negative > 0
    print(f"Equation (B.2) matched {tested} signed Euler values, including {negative} negative values.")
    print("Ranks 0..3, lengths 0..7, nine Schur shapes. Rank zero and length zero included.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    main()
