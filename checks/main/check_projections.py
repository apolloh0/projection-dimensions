# SPDX-License-Identifier: Apache-2.0
"""Checks for the tensor projection note. Python 3.10+, standard library only.

All vector-space ranks are computed exactly over F_2. A row of integers can
represent either polynomial coefficients (bits index monomials) or elements
of GF(16), where alpha has minimal polynomial X^4 + X + 1.
Run with python3 check_projections.py without -O.
"""
from collections import Counter
from itertools import combinations, product
from math import comb


def fieldmul(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        if x & 16:
            x ^= 19
        y >>= 1
    return z


TABLE = [[fieldmul(x, y) for y in range(16)] for x in range(16)]
assert all(sorted(row) == list(range(16)) for row in TABLE[1:])


def subspaces(d, i, q):
    """One RREF basis for each i-dimensional row space in a d-space."""
    for piv in combinations(range(d), i):
        free = [(row, j) for row, p in enumerate(piv)
                for j in range(p + 1, d) if j not in piv]
        for entries in product(range(q), repeat=len(free)):
            rows = [[int(j == p) for j in range(d)] for p in piv]
            for (row, j), x in zip(free, entries):
                rows[row][j] = x
            yield rows


def eliminate(vectors):
    """Binary elimination with the lowest bit first. Return all pivot indices."""
    piv = {}
    for x in vectors:
        while x:
            b = x & -x
            if b not in piv:
                piv[b] = x
                break
            x ^= piv[b]
    return [b.bit_length() - 1 for b in piv]


def tensor2(cols, multiply):
    return [tuple(multiply(x, y) for x in a for y in b)
            for a in cols for b in cols]


def projected(rowspace, cols, width, q):
    images = [0] * len(cols)
    for row in rowspace:
        for h, c in enumerate(cols):
            acc = 0
            for x, y in zip(row, c):
                if x:
                    acc ^= y if q == 2 else TABLE[x][y]
            images[h] = (images[h] << width) ^ acc
    return images


def hierarchy(cols, width, q):
    profile, counts, witnesses = [], [], []
    for i in range(1, 5):
        best, count, witness = len(cols) + 1, 0, None
        for U in subspaces(4, i, q):
            value = len(eliminate(projected(U, cols, width, q)))
            count += 1
            if value < best:
                best, witness = value, [U]
            elif value == best:
                witness.append(U)
        profile.append(best)
        counts.append(count)
        witnesses.append(witness)
    assert counts == ([4369, 70161, 4369, 1] if q == 16 else [15, 35, 15, 1])
    return profile, counts, witnesses


def polynomial_product(x, y):
    ans = 0
    while x:
        bit = x & -x
        ans ^= y << (bit.bit_length() - 1)
        x ^= bit
    return ans


def rational_rank(rows):
    # Division-free elimination over the polynomial ring.
    # In four columns the degree of a final entry is <= 2*2^3 = 16
    # in each plane variable. Kronecker substitution y->x^32 is safe.
    pivots = {}
    for row in rows:
        for i in range(4):
            if not row[i]:
                continue
            if i not in pivots:
                pivots[i] = row
                break
            b = pivots[i]
            row = [polynomial_product(b[i], x) ^ polynomial_product(row[i], y)
                   for x, y in zip(row, b)]
    return len(pivots)


def lift_rank(U, spec, symbolic):
    # Track the entire binary kernel in the input, and evaluate it
    # simultaneously on the original function-field columns.
    pivots, rows = {}, []
    for t, row in zip(projected(U, spec, 4, 16), symbolic):
        while t:
            bit = t & -t
            if bit not in pivots:
                pivots[bit] = (t, row)
                break
            s, prev = pivots[bit]
            t ^= s
            row = tuple(x ^ y for x, y in zip(row, prev))
        if not t:
            rows.append(row)
    return rational_rank(rows)


def specializations():
    print("r = n = 2, projection minima for i = 1,2,3,4")
    for label, x_exp, y_exp in [('split', 1, None), ('conic', 1, 2),
                                ('plane', 1, 3)]:
        # For the plane encode x^a y^b as bit a+3*b, injective for a+b<=2.
        # For the conic encode t^a as bit a. No polynomial reduction here.
        cols = [(1, 0), (0, 1), (1 << x_exp, (1 << y_exp) if y_exp else 0)]
        def mono(x, y):
            return 0 if not x or not y else x << (y.bit_length() - 1)
        poly = tensor2(cols, mono)
        upper, counts2, witnesses = hierarchy(poly, 8, 2)
        spec = tensor2(cols, fieldmul)
        lower, counts16, minimizers = hierarchy(spec, 4, 16)
        print(f"{label}: GF(16) lower = {lower}, polynomial upper = {upper}")
        print(f"  binary witnesses {[u[0] for u in witnesses]}")
        print(f"  RREF spaces {counts16} over GF(16) and {counts2} over GF(2)")
        # Specialization cannot increase any of the minima. Equality
        # certifies the function-field answer even for arbitrary kernels.
        assert all(a <= b for a, b in zip(lower, upper))
        symbolic = poly
        if label == "plane":
            symbolic = tensor2([(1, 0), (0, 1), (2, 1 << 32)], mono)
        true = []
        for i, (a, b, minim) in enumerate(zip(lower, upper, minimizers), 1):
            assert b-a <= 1
            if a == b:
                true.append(a)
            else:
                hist = Counter(lift_rank(U, spec, symbolic) for U in minim)
                print(f"  i={i}, lift ranks for every specialized minimizer: {dict(hist)}")
                true.append(a if min(hist) <= 4-i else b)
        assert true == ([1, 3, 5, 8] if label == "split" else [3, 5, 6, 9])
        print(f"  certified function-field values {true}")


def pack(w, r):
    lengths = [0] * (r+1)
    lengths[0] = len(w)
    for c in w:
        if lengths[c] > lengths[c+1]:
            lengths[c+1] += 1
    return lengths[-1]


def brute(w, r):
    """Independent exact set packing on a bitmask of remaining sites."""
    masks = [sum(1 << j for j in pos)
             for pos in combinations(range(len(w)), r)
             if [w[j] for j in pos] == list(range(r))]
    counts = {0: 0}
    for mask in masks:
        for taken, count in list(counts.items()):
            if not taken & mask:
                counts[taken | mask] = max(counts.get(taken | mask, 0), count+1)
    return max(counts.values())


def word_checks():
    total = 0
    for r, N in [(2, 10), (3, 8), (4, 7)]:
        for n in range(1, N+1):
            for w in product(range(r), repeat=n):
                total += 1
                j = pack(w, r)
                assert j == brute(w, r)
                counts = [0] * r
                rz = 0
                for t, c in enumerate(w, 1):
                    counts[c] += 1
                    rz = max(rz, *(abs(r*v-t) for v in counts))
                assert r*j >= n-(2*r-1)*rz
    print(f"Compared greedy, exact packing and discrepancy for {total} words.")


def mixed_plane():
    # k = GF(2), pi = [e1, e2, (x,y)^t], D = span(1,x,y).
    # Test the mixed dimension against the plane polynomial.
    pairs = 0
    for u in range(6):
        cols = [[(0,0,0)]]
        for _ in range(u):
            cols = [[(2*w+row, x+(col==2 and row==0), y+(col==2 and row==1))
                     for w,x,y in word for row in (0,1) if col in (row,2)]
                    for word in cols for col in (0,1,2)]
        for j in range(6):
            mon = {(a,b): pos for pos,(a,b) in enumerate(
                (a,b) for a in range(u+j+1) for b in range(u+j+1-a))}
            shifts = [(a,b) for a in range(j+1) for b in range(j+1-a)]
            size = len(eliminate(
                sum(1 << (w*len(mon)+mon[x+a,y+b]) for w,x,y in word)
                for a,b in shifts for word in cols))
            assert 4*size == 2**u * (4*comb(j+2,2)+2*u*(j+1)+comb(u,2))
            pairs += 1
    print(f"Plane mixed Hilbert polynomial checked at {pairs} pairs.")


def monomial_flags():
    # Generic [I_r | X] with one column X of independent indeterminates.
    # Each bit uses a word and a monomial index.
    total = 0
    for r, nmax in [(2, 7), (3, 5), (4, 4)]:
        for n in range(1, nmax+1):
            mons = {}
            output_words = list(product(range(r), repeat=n))
            cols = [[] for _ in range((r+1)**n)]
            for i, w in enumerate(output_words):
                for bits in product(range(2), repeat=n):
                    pos = 0
                    powers = [0]*r
                    for letter, extra in zip(w, bits):
                        pos = pos*(r+1) + (r if extra else letter)
                        powers[letter] += extra
                    cols[pos].append((i, mons.setdefault(tuple(powers), len(mons))))
            L = len(mons)
            assert L == comb(n+r, r)
            piv = eliminate(sum(1 << (i*L+j) for i, j in col) for col in cols)
            cw = Counter(u//L for u in piv)
            assert len(piv) == sum(comb(n,j)*r**(n-j) for j in range(min(r,n)+1))
            for i, w in enumerate(output_words):
                a, b = pack(w, r), pack(w[::-1], r)
                h = lambda j: comb(j+r, r)
                assert h(a) <= cw[i] <= h(n-(r-1)*b)
                total += 1
    print(f"Flag inequalities and total ranks checked on {total} coordinates.")


if __name__ == "__main__":
    word_checks()
    mixed_plane()
    monomial_flags()
    specializations()
