# SPDX-License-Identifier: Apache-2.0
"""Exact finite checks for the cuspidal cubic in Section 5.4.

Use Python 3.10 or later and the standard library. Run with python3 check_normalization.py.
The second test works directly with matrices over F_p(t). It exhausts a
specified finite alphabet of reduced row echelon entries, not the whole field.
No evaluation at numeric values of t and no floating point arithmetic are used.
"""
from itertools import accumulate, combinations, product
from math import comb


def require(ok, detail):
    if not ok:
        raise AssertionError(detail)


def section_counts():
    # Repeated multiplication by the original three monomials in the first
    # output coordinate, independent of the hypersurface proof in the paper.
    exponents = {0}
    sizes = [1]
    total = 0
    for n in range(1, 14):
        exponents = {a + b for a in exponents for b in (0, 1, 3)}
        require(exponents == set(range(3*n+1)) - {3*n-1}, ("exponents", n))
        plane = comb(n+2, 2) - (comb(n-1, 2) if n >= 3 else 0)
        require(len(exponents) == plane, ("plane sections", n))
        sizes.append(len(exponents))
        # Form the two lists separately, including all ties and endpoints.
        y = sorted(sizes[bin(w).count("1")] for w in range(2**n))
        x = sorted(3*j+1 for j in range(n+1) for _ in range(comb(n, j)))
        for i, (a, b) in enumerate(zip(accumulate(y), accumulate(x)), 1):
            require(b-a == i-1, ("minima", n, i, a, b))
            total += 1
        require(sum(x)-sum(y) == 2**n-1, ("full rank", n))
    print(f"PASS tensor exponents and sorted sums for n = 1..13, {total} ranks")


def echelon(m, i, p):
    # Work with the entire matrix multiplied by t(t-1), which preserves
    # k-dimensions. The pivot becomes t(t-1). A free entry ranges over
    # F_p, t, 1/t and 1/(t-1) before clearing this common denominator.
    # Each coefficient tuple lists the powers 0, 1, 2, 3 in that order.
    constants = [(0, (-a) % p, a, 0) for a in range(p)]
    alphabet = constants + [(0, 0, p-1, 1), (p-1, 1, 0, 0), (0, 1, 0, 0)]
    for pivots in combinations(range(m), i):
        free = [(r, c) for r, j in enumerate(pivots)
                for c in range(j+1, m) if c not in pivots]
        for values in product(alphabet, repeat=len(free)):
            rows = [[constants[0]]*m for _ in pivots]
            for r, j in enumerate(pivots):
                rows[r][j] = constants[1]
            for (r, c), v in zip(free, values):
                rows[r][c] = v
            yield list(zip(*rows))


def input_basis(n, normalized):
    # Each tensor product column is a single monomial on one output word.
    # The full space on the normalization uses the four cubics on P^1.
    one_site = [(0, 0), (1, 0), (0, 1), (0, 3)]
    if normalized:
        one_site.append((0, 2))
    basis = set()
    for word in product(one_site, repeat=n):
        col = sum(bit << j for j, (bit, _) in enumerate(word))
        basis.add((col, sum(deg for _, deg in word)))
    return sorted(basis)


def image_dimension(columns, basis, p):
    # Polynomial vectors are sparse k-vectors indexed by (output row, degree).
    # Compute k-rank by incremental elimination, including mixed coordinates.
    pivots = {}
    for col, shift in basis:
        v = {(r, e+shift): a for r, poly in enumerate(columns[col])
             for e, a in enumerate(poly) if a}
        while v:
            lead = min(v)
            a = v[lead]
            if lead not in pivots:
                inv = pow(a, -1, p)
                pivots[lead] = {k: (b*inv) % p for k, b in v.items()}
                break
            for k, b in pivots[lead].items():
                c = (v.get(k, 0)-a*b) % p
                if c:
                    v[k] = c
                else:
                    v.pop(k, None)
    return len(pivots)


def projection_tests():
    total = 0
    for p in (2, 3, 5):
        for n in (1, 2):
            m = 2**n
            y, x = (input_basis(n, flag) for flag in (False, True))
            counts = []
            minima = []
            for i in range(1, m+1):
                lo_y, lo_x = len(y)+1, len(x)+1
                count = 0
                for cols in echelon(m, i, p):
                    a = image_dimension(cols, y, p)
                    b = image_dimension(cols, x, p)
                    require(a <= b, ("inclusion", p, n, i, cols))
                    lo_y, lo_x = min(lo_y, a), min(lo_x, b)
                    count += 1
                require(lo_x-lo_y == i-1, ("difference", p, n, i, lo_y, lo_x))
                counts.append(count)
                minima.append((lo_y, lo_x))
                total += count
            expected = [(1, 1), (4, 5)] if n == 1 else [(1, 1), (4, 5), (7, 9), (13, 16)]
            require(minima == expected, ("minimum pairs", p, n, minima))
            print(f"PASS F_{p}(t), n = {n}, matrices by rank {counts}, minima (Y, X) {minima}")
    print(f"PASS {total} exact quotient tests over rational function fields")

    # The formula for differences of minima need not hold for a fixed map.
    first = [((1,),), ((0,),)]
    a, b = (image_dimension(first, input_basis(1, flag), 2) for flag in (False, True))
    require((a, b) == (3, 4), ("fixed projection", a, b))
    print("PASS n = i = 1, projection to e1 has loss 1 but the minima differ by 0")


if __name__ == "__main__":
    section_counts()
    projection_tests()
