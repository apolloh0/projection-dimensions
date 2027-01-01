# SPDX-License-Identifier: Apache-2.0
"""Exact examples for the companion review. Standard Python 3.10+, no -O.
The specializations below certify nonzero minors over F_3(s).
They are not computations on a replacement smooth curve.
"""
import itertools
from math import comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def basis(rows, p=3):
    """Sparse Gaussian elimination. Return basis vectors and pivot input indices."""
    pivots, indices = {}, []
    for idx, row in enumerate(rows):
        v = {k: x % p for k, x in row.items() if x % p}
        while v:
            key = max(v)
            if key not in pivots:
                inv = pow(v[key], -1, p)
                pivots[key] = {k: x * inv % p for k, x in v.items()}
                indices.append(idx)
                break
            f = v[key]
            for k, x in pivots[key].items():
                b = (v.get(k, 0) - f * x) % p
                if b:
                    v[k] = b
                else:
                    v.pop(k, None)
    return list(pivots.values()), indices


def mul(u, v):
    # F_3[c,t]/(c^3), after setting s = 0 in F_3[s,c,t]/(c^3-s).
    result = {}
    for (a, b), x in u.items():
        for (i, j), y in v.items():
            if a + i < 3:
                key = (a + i, b + j)
                result[key] = (result.get(key, 0) + x * y) % 3
    return {k: x for k, x in result.items() if x}


def sub(u, v):
    return {k: (u.get(k, 0) - v.get(k, 0)) % 3
            for k in set(u) | set(v) if u.get(k, 0) != v.get(k, 0)}


def nonsplit():
    one, t, z, y = {(0, 0): 1}, {(0, 1): 1}, {(1, 0): 1, (0, 2): 1}, {(0, 3): 1}
    assert mul(y, y) == mul(mul(z, z), z)
    zero = {}
    columns = [(one, zero), (z, zero), (y, zero), (zero, one), (zero, z),
               (mul(z, z), y), (mul(z, y), mul(z, z))]
    U = [sub(f, mul(t, g)) for f, g in columns]
    assert len(basis(U)[0]) == 7
    pairs = list(itertools.combinations_with_replacement(range(7), 2))
    rows = [mul(U[i], U[j]) for i, j in pairs]
    assert all(0 <= a < 3 and 0 <= b <= 6 for row in rows for a, b in row)
    pivots, indices = basis(rows)
    assert len(pivots) == 21
    print("At s=0, c^3=0: rank of 28 symmetric products in 21 coordinates = 21.")
    print("Independent products (1-based indices):",
          " ".join(f"{pairs[i][0]+1}{pairs[i][1]+1}" for i in indices))
    A = [one]
    for n in range(1, 13):
        A, _ = basis(mul(a, u) for a in A for u in U)
        assert len(A) == (7 if n == 1 else 9*n + 3)
    print("Projected product dimensions agree through n=12. This tests one map, not optimality.")

    # Independent lower bound for unprojected dimension. The further specialization
    # c=0, z=t^2, y=t^3 gives an explicit matrix over F_3 for each n.
    coeffs = [{(i, b): x for i, poly in enumerate(pair)
               for (a, b), x in poly.items() if a == 0} for pair in columns]
    def append(row, col):
        d = {}
        for (word, b), x in row.items():
            for (i, j), y0 in col.items():
                key = (word*2+i, b+j)
                d[key] = (d.get(key, 0) + x*y0) % 3
        return d
    V = [{(0, 0): 1}]
    counts = []
    for n in range(1, 7):
        V, _ = basis(append(v, col) for v in V for col in coeffs)
        counts.append(len(V))
        assert counts[-1] == 7*n*2**(n-1)
    print("Full tensor ranks at c=0 for n=1..6:", counts)


def sparse():
    # Enumerate actual support, including the repeated exponent for b=0.
    tests = 0
    for b in range(9):
        a = 2*b+2
        all_last = {0}
        for j in range(41):
            if j:
                all_last = {x+y for x in all_last for y in {0, 1, a-1, a}}
            for n in range(max(2*b, j, 1), 41):
                available = {x+a*k for x in all_last for k in range(n-j+1)}
                expected = ((2*b+1-2*j)*n+j*(j-1) if j <= b else
                            max(0, 2*b-j)*max(0, 2*b+1-j))
                assert a*n + 1 - len(available) == expected
                if not b:
                    assert expected == (n if j == 0 else 0)
                tests += 1
    print("Distinct support counts checked:", tests)
    # The proposed upper bound is automatic for n<N. In the nontrivial
    # range compare it with the exact sparse formula (not an enumeration).
    tests = 0
    for b, r in itertools.product(range(7), (2, 3, 5)):
        a = 2*b+2
        q = r*a
        N = q*(q+1)-1
        for n in (N, N+1, 2*N):
            delta = sum(comb(n, j)*(r-1)**(n-j)*
                        ((2*b+1-2*j)*n+j*(j-1) if j <= b else
                         max(0,2*b-j)*max(0,2*b+1-j)) for j in range(max(1,2*b)))
            # Stream binom(n,s)*(r-1)^(n-s) to avoid large factorials.
            weight = (r-1)**n
            bound = 0
            for i in range(N):
                bound += weight*(q*i+1)
                weight, remainder = divmod(weight*(n-i), (i+1)*(r-1))
                assert remainder == 0
            assert delta <= bound
            tests += 1
    print("Comparisons of the proposed bound with the sparse formula at n>=N:", tests)


def quotient_scan():
    """Specialize c=0, s=0. Enumerate all constant F_3 kernel lines at n=2.

    Each vector in column j is a pair of monomials in t. None means zero.
    In the ordered product basis 00,01,10,11, normalize the first nonzero
    entry of the kernel vector v to one. Subtract that multiple of v.
    """
    from collections import Counter
    columns = [(0, None), (2, None), (3, None), (None, 0), (None, 2), (4, 3), (5, 4)]
    hist = Counter()
    minimizers = []
    for v in itertools.product(range(3), repeat=4):
        h = next((i for i, x in enumerate(v) if x), None)
        if h is None or v[h] != 1:
            continue
        rows = []
        for u, w in itertools.product(columns, repeat=2):
            row = {}
            for i, (x, z) in enumerate(itertools.product(u, w)):
                if x is None or z is None:
                    continue
                for j in range(4):
                    if j != h:
                        key = (j, x+z)
                        row[key] = row.get(key, 0) + int(i == j) - int(i == h)*v[j]
            rows.append(row)
        rank = len(basis(rows)[0])
        hist[rank] += 1
        if rank == 21:
            minimizers.append(v)
    assert hist == {21: 1, 22: 3, 23: 9, 24: 27}
    assert minimizers == [(0, 1, 2, 0)]
    print("n=2, c=0. Specialized ranks for 40 F_3 kernel lines:", sorted(hist.items()))
    print("Unique rank-21 kernel in that scan:", minimizers[0])


def fibre_test():
    """All F_2 subspaces in A = F_2[x,y]/(x^2,y^2), basis 1,x,y,xy.

    Elements are represented by four bits. Addition of elements is XOR.
    For [e1,e2,(x,y)^T], determinants with e1 give <1,y> and with e2
    give <1,x>. A subspace contains a unit iff some element has low bit 1.
    """
    spaces = {frozenset((0,))}
    for v in range(1, 16):
        spaces |= {U | {z ^ v for z in U} for U in spaces}
    assert len(spaces) == 67

    def product_with_frame(U, direction):
        # The new space is U plus xU (direction=1) or yU (direction=2).
        mask = 0b0101 if direction == 1 else 0b0011
        return frozenset(u ^ ((v & mask) << direction) for u in U for v in U)

    proper = [U for U in spaces if len(U) < 16 and any(z & 1 for z in U)]
    for U in proper:
        assert max(len(product_with_frame(U, j)) for j in (1, 2)) > len(U)
    assert len(proper) == 50
    print("Nonreduced fibre. Proper subspaces containing a unit with strict growth:", len(proper))

    profile = {}
    for tup in itertools.product((1, 2), repeat=4):
        U = frozenset((0, 1))
        stalls = 0
        for j in tup:
            W = product_with_frame(U, j)
            stalls += int(len(W) == len(U) < 16)
            U = W
        rank = len(U).bit_length() - 1
        profile[rank] = profile.get(rank, 0) + 1
        if rank < 4:
            assert stalls >= 2
    assert profile == {2: 2, 4: 14}
    print("Four frame choices. Repetition has rank 2, all 14 mixed words have rank 4.")


if __name__ == "__main__":
    nonsplit()
    quotient_scan()
    sparse()
    fibre_test()
