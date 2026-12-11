"""Exact controls for GROUP.md. Standard library, integer arithmetic."""

from collections import Counter
from itertools import product


def matmul(left, right):
    return [
        [sum(a * b for a, b in zip(row, column)) for column in zip(*right)]
        for row in left
    ]


def flip_matrix(bits):
    size = len(bits)
    return [
        [int(i == j) * (1 - 2 * bits[i]) for j in range(size)] + [bits[i]]
        for i in range(size)
    ] + [[0] * size + [1]]


def check_cube(size):
    cube = tuple(product((0, 1), repeat=size))
    for g, h in product(cube, repeat=2):
        gh = tuple(a ^ b for a, b in zip(g, h))
        assert matmul(flip_matrix(g), flip_matrix(h)) == flip_matrix(gh)
    for j in range(size):
        assert set(cube) == {
            tuple(b ^ (k == j) for k, b in enumerate(g)) for g in cube
        }
    return len(cube) ** 2


def check_packets(rows, cols, modulus):
    cube = tuple(product((0, 1), repeat=cols))
    count = 0
    for uid in range(rows * cols):
        unit_row, unit_col = divmod(uid, cols)
        for g, i, j in product(cube, range(rows), range(cols)):
            y = tuple(b ^ (k == j) for k, b in enumerate(g))
            answer1 = [int(k == unit_row) * g[unit_col] for k in range(rows)]
            answer2 = [int(k == unit_row) * y[unit_col] for k in range(rows)]
            recovered = (1 - 2 * g[j]) * (answer2[i] - answer1[i])
            expected = int(uid == i * cols + j)
            difference = recovered - expected
            assert (difference % modulus if modulus else difference) == 0
            count += 1
    return count


def pair_product(left, right, p):
    a, b, c, d = left
    x, y, z, w = right
    return tuple(k % p for k in (a*x+b*z, a*y+b*w, c*x+d*z, c*y+d*w))


def check_semisimple(p):
    # Count maps C2^2 -> GL_2(F_p) by their simultaneous eigenspace characters.
    identity = (1, 0, 0, 1)
    inv = [
        m for m in product(range(p), repeat=4)
        if pair_product(m, m, p) == identity
    ]
    types = Counter()
    for a, b in product(inv, repeat=2):
        if pair_product(a, b, p) != pair_product(b, a, p):
            continue
        multiplicities = []
        for x, y in product((1, p - 1), repeat=2):
            eigenspace = sum(
                all(value % p == 0 for value in (
                    a[0]*i+a[1]*j-x*i, a[2]*i+a[3]*j-x*j,
                    b[0]*i+b[1]*j-y*i, b[2]*i+b[3]*j-y*j,
                ))
                for i, j in product(range(p), repeat=2)
            )
            multiplicities.append({1: 0, p: 1, p*p: 2}[eigenspace])
        assert sum(multiplicities) == 2
        types[tuple(multiplicities)] += 1
    # 4 repeated-character types have size 1. Each of the 6 unordered
    # distinct-character types has (p+1)p ordered transverse eigenline pairs.
    assert len(types) == 10
    assert Counter(types.values()) == {1: 4, p*(p+1): 6}
    return len(types), sum(types.values())


def modular_rank(rows, p):
    pivots = {}
    for row in rows:
        work = [v % p for v in row]
        for j, value in enumerate(work):
            if not value:
                continue
            if j not in pivots:
                inv = pow(value, -1, p)
                pivots[j] = [entry*inv % p for entry in work]
                break
            work[:] = [(entry-value*basis_entry) % p
                       for entry, basis_entry in zip(work, pivots[j])]
    return len(pivots)


def check_hankel(p):
    data = ((1, 0, 1, 1), (0, 1, 1, 0))
    cube = range(1 << len(data[0]))
    rows = []
    for u, x in product(cube, data):
        rows.append([sum(bit*((u ^ v) >> j & 1) for j, bit in enumerate(x))
                     for v in cube])
    extended = [([0]*len(row) + row) for row in rows]
    extended.extend([row + [0]*len(row) for row in rows])
    rank = modular_rank(rows, p)
    double_rank = modular_rank(extended, p)
    assert rank == (3 if p == 2 else 5)
    assert double_rank == 2*rank
    return rank, double_rank


if __name__ == "__main__":
    print("Integer affine group laws checked:", check_cube(4))
    for modulus in (0, 2, 3, 5):
        print("Native modulus", modulus or "Z", "unit tests:", check_packets(3, 4, modulus))
    for prime in (2, 3, 5):
        print("Hankel ranks over", prime, "with and without coset, respectively:", check_hankel(prime)[::-1])
    for prime in (3, 5):
        print("GL2 over", prime, "types and maps:", check_semisimple(prime))
