"""Finite honest-edge calibration and exact rank/diagonal checks in F_7."""
from itertools import chain, product

PRIME = 7
OMEGA = 2
BLOCKS = (0b00011, 0b00110, 0b01100, 0b11000)
BITS = 5
N = 2**BITS
V = (0, 1, 16, 17)


def subsets(bits):
    sub = bits
    while True:
        yield sub
        if not sub:
            break
        sub = (sub - 1) & bits


def rank(rows):
    pivots = {}
    for raw in rows:
        v = [entry % PRIME for entry in raw]
        for pivot in sorted(pivots):
            c = v[pivot]
            if c:
                v = [(x - c*y) % PRIME for x, y in zip(v, pivots[pivot])]
        if any(v):
            pivot = next(i for i, x in enumerate(v) if x)
            inv = pow(v[pivot], -1, PRIME)
            pivots[pivot] = [inv*x % PRIME for x in v]
    return len(pivots)


def phase(i, z):
    matches = sum((i ^ z) & u == 0 for u in BLOCKS)
    return pow(OMEGA, matches, PRIME)


def local_phase(addr, c, z, modulus):
    total = 0
    for block in BLOCKS:
        ones = block & z
        for other in subsets(block ^ ones):
            sign = (-1)**other.bit_count()
            total += sign*((addr[ones | other]+c) % modulus)
    return pow(OMEGA, total % 3, PRIME)


def moment_test():
    names = sorted(set(chain.from_iterable(subsets(u) for u in BLOCKS)))
    m = 1 << len(names).bit_length()
    checks = 0
    wraps = 0
    for x in (dict.fromkeys(names, m-1), {u: (5*u+2) % m for u in names}):
        for i in range(N):
            active = [u for u in names if u & ~i == 0]
            c = next(c for c in range(len(names)+1)
                     if all((x[u]+c) % m != m-1 for u in active))
            y = {u: (v+int(u in active)) % m for u, v in x.items()}
            wraps += any(y[u] < x[u] for u in names)
            for z in range(N):
                assert local_phase(y, c, z, m) == local_phase(x, c, z, m)*phase(i, z) % PRIME
                checks += 1
    print("True moment directions:", len(names), "modulus:", m,
          "wrapped honest edges:", wraps, "exact column-phase checks:", checks)


def matrix_test(label, good, active):
    good = set(good)
    active = set(active) & good
    target = [1+z % 6 if z in good else 0 for z in range(N)]
    R = []
    for i in range(N):
        row = []
        for z in range(N):
            v = 1 + (i + 5*z + i*z) % 6
            if i != z and (i ^ z) in V and z not in active:
                v = 0
            row.append(v)
        R.append(row)
    L = [[(target[z]*int(i == z)-phase(i, z)*R[i][z]) % PRIME
          for z in range(N)] for i in range(N)]
    assert any(R[i][z] != R[z][i] for z in good for i in range(N))
    ranks = rank(L), rank(R)
    principal_ranks = [rank([[M[i][z] for z in good] for i in good]) for M in (L, R)]
    incidence = []
    for d in V[1:]:
        E = 0
        for name in BLOCKS:
            if name & d:
                E |= name
        coef = [[phase(i, z)*pow(phase(i ^ d, z), -1, PRIME) % PRIME
                 for z in range(N)] for i in range(N)]
        assert rank(coef) <= 2**E.bit_count()
        mixed = [[(L[i][z]*R[i ^ d][z]-coef[i][z]*R[i][z]*L[i ^ d][z]) % PRIME
                  for z in range(N)] for i in range(N)]
        for i in range(N):
            for z in range(N):
                expected = target[z]*(int(i == z)*R[i ^ d][z]
                                      -int(i ^ d == z)*coef[i][z]*R[i][z])
                assert mixed[i][z] == expected % PRIME
        keep = [i for i in good if i ^ d in good]
        trimmed = [[mixed[i][z] for z in good] for i in keep]
        awake = {z for z in good if (z ^ d) in good and R[z ^ d][z]}
        constrained_pairs = {min(z, z ^ d) for z in awake}
        assert len(constrained_pairs) <= rank(trimmed) <= (1+rank(coef))*principal_ranks[0]*principal_ranks[1]
        pairs = {min(z, z ^ d) for z in awake}
        assert len(pairs) <= rank(mixed) <= (1+rank(coef))*ranks[0]*ranks[1]
        incidence.append(len(awake))
    realized_active = {z for z in good if any((z ^ d) in good and R[z ^ d][z] for d in V[1:])}
    silence = good - realized_active
    largest = max(sum((i ^ d) in silence for d in V) for i in range(N))
    assert sum(ranks) >= largest
    if len(realized_active)*2 < len(good):
        assert largest*N*2 >= len(good)*len(V)
    else:
        assert 2*(len(V)-1)*max(incidence) >= len(good)
    print(label, "good", len(good), "active", len(realized_active), "ranks", ranks,
          "active by shift", incidence, "largest inactive coset occupancy", largest)


def common_site_test():
    # The same complete dyadic moment-translation geometry on three label bits.
    bits = 3
    names = (0, 1, 2, 4)
    m = 8
    sites = list(product(range(m), repeat=len(names)))
    h = 3
    left = [{x: set() for x in sites} for _ in range(h)]
    right = [{x: set() for x in sites} for _ in range(h)]
    for i in range(2**bits):
        for x in sites:
            y = tuple((v+int((u & ~i) == 0)) % m for u, v in zip(names, x))
            ch = (x[0]*y[1]+y[2]*i+x[3]) % h
            left[ch][x].add(i)
            right[ch][y].add(i)
    counts = []
    for lbank, rbank in zip(left, right):
        lc = [sum(i in row for row in lbank.values()) for i in range(2**bits)]
        rc = [sum(i in row for row in rbank.values()) for i in range(2**bits)]
        assert lc == rc
        counts.append(lc)
    ch = max(range(h), key=lambda c: sum(v*v for v in counts[c]))
    x = max(sites, key=lambda x: sum(counts[ch][i] for i in left[ch][x]))
    y = max(sites, key=lambda y: len(left[ch][x] & right[ch][y]))
    common = left[ch][x] & right[ch][y]
    numer = sum(v*v for v in counts[ch])
    assert len(common)*len(sites)**2 >= numer
    assert numer*h*h >= (2**bits)*len(sites)**2
    print("Whole-edge channel choices:", 2**bits*len(sites), "edges,", h,
          "channels; common sites", x, y, "common targets", sorted(common))


if __name__ == "__main__":
    moment_test()
    common_site_test()
    matrix_test("mostly inactive", range(N), [0, 9, 11])
    matrix_test("mostly active, irregular diagonal", [z for z in range(N) if z % 3], range(N))
