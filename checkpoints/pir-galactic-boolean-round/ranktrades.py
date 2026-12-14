"""Verify the exact 3 x 3 binary support minimum, using only Python integers."""
from collections import Counter
from itertools import product, combinations


# A map is numbered by the three base-8 digits giving its columns.
def linear(a, b, c):
    return (0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c)


maps = [linear(*xyz) for xyz in product(range(8), repeat=3)]
gl = [x for x in maps if len(set(x)) == 8]
assert len(gl) == 168


def direction_orbits():
    # d(z) is the nonzero difference between two omitted values.
    # Domain and range basis changes act independently.
    seen = set()
    for d in product(range(1, 8), repeat=7):
        if d in seen:
            continue
        full = (0,) + d
        for change in gl:
            perm = tuple(full[i] for i in change[1:])
            for out in gl:
                seen.add(tuple(out[x] for x in perm))
        yield d
    assert len(seen) == 7**7


def omitted_pairs(d):
    # For each direction d_i, store one representative of F_2^3 / <d_i>.
    # Translating every matrix by one map gives the same test.
    def reduce_tuple(vec):
        return tuple(min(v, v ^ a) for v, a in zip(vec, d))

    translations = {reduce_tuple(x[1:]) for x in maps}
    choices = [[v for v in range(8) if v < (v ^ a)] for a in d]
    done = set()
    for base in product(*choices):
        if base in done:
            continue
        done.update(tuple(a ^ b for a, b in zip(base, y)) for y in translations)
        yield tuple((v, v ^ a) for v, a in zip(base, d))
    assert len(done) == 4**7


def outer(u, v):
    return sum(u << (6 - 3*j) for j in range(3) if v >> j & 1)


def fibers():
    # Nonzero elements of the 14 additive subgroups of allowed differences.
    lines = range(1, 8)
    return [frozenset(outer(u, v) for u in lines) for v in lines] + [
        frozenset(outer(u, v) for v in lines) for u in lines]


directions = fibers()
assert len(set(directions)) == 14
neighbors = [[frozenset(i ^ a for a in H) for H in directions] for i in range(512)]


def prune(S):
    while True:
        keep = {x for x in S if all(not nb.isdisjoint(S) for nb in neighbors[x])}
        if keep == S:
            return S
        S = keep


def force_sign(S):
    # Each size-two intersection imposes opposite coefficients, including zero.
    sign = {min(S): 1}
    pending = list(sign)
    while pending:
        x = pending.pop()
        for nb in neighbors[x]:
            adj = nb & S
            if len(adj) == 1:
                y, = adj
                if y not in sign:
                    sign[y] = -sign[x]
                    pending.append(y)
                assert sign[x] == -sign[y]
    assert set(sign) == S
    assert all(sign[x] + sum(sign[y] for y in nb & S) == 0
               for x in S for nb in neighbors[x])
    return sign


def check_witness(sign):
    plus = sorted(x for x, v in sign.items() if v == 1)
    minus = sorted(x for x, v in sign.items() if v == -1)
    assert len(plus) == len(minus) == 20
    print("plus ", *plus)
    print("minus", *minus)
    for z, v in combinations(range(1, 8), 2):
        assert Counter((maps[x][z], maps[x][v]) for x in plus) == Counter(
            (maps[x][z], maps[x][v]) for x in minus)
    coeff = Counter()
    for t in range(512):
        value = sum(s*(-1)**((t & x).bit_count()) for x, s in sign.items())
        if maps[t] not in gl:
            assert value == 0
        else:
            coeff[abs(value)] += 1
    assert sum(a*a*n for a, n in coeff.items()) == 512*40
    rank_one = [a for a in range(512) if len(set(maps[a])) == 2]
    assert len(rank_one) == 49
    assert all(sum(sign.get(x ^ a, 0) for a in rank_one) == -7*sign.get(x, 0)
               for x in range(512))
    print("absolute Walsh sums at invertible matrices", sorted(coeff.items()))
    print("21 plane tests and 512 adjacency equations passed")


def search():
    # A relation of size <42 can miss two outputs at each of the 7 inputs.
    # Use a precomputed table of allowed labels for each of these filters.
    allow = {(i, min(a, b), max(a, b)):
             frozenset(x for x in range(512) if maps[x][i] not in (a, b))
             for i in range(1, 8) for a, b in combinations(range(8), 2)}
    hist = Counter()
    count = 0
    success = None
    for d in direction_orbits():
        count += 1
        for pairs in omitted_pairs(d):
            S = set(range(512))
            for z, (a, b) in enumerate(pairs, 1):
                S.intersection_update(allow[z, a, b])
            S = prune(S)
            hist[len(S)] += 1
            if S:
                witness = force_sign(S)
                if len(S) < 42:
                    assert len(S) == 40
                    success = witness
    print("direction orbits", count, "filters", sum(hist.values()))
    print("surviving set sizes and counts", sorted(hist.items()))
    assert success and hist[40] == 1
    return success


if __name__ == "__main__":
    check_witness(search())
