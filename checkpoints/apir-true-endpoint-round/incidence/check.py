"""Exact 56-target, two-prime instance of the published fair-slot protocol."""
from itertools import combinations, product
from math import comb

M, L = 8, 5
LABELS = tuple(combinations(range(M), L))
PAIRS = tuple(combinations(range(M), 2))
G = 3**len(PAIRS)
SLOTS = 1 << (G - 1).bit_length()


def digits(code):
    out = []
    for _ in PAIRS:
        code, digit = divmod(code, 3)
        out.append(digit)
    assert code == 0
    return out


def ternary_translate(a, direction, sign):
    return sum(3**k * ((x + sign*d) % 3)
               for k, (x, d) in enumerate(zip(digits(a), direction)))


def direction(s):
    return [int(i in s and j in s) for i, j in PAIRS]


def binary_direction(s):
    return sum(1 << i for i in s)


def ternary_map(seed, vector):
    """The actual slot rotation in the paper, enumerating only this coset."""
    a = seed % G
    orbit = [a, ternary_translate(a, vector, 1), ternary_translate(a, vector, 2)]
    i = orbit.index(min(orbit))
    cycle = orbit[i:] + orbit[:i]
    blocks = [[b, b+G] if b+G < SLOTS else [b] for b in cycle]
    slots = sum(blocks, [])
    return slots[(slots.index(seed) + max(map(len, blocks))) % len(slots)] % G


def rank(columns):
    pivots = {}
    for column in columns:
        a = list(column)
        for i in range(len(a)):
            x = a[i]
            if x == 0:
                continue
            if i not in pivots:
                pivots[i] = [(x*y) % 3 for y in a]
                break
            a = [(u-x*v) % 3 for u, v in zip(a, pivots[i])]
    return len(pivots)


def cycle_fixture(start, words):
    x, y = 0, start
    lefts, rights, trace = set(), set(), []
    for k, b in enumerate(words):
        s = tuple(2*i+b[i] for i in range(3)) + (6, 7)
        v = direction(s)
        fwd = k % 2 == 0
        nx = x ^ binary_direction(s)
        ny = ternary_translate(y, v, 1 if fwd else -1)
        left, right = ((x, y), (nx, ny)) if fwd else ((nx, ny), (x, y))
        seeds = [u for u in (left[1], left[1]+G) if u < SLOTS and ternary_map(u, v) == right[1]]
        if not seeds:
            return None
        assert left[0] ^ binary_direction(s) == right[0]
        lefts.add(left)
        rights.add(right)
        trace.append((LABELS.index(s), left[0], seeds[0], right[0], right[1]))
        x, y = nx, ny
    assert (x, y) == (0, start) and len(lefts) == len(rights) == 4
    return trace


def main():
    assert len(LABELS) == comb(M, L) == 56
    n_lowerings = 0
    for s in LABELS:
        for k in range(3):
            for d in combinations(range(M), k):
                value = sum(set(d) <= set(e) <= set(s) for e in PAIRS)
                assert value % 3 == int(set(d) <= set(s))
                n_lowerings += 1
    print(f"Incidence lowering: {n_lowerings} exact comparisons over F3")
    partners = {(binary_direction(s), ternary_map(0, direction(s))) for s in LABELS}
    assert len(partners) == len(LABELS)
    print(f"Honest star: one left address, {len(partners)} distinct right addresses, 56 labels")
    words = list(product(range(2), repeat=3))
    evens = [b for b in words if sum(b) % 2 == 0]
    odds = [b for b in words if sum(b) % 2 == 1]
    words = sum(([e, o] for e, o in zip(evens, odds)), [])
    dirs = [direction(tuple(2*i+b[i] for i in range(3)) + (6, 7)) for b in words]
    assert all(sum((-1)**sum(b)*v[j] for b, v in zip(words, dirs)) == 0 for j in range(len(PAIRS)))
    assert rank(dirs) == 7 and all(rank(dirs[:i]+dirs[i+1:]) == 7 for i in range(8))
    print("Cube: integer alternating incidence sum vanishes; F3 rank 7; all eight deletions have rank 7")
    start = 0
    rows = cycle_fixture(start, words)
    assert rows is not None
    print("Actual rainbow cycle; columns are zero-based target, binary seed, ternary seed, right binary and ternary address codes:")
    for row in rows:
        print(*row)


if __name__ == "__main__":
    main()
