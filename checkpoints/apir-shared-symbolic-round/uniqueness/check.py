"""Direct binary row-rank and annihilator check for genuine cubic queries."""
from itertools import combinations
from math import comb


def rank(values):
    pivots = {}
    for x in values:
        while x:
            k = x.bit_length() - 1
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def mask(indices):
    return sum(1 << j for j in indices)


def rows(q, triples, r):
    val = sum(1 << k for k, b in enumerate(triples) if (q & b) == b)
    grad = []
    for j in range(r):
        d = 1 << j
        grad.append(sum(1 << k for k, b in enumerate(triples)
                        if b & d and (q & (b ^ d)) == (b ^ d)))
    return [val, *grad]


def contract(bank, v, r):
    out = 0
    for j in range(r):
        if v & (1 << j):
            out ^= bank[1+j]
    return out


def exterior_columns(row, triples, quadruple_index, r):
    # Columns of u -> u wedge row in the public four-subset basis.
    exterior = []
    for j in range(r):
        d = 1 << j
        z = 0
        for i, triple in enumerate(triples):
            if not (triple & d) and row & (1 << i):
                z ^= 1 << quadruple_index[triple | d]
        exterior.append(z)
    assert rank(exterior) == r - 1
    return exterior


if __name__ == '__main__':
    r = 9
    triples = list(map(mask, combinations(range(r), 3)))
    quads = list(map(mask, combinations(range(r), 4)))
    indices = {quad: i for i, quad in enumerate(quads)}
    banks = [rows(q, triples, r) for q in range(1 << r)]
    good = [q for q in range(1 << r) if q.bit_count() >= 8]
    count = 0
    for q in good:
        left = banks[q]
        for i, v in enumerate(triples):
            right = banks[q ^ v]
            assert rank(left + right) == rank(left) + rank(right)
            first = contract(left, v, r)
            assert (first ^ contract(right, v, r)) == 1 << i
            exterior = exterior_columns(first, triples, indices, r)
            assert contract([0, *exterior], v, r) == 0
            count += 1
    assert len(good) == sum(comb(r, k) for k in range(8, r + 1))
    print(f"native binary cubic: {len(good)} good full addresses, {len(triples)} target triples;"
          f" {count} actual direct-sum certificates, unit rows, and rank-{r-1} annihilators")
