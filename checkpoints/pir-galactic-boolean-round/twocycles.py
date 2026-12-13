"""Two cyclic factors. All tests solve the actual binary edge equations."""
from itertools import combinations, product


def equations(P, Q, b, columns):
    stride = P*Q
    for i, (a, c, x, y) in enumerate(columns):
        assert 0 <= a < 1 << b and 0 <= c < 1 << b
        for u, v in product(range(P), range(Q)):
            l = u*Q+v
            r = ((u+x) % P)*Q+(v+y) % Q
            yield (a << (b*l)) | (c << (b*(r+stride))), 1 << i


def solve(P, Q, b, columns):
    rows = {}
    for w, z in equations(P, Q, b, columns):
        while w:
            j = w.bit_length()-1
            if j not in rows:
                rows[j] = w, z
                break
            v, a = rows[j]
            w ^= v
            z ^= a
        if not w and z:
            return None
    # Each bit in a solution entry is the answer bit on one unit database.
    answers = [0]*(2*P*Q*b)
    for j in sorted(rows):
        w, z = rows[j]
        w ^= 1 << j
        while w:
            z ^= answers[w.bit_length()-1]
            w ^= 1 << (w.bit_length()-1)
        answers[j] = z
    for w, target in equations(P, Q, b, columns):
        value = 0
        while w:
            value ^= answers[w.bit_length()-1]
            w ^= 1 << (w.bit_length()-1)
        assert value == target
    return answers


def family(b, H):
    return [(1 << j, 1 << j, j+x, -j+y)
            for j in range(b) for x, y in [(0, 0), (H, 0), (0, H)]] + [
        (3 << j, 3 << j, j+1, -j) for j in range(b-1)]


def exact(b, H):
    P = 2*H
    columns = family(b, H)
    N = len(columns)
    assert N == 4*b-1
    answers = solve(P, P, b, columns)
    assert answers is not None
    print("b =", b, "factor =", P, "N =", N, "unit tests =", N*N*P*P)
    if b > 3:
        return
    count = 0
    for db in range(1 << N):
        table = []
        for k in range(2*P*P):
            word = sum(((answers[b*k+j] & db).bit_count() % 2) << j
                       for j in range(b))
            table.append(word)
        for i, (a, c, x, y) in enumerate(columns):
            seen = set()
            for u, v in product(range(P), repeat=2):
                r = ((u+x) % P)*P+(v+y) % P
                seen.add(r)
                value = ((table[u*P+v] & a) ^ (table[P*P+r] & c)).bit_count() % 2
                assert value == db >> i & 1
                count += 1
            assert len(seen) == P*P
    print("all databases, targets and seeds =", count)


def test_anchors():
    b = 2
    columns = [(a, a, x, y) for a in [1, 2, 3] for x, y in product(range(2), range(4))]
    # Translation moves every nonempty list to a list containing a zero shift.
    # GL_2(F2) and reordering let us fix its first control as 1.
    fixed = columns.pop(0)
    hist = {}
    for tail in combinations(columns, 6):
        col = (fixed,)+tail
        # A convenient symmetry reduction. There is an anchor at some
        # address iff two distinct nonzero controls occur there.
        common = len({(x, y) for a, c, x, y in col}) < len(col)
        feasible = solve(2, 4, b, col) is not None
        hist[common, feasible] = hist.get((common, feasible), 0)+1
    print("2 x 4, 7 labels with fixed first, (anchor, feasible):", sorted(hist.items()))
    assert not hist.get((True, True))
    assert sum(hist.values()) == 100947
    assert solve(4, 4, b, family(b, 2)) is not None
    for P in (2, 4, 8):
        for b in (1, 2, 3):
            H = P//2
            cols = [(1 << j, 1 << j, x, y) for j in range(b)
                    for x, y in [(0, 0), (H, 0), (0, H)]]
            assert solve(P, P, b, cols) is not None
            # Deliberately add one more shift with the first control.
            for x, y in product(range(P), repeat=2):
                assert solve(P, P, b, cols+[(1, 1, x, y)]) is None
    print("anchor equality and all 252 one-column tests: OK")


if __name__ == "__main__":
    for b in range(1, 9):
        exact(b, 1 << (b-1).bit_length())
    for b in range(2, 9):
        H = 1 << ((b-1).bit_length()-1)
        assert H < b
        assert solve(2*H, 2*H, b, family(b, H)) is None
    print("seven lower scales fail as predicted")
    test_anchors()
