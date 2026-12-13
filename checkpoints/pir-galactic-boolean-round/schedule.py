"""Exact F_2 arrays for SCHEDULE.md. Python 3.10+, uses margins.py."""
from functools import cache
from itertools import combinations, product
from math import comb
from margins import fibre, margins, xor_update, enlarge


@cache
def pieces(size):
    G = {(0,), (1,), (2,)}
    T, _, _ = fibre(G, (1,), size, (size-1)//2)
    assert T
    C = margins(T, size)
    C.remove(())
    assert all(len(m)*2 >= size for m in C)
    return (sorted(tuple(x[0] for x in word) for word in T),
            sorted(tuple((i, s[0]) for i, s in M) for M in C))


def depth(d, ell):
    # R_max(r) is nondecreasing. Each failure eliminates at least
    # ceil(floor(r/ell)/2) live slots when r remain.
    r = d
    steps = 0
    while r >= ell:
        r -= (r//ell+1)//2
        steps += 1
    return steps


def build(d, ell, m):
    limit = (m+ell-1)//ell
    k = depth(d, ell)-1
    A = set()
    leaves = [0, 0]
    zeros = (0,)*m

    def visit(j, cost, live, words, marks, f):
        r = len(live)
        assert max(cost) <= (j+ell-1)//ell
        if r < ell:
            leaves[0] += 1
            return
        assert max(cost[i] for i in live)-min(cost[i] for i in live) <= 1
        assert ell*sum(cost[i] for i in live) <= r*j
        assert f <= k
        if j == m:
            leaves[1] += 1
            for mask in product(range(2), repeat=len(marks)):
                word = list(words)
                for bit, (i, g, x) in zip(mask, marks, strict=True):
                    if bit:
                        assert not word[i][g]
                        word[i] = word[i][:g]+(x,)+word[i][g+1:]
                assert all(sum(v != 0 for v in z) <= limit for z in word)
                assert sum(sum(w) % 3 != 1 for w in zip(*word, strict=True)) <= f
                xor_update(A, tuple(word))
            return
        J = sorted(live, key=lambda i: (cost[i], i))[:r//ell]
        T, C = pieces(len(J))
        charged = cost.copy()
        for i in J:
            charged[i] += 1
        for t in T:
            nxt = words.copy()
            for i, y in zip(J, t, strict=True):
                nxt[i] = nxt[i][:j]+(y,)+nxt[i][j+1:]
            visit(j+1, charged, live, nxt, marks, f)
        for M in C:
            lost = [(J[a], j, x) for a, x in M]
            new = live-{i for i, _, _ in lost}
            nxt = cost.copy()
            for i, _, _ in lost:
                nxt[i] += 1
            visit(j+1, nxt, new, words, marks+lost, f+1)

    visit(0, [0]*d, set(range(d)), [zeros]*d, [], 0)
    for J in combinations(range(d), d-ell):
        marginal = set()
        for word in A:
            xor_update(marginal, tuple(word[i] for i in J))
        assert marginal == {(zeros,)*(d-ell)}
    print("weak", d, ell, m, "k,t", k, limit, "dropped,kept", *leaves, "words", len(A))
    return A, k, limit


def finish(d, ell, m):
    A, k, limit = build(d, ell, m)
    # Add one axis. For ell=2 use e_1. For ell=3,4 demonstrate
    # composition with a 3-slot-capable two-axis interpolator.
    G = {(0,), (1,), (2,)}
    tables = {1: {((1,),)}}
    width = 1
    if ell > 2:
        assert ell <= 4
        width = 2
        old = tables.copy()
        tables = {1: {((1, 0),)}}
        for n in range(2, ell):
            T, _, _ = fibre(G, (1,), n, (n-1)//2)
            tables[n], _ = enlarge(G, (1,), n, T, old, 1)
    P, edits = enlarge(None, (1,)*m, d, A, tables, width)
    z = (0,)*(width+m)
    for t in P:
        for x in t:
            assert not any(x[:width]) or not any(x[width:])
            assert sum(y != 0 for y in x[width:]) <= limit
            assert sum(y != 0 for y in x[:width]) <= 1
        wrong = [sum(axis) % 3 != 1 for axis in zip(*t, strict=True)]
        assert sum(wrong[:width]) < width or sum(wrong[width:]) <= k
    for i in range(d):
        out = set()
        for t in P:
            xor_update(out, t[:i]+t[i+1:])
        assert out == {(z,)*(d-1)}
    print("full", "external axes", width, "terms added", edits, "words", len(P))


def numeric():
    # The theorem uses the exact worst-case failure depth, without logs.
    q = 3**8
    for d in (2, 5, 13, 64, 1024, 10**6, 2**80):
        k = max(1, depth(d, 2)-1)
        m = 12*k
        M, P = q**m, q**(8*k)

        def size(j):
            return sum(comb(m, i)*(q-1)**i for i in range(j+1))
        b = M+(P-1)*size(k)
        u = size(m//2)+P-1
        assert b >= M and u >= P
        assert (b-M)*2**(12*k) < M and (u-P)*2**(12*k) < P
        err = b*u-M*P
        print("d,k", d, k, "ceil logs(b,u,g)",
              (b-1).bit_length(), (u-1).bit_length(), (M*P-1).bit_length(),
              "floor log2(bu/(bu-g))", (b*u//err).bit_length()-1)


if __name__ == "__main__":
    for case in [(2, 2, 4), (3, 2, 5), (4, 2, 6), (5, 2, 6),
                 (6, 2, 5), (6, 3, 6), (7, 4, 5)]:
        finish(*case)
    numeric()
