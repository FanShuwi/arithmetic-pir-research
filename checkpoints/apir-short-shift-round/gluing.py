"""Separate checks of the face, the error rank and formal matches."""
from itertools import product
from random import Random


def submasks(a):
    b = a
    while True:
        yield b
        if not b:
            break
        b = (b-1) & a


def xor(it):
    value = 0
    for x in it:
        value ^= x
    return value


def coset():
    checks = 0
    for a, y, z, sel in product(range(4), repeat=4):
        values = []
        for shift in range(4):
            v = y ^ (a if shift & 1 else 0)
            w = z ^ (a if shift & 2 else 0)
            cross = ((v & 1)*(w >> 1)) ^ ((v >> 1)*(w & 1))
            values.append([(v == 3) ^ cross, int(v == 3),
                           cross, 0][sel ^ shift])
        assert xor(values) == (a == 3)
        checks += 1
    print("coset checks", checks, "four physical sites would cost", 4*(6+1))


def face():
    # n=3. Seven bits in a row. The eighth makes its parity u_i.
    def row(b, ui):
        return b | ((ui ^ (b.bit_count() & 1)) << 7)

    def right(u, v, col):
        z = [[j for j in range(8) if row(b, (u >> i) & 1) >> j & 1]
             for i, b in enumerate(v)]
        val = 0
        for S in [3, 5, 6, 7]:
            for letters in product(*(z[i] for i in range(3) if S >> i & 1)):
                matches = [j for j in set(letters) if letters.count(j) >= 2]
                if matches:
                    # b_S(a) for the unit database supported at col.
                    val ^= int(not ((col ^ matches[0]) & ~S))
        return val

    checks = recovered = 0
    rng = Random(19)
    for idx in range(12):
        beta = tuple(rng.randrange(128) for _ in range(3))
        for a, col in product(range(8), repeat=2):
            def shifted(u):
                return tuple(b ^ (((1 << a) & 127) if u >> i & 1 else 0)
                             for i, b in enumerate(beta))
            R = [right(u, shifted(u), col) for u in range(8)]
            B = [xor(R[u] ^ int(a ^ u == col) for u in submasks(S))
                 for S in range(8)]
            assert B[3] == B[5] == B[6] == B[7] == 0
            checks += 4
            for u in range(8):
                left = xor(B[S] for S in submasks(u) if S.bit_count() < 2)
                assert left ^ R[u] == (a ^ u == col)
                recovered += 1
    print("face identities", checks, "unit outputs", recovered,
          "per-site upload", 24, "downloads", 4, 1, "total bits", 53)


def rank(A, prime):
    A = [list(row) for row in A]
    k = 0
    for j in range(len(A[0])):
        ii = next((i for i in range(k, len(A)) if A[i][j] % prime), None)
        if ii is None:
            continue
        A[k], A[ii] = A[ii], A[k]
        v = pow(A[k][j], -1, prime)
        A[k] = [v*x % prime for x in A[k]]
        for i in range(k+1, len(A)):
            a = A[i][j] % prime
            if a:
                A[i] = [(x - a*y) % prime for x, y in zip(A[i], A[k])]
        k += 1
    return k


def lagrange(t, S, target, prime):
    val = 1
    for a in S:
        if a != t:
            val = val * (target-a) * pow(t-a, -1, prime) % prime
    return val


def moment():
    # Seven labels, polynomials of degree five, invariant seed bits.
    prime = 29
    S = list(range(7))
    M = 4
    # For each seed the output indicator fails at a different node.
    Y = [[lagrange(0, [x for x in S if x != i+1], t, prime)
          for i in range(M)] for t in S]
    err = [sum(y != int(t == 0) for y in Y[t]) for t in S]
    assert err == [0, 1, 1, 1, 1, 0, 0]
    c = [1] + [-lagrange(t, S[1:], 0, prime) % prime for t in S[1:]]
    assert all(sum(c[t] * t**i for t in S) % prime == 0 for i in range(6))
    P = [[1, i & 1, i >> 1, int(i == 3)] for i in range(M)]
    gram = lambda w: [[sum(w[i]*P[i][j]*P[i][k] for i in range(M)) % prime
                       for k in range(M)] for j in range(M)]
    R = gram([1]*M)
    assert rank(R, prime) == M == sum(err)
    A = [gram(row) for row in Y]
    assert all(sum(c[t]*A[t][i][j] for t in S) % prime == 0
               for i, j in product(range(M), repeat=2))
    print("moment rank", rank(R, prime), "bad counts", err, "relation", c)


def formal():
    prime, r, M = 29, 7, 128
    S = range(3*r+1)
    # Each formal coordinate encoded by (constant, slope).
    P = [((1, 0),) + tuple(((i >> j) & 1, int(j == 0)) for j in range(r))
         for i in range(M)]
    Q = [P[(13*j+5) % M] for j in range(M)]
    Q[0] = Q[0][:-1] + ((2, 0),)
    def val(p, t):
        return tuple((x+t*y) % prime for x, y in p)
    def minor(rows):
        # For the perturbed column use t=0. Squarefree tests distinguish
        # the last column too, by interpolation in its final bit.
        return [[int(all(p[j+1][0] for j in range(r-1) if m >> j & 1)) *
                 (p[-1][0] if m >> (r-1) & 1 else 1)
                 for p in rows] for m in range(M)]
    assert rank(minor(P), prime) == rank(minor(Q), prime) == M
    B = 0
    for t in S:
        p, q = [{val(w, t) for w in R} for R in (P, Q)]
        assert len(p) == len(q) == M
        B += M - len(p & q)
    matches = len(set(P) & set(Q))
    assert B == 22 and 0 < M-4*B <= matches == 127
    print("formal", M, "sample losses", B, "forced matches", M-4*B,
          "actual", matches)


if __name__ == '__main__':
    coset()
    face()
    moment()
    formal()
