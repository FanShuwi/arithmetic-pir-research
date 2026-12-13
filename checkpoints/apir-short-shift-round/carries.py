"""Verify the common Frobenius run construction. CPython, no external packages."""
from functools import lru_cache
from itertools import product
from random import Random


def sub(s):
    a = s
    while True:
        yield a
        if not a:
            break
        a = (a-1) & s


def flip(S, value):
    if value in S:
        S.remove(value)
    else:
        S.add(value)


@lru_cache(None)
def width(k, d, q):
    if not d:
        return k.bit_length()
    alts = [width(k+1, d-1, q)]
    for j in range(1, q+1):
        alts.append((k+1).bit_length()+2*j-1+width(1, d-1, q-j))
    return max(alts)


def one(i, p, k, j):
    # Expand majority from its truth table by a Boolean Mobius transform.
    exps = [i, p]
    if j:
        a = p+(k+1).bit_length()
        exps += list(range(a, a+2*j))
    n = len(exps)+1
    assert n == 2*j+3
    truth = [int(x.bit_count() >= j+2) for x in range(1 << n)]
    for r in range(n):
        for x in range(1 << n):
            if x >> r & 1:
                truth[x] ^= truth[x ^ (1 << r)]
    # A tuple (omit, power) is v_i z^power if omit, else C_i z^power.
    out = {(0, 0)}
    for x, use in enumerate(truth):
        if use:
            assert x.bit_count() >= j+2
            e = sum(1 << t for a, t in enumerate(exps) if (x >> (a+1)) & 1)
            flip(out, (1-(x & 1), e))
    return out


def cleared(d, q):
    # Use formula (6) in full. Do not use the accuracy telescoping (7).
    b = d+width(0, d, q)
    H = (1 << b)-1

    @lru_cache(None)
    def rec(i, p, k, t):
        if i == d:
            return {(0, ())}
        out = set()
        prev = set()
        for j in range(t+1):
            row = one(i, p, k, j)
            nextp = p+(k+1).bit_length()+2*j-1 if j else p
            nextk = 1 if j else k+1
            suffix = rec(i+1, nextp, nextk, t-j)
            for omit, power in row ^ prev:
                for tail, others in suffix:
                    flip(out, (2*tail+omit, (power,)+others))
            prev = row
        return out

    poly = {(H-sum(e), v, e) for v, e in rec(0, d, 0, q)}
    assert min(x for x, v, e in poly) >= 0
    return b, poly


def formal(d, q):
    b, poly = cleared(d, q)
    high = {(x, v, e) for x, v, e in poly if x.bit_count()+v.bit_count() >= b-q}
    assert high == {((1 << b)-1, 0, (0,)*d)}
    row = max(d-v.bit_count()+sum(i.bit_count() for i in e) for x, v, e in poly)
    assert row <= 3*d+2*q
    # Substitute (C_i,A_i) -> (C_i+v_i,A_i+X) into the ordinary polynomial.
    # The binomial coefficients modulo 2 are precisely the submasks.
    for i in range(d):
        diff = set(poly)
        for x, v, e in poly:
            for a in sub(e[i]):
                z = x+e[i]-a
                other = e[:i]+(a,)+e[i+1:]
                flip(diff, (z, v, other))
                if not v >> i & 1:
                    flip(diff, (z, v | (1 << i), other))
        assert not diff
    print("formal d,q,b,terms,max-row-degree", d, q, b, len(poly), row,
          "high terms 1, all derivatives 0")
    return b, poly


def mul(u, v, modulus):
    val = 0
    flag = 1 << (modulus.bit_length()-1)
    while v:
        if v & 1:
            val ^= u
        u <<= 1
        if u & flag:
            u ^= modulus
        v >>= 1
    return val


def evaluate(d, b, poly, exhaustive):
    # b=2,4,6 use T^2+T+1, T^4+T+1, T^6+T+1.
    modulus = {2:7, 4:19, 6:67}[b]
    size = 1 << b
    vwidth = 1 << d
    mult = [[mul(a, c, modulus) for c in range(size)] for a in range(size)]
    assert all(len(set(r)) == size for r in mult[1:])
    powers = []
    for z in range(size):
        row = [1]
        for _ in range(size-1):
            row.append(mult[row[-1]][z])
        powers.append(row)

    @lru_cache(2048)
    def calc(X, v, C, A):
        out = 0
        for x, mask, e in poly:
            if v & mask != mask or (C | mask) != vwidth-1:
                continue
            part = powers[X][x]
            for a, j in zip(A, e):
                part = mult[part][powers[a][j]]
            out ^= part
        return out

    if exhaustive:
        seeds = list(product(range(vwidth), product(range(size), repeat=d)))
    else:
        rng = Random(121223)
        seeds = [(rng.randrange(vwidth), tuple(rng.randrange(size) for _ in range(d)))
                 for _ in range(8)]
    tests = 0
    maxdeg = 0
    for C, A in seeds:
        vals = []
        for v in range(vwidth):
            for X in range(size):
                out = calc(X, v, C, A)
                for i in range(d):
                    changed = A[:i]+(A[i] ^ X,)+A[i+1:]
                    assert calc(X, v, C ^ (v & (1 << i)), changed) == out
                    tests += 1
                # Take the low binary coordinate, which fixes 1.
                vals.append((out & 1) ^ int(X == 0 and C == vwidth-1))
        for j in range(b+d):
            for i in range(len(vals)):
                if i >> j & 1:
                    vals[i] ^= vals[i ^ (1 << j)]
        maxdeg = max(maxdeg, max([i.bit_count() for i, a in enumerate(vals) if a]+[0]))
    return ("exhaustive" if exhaustive else "sampled", len(seeds), tests, maxdeg)


def main():
    count = 0
    for d in range(1, 61):
        for q in range(41):
            r = width(0, d, q)
            assert 4*r <= d+13*q+8
            if q:
                assert r >= width(0, d, q-1)+2
            else:
                assert r == d.bit_length()
            count += 1
    print("integer budgets checked", count, "d 1..60, q 0..40")
    for d, q in [(1,0),(2,0),(2,1),(3,0),(3,1),(3,2),(4,1),(5,2),(6,1)]:
        b, poly = formal(d, q)
        if (d, q) in [(1,0),(2,0),(2,1)]:
            tag, n, tests, degree = evaluate(d, b, poly, q == 0)
            assert degree <= b-q-1
            print("GF", 1 << b, tag, "masks", n, "all points, shifts", tests,
                  "error degree", degree, "cap", b-q-1)
    print("PASS")


if __name__ == "__main__":
    main()
