"""Finite checks for PRODUCT.md. All matrix operations are over prime fields."""
from fractions import Fraction
from itertools import product, combinations
from math import prod, log2


def rank(M, p):
    bases = {}
    for row in M:
        x = row[:]
        for i in range(len(x)):
            c = x[i]
            if not c:
                continue
            if i in bases:
                x = [(a-c*b) % p for a, b in zip(x, bases[i])]
            else:
                bases[i] = [a*pow(c, -1, p) % p for a in x]
                break
    return len(bases)


def check(A, B, H, p):
    n = len(A)
    for i in range(n):
        for j in range(n):
            assert H[i][j] != 0
            assert ((A[i][j]-H[i][j]*B[i][j]) % p != 0) == (i == j)


def apply_step(keys, A, B, H, p):
    # Columns retained in the reduced problem are exactly the a-rows.
    ra, rb = rank(A, p), rank(B, p)
    good = zeros = 0
    choices = sorted(set(x[0] for x in keys))
    tails = sorted(set(x[1:] for x in keys))
    for z in tails:
        ix = [j for j, x in enumerate(keys) if x[1:] == z]
        mat = [[(A[i][j]-H[i][i]*B[i][j]) % p for j in ix] for i in ix]
        k = rank(mat, p)
        assert k <= ra+rb
        assert sum(x != 0 for row in mat for x in row)*k >= len(ix)**2
        good += sum(i != j and B[i][j] != 0 for i in ix for j in ix)
        zeros += sum(i != j and B[i][j] == 0 for i in ix for j in ix)
    assert good+len(keys) >= Fraction(len(keys)**2, len(tails)*(ra+rb))
    out = []
    count = 0
    for a, b in product(choices, repeat=2):
        if a == b:
            continue
        ia = {x[1:]: j for j, x in enumerate(keys) if x[0] == a}
        ib = {x[1:]: j for j, x in enumerate(keys) if x[0] == b}
        new = sorted(z for z in ia if z in ib and B[ib[z]][ia[z]])
        count += len(new)
        if not new:
            continue
        a2 = [[A[ia[x]][ia[y]]*B[ib[x]][ia[y]] % p for y in new] for x in new]
        b2 = [[B[ia[x]][ia[y]]*A[ib[x]][ia[y]] % p for y in new] for x in new]
        h2 = [[H[ia[x]][ia[y]]*pow(H[ib[x]][ia[y]], -1, p) % p
               for y in new] for x in new]
        check(a2, b2, h2, p)
        assert max(rank(a2, p), rank(b2, p)) <= ra*rb
        out.append((new, a2, b2, h2))
    assert count == good
    return out, good, zeros


def matrix_test(p):
    keys = list(product(range(3), range(3), range(4)))
    # Different label-dependent factors omit different blocks.
    def weight(x, y):
        a, b, c = x
        j, k, t = y
        return a*b*(j+3*k+1)+b*c*(k+t)+a*c*(j-2*t+1)

    def gate(x, y):
        return int((x[2]-y[2]) % 4 != 2 and
                   (x[0] == 2) == (y[0] == 2) and (x[1] == 2) == (y[1] == 2))

    H = [[pow(2, weight(x, y), p) for y in keys] for x in keys]
    B = [[gate(x, y) for y in keys] for x in keys]
    A = [[(u*v+2*int(i == j)) % p for j, (u, v) in enumerate(zip(h, b))]
         for i, (h, b) in enumerate(zip(H, B))]
    check(A, B, H, p)
    rounds = [(keys, A, B, H)]
    trace = []
    for _ in range(2):
        out = []
        good = zeros = 0
        for inst in rounds:
            descendants, g, z = apply_step(*inst, p)
            out.extend(descendants)
            good += g
            zeros += z
        trace.append((len(out), good, zeros))
        rounds = out
    assert rounds
    for _, a, b, h in rounds:
        assert all(row == h[0] for row in h)
        assert rank(a, p)+rank(b, p) >= len(h)
    print("p", p, "N", len(keys), "ranks", rank(A, p), rank(B, p),
          "branches/pairs/zero pairs", trace)


def equality_case():
    # d=2, q=3, m=8. Make blocks of 3, 3 and 2 bits.
    keys = list(product(range(8), range(8), range(4)))
    t = [[sum((a ^ b).bit_count() for a, b in zip(x, y))
          for y in keys] for x in keys]
    h = [[2 if (3*j-1) % 4 in (2, 3) else 1 for j in row] for row in t]
    b = [[int(j % 3 == 0) for j in row] for row in t]
    a = [row[:] for row in b]
    check(a, b, h, 3)
    # Verify the binary exponent has degree <= 2, for each record.
    for col in zip(*h):
        v = [x-1 for x in col]
        for k in range(8):
            for x in range(256):
                if x >> k & 1:
                    v[x] ^= v[x ^ (1 << k)]
        assert max(x.bit_count() for x in range(256) if v[x]) <= 2
    ra, rb = rank(a, 3), rank(b, 3)
    assert ra == rb and ra <= 37
    first, g1, z1 = apply_step(keys, a, b, h, 3)
    second, g2, z2 = apply_step(*first[0], 3)
    assert first and second
    for keys2, a2, b2, h2 in second:
        assert all(row == h2[0] for row in h2)
        assert rank(a2, 3)+rank(b2, 3) >= len(keys2)
    print("8-bit equality N=256 ranks", ra, rb,
          "first and second (branches,good,zero)", (len(first), g1, z1),
          (len(second), g2, z2))


def hit_test():
    n = 10
    sizes = (1, 2, 3)
    count = [0]*n
    total = 0
    available = set(range(n))
    for i in available:
        for j in combinations(available-{i}, 2):
            for k in combinations(available-{i}-set(j), 3):
                total += 1
                for a in range(1, n):
                    count[a] += max(i, min(j), min(k)) < a
    rates = []
    for a in range(1, n):
        prob = Fraction(count[a], total)
        assert prob <= prod(Fraction(a*t, n-len(sizes)+1) for t in sizes)
        rates.append(str(prob))
    print("hit", total, rates)


def recurrence():
    cases = 0
    for b in (0, 1, 5, 11):
        for eta in (0, 4, 13):
            r, h = b, eta
            for j in range(65):
                size = (1 << j)*(eta+4)+((1 << j)*(j+2)*b+1)//2
                assert size >= 2+h+r
                cases += 1
                h, r = 2*h+2+r, 2*r
    print("recurrence integer tests", cases)
    for a in (64, 128, 256, 1024, 4096, 65536):
        d = a-4*(a.bit_length()-1)
        # b = log2 R, eta = log2(2/rho), key size at most a^2.
        # Here 2^j*(eta+4+(1+j/2)*b) is integral.
        b = eta = a*a
        lengths = [eta+4+(2+j)*b//2 for j in range(d+1)]
        assert lengths[-1]*2 <= 1 << (a-d)
        # n-d >= n/2, using this weaker inequality in (4).
        bound = (d+1)*(a-1-log2(a*a))-d*(d+1)//2-sum(map(log2, lengths))-1
        print("a", a, "d", d, "illustrative lower log s / a^2", round(bound/a**2, 5))


if __name__ == "__main__":
    matrix_test(3)
    matrix_test(5)
    matrix_test(11)
    equality_case()
    hit_test()
    recurrence()
