"""Separate computations for the trace restriction and the local cancellations."""
from functools import lru_cache
from fractions import Fraction
from itertools import product


def order(z):
    assert z
    return (z & -z).bit_length()-1


@lru_cache(None)
def gate(n, digits, flag=1):
    # The idempotent lifting 1+Tr (flag=1) or Tr (flag=0) is obtained
    # pointwise by repeated squaring. Pack the cyclic convolution in one int.
    m = (1 << n)-1
    step = 2*digits+n+1
    g = sum(1 << (step*(1 << i)) for i in range(n)) | flag
    mask = (1 << (step*m))-1
    block = mask//((1 << step)-1)
    for j in range(1, digits):
        g = g*g
        g = ((g & mask)+(g >> (step*m))) & (block*((1 << (j+1))-1))
    return tuple(sum(((g >> (step*i+b)) & 1) << i for i in range(m))
                 for b in range(digits))


def add(z, x):
    c = 0
    for i, a in enumerate(z):
        b = x[i]
        t = a ^ b
        z[i] = t ^ c
        c = (t & c) | (a & b)


def saturation(n, A, digits=9, flag=1):
    # Add unit rows to clear odd pivots. Dividing the even remainders
    # by two passes to the next layer of the saturation.
    m = (1 << n)-1
    mask = (1 << m)-1
    G = gate(n, digits, flag)
    basis = {}
    cur = [[((x >> (m-i)) | (x << i)) & mask for x in G] for i in sorted(A)]
    hist = []
    support = 0
    for k in range(digits):
        nxt = []
        for z in cur:
            while z[0]:
                j = z[0].bit_length()
                if j not in basis:
                    basis[j] = z
                    support |= z[0]
                    break
                add(z, basis[j])
            if not z[0]:
                nxt.append(z[1:])
        if not hist or hist[-1][1:] != (len(basis), support.bit_count()):
            hist.append((k, len(basis), support.bit_count()))
        if not nxt:
            break
        cur = nxt
    return hist, support


def lift_coeffs(prec):
    # r E_r = sum_{2^i <= r} E_{r-2^i}, over Q.
    M = 1 << prec
    E = [Fraction(1)]
    for r in range(1, prec):
        E.append(sum(E[r-(1 << i)] for i in range(r.bit_length()))/r)
    assert all(x.denominator % 2 for x in E)
    z = [x.numerator*pow(x.denominator, -1, M) % M for x in E]
    pi = 0
    for i in range(1, prec):
        if (1+sum(u*pi**j for j, u in enumerate(z))) >> i & 1:
            pi += 1 << i
    b = [u*pow(pi, j, M) % M for j, u in enumerate(z)]
    assert order(pi) == 1 and (sum(b)+1) % M == 0
    return b


def sign(prec):
    b = lift_coeffs(prec)
    M = 1 << prec
    checks = 0
    for n in range(2, 10):
        m = (1 << n)-1
        f = [1]+[0]*(m-1)
        for i in range(n):
            new = [0]*m
            for j, a in enumerate(f):
                for t, u in enumerate(b):
                    new[(j+(t << i)) % m] += a*u
            f = [a % M for a in new]
        g = gate(n, prec)
        for s, a in enumerate(f):
            c = sum(((w >> s) & 1) << i for i, w in enumerate(g))
            assert a == (2*c-(s == 0)) % M
            assert order(a) == s.bit_count()
            checks += 1
    print("cyclic coefficients, independent Dwork vs idempotent:", checks)


def anchored(prec):
    b = lift_coeffs(prec)
    M = 1 << prec
    count = 0
    for r in range(1, 5):
        # Coefficients for all nonzero shifts in the r-digit window.
        max_depth = 7
        limit = ((1 << r)-1) << max_depth
        f = [1]+[0]*limit
        for k in range(max_depth+r):
            new = [0]*len(f)
            for j, a in enumerate(f):
                if not a:
                    continue
                for t, u in enumerate(b):
                    s = j+(t << k)
                    if s > limit:
                        break
                    new[s] += a*u
            f = [a % M for a in new]
        for s in range(1, 1 << r):
            for h in range(max_depth+1):
                u = f[s << h]
                assert order(u) == s.bit_count()
                if h:
                    assert (u-f[s << (h-1)]) % (1 << (h+1)) == 0
                count += 1
    print("ordinary coefficients in contiguous windows:", count)


def carry():
    # Exercise signed residues and the wrap across digit n-1.
    cases = 0
    for n in range(2, 7):
        m = (1 << n)-1
        for t in product(range(-3, 4), repeat=n):
            u = sum(z << i for i, z in enumerate(t))
            if u % m:
                continue
            c = u//m
            start = c
            mass = 0
            for z in t:
                assert not (c+z) % 2
                c = (c+z)//2
                mass += abs(c)
            assert c == start and mass <= sum(map(abs, t))
            cases += 1
    print("signed cyclic carry checks:", cases)


def bounds():
    for n in range(4, 13):
        m = (1 << n)-1
        for k in range(min(4, (n-2)//2)+1):
            A = {i for i in range(m) if i.bit_count() <= k}
            want = sum(1 << i for i in range(m) if i.bit_count() <= 2*k+1)
            for flag in [0, 1]:
                hist, support = saturation(n, A, flag=flag)
                assert support == want-(1-flag)
                assert hist[-1][1] == len(A)
                if flag and n == 10:
                    print("n=10 k="+str(k), "(layer,rank,frequencies)", hist)
    for n in (8, 10, 12):
        m = (1 << n)-1
        A = {((1 << j)-(1 << k)) % m for j in range(n) for k in range(n)}
        hist, support = saturation(n, A)
        assert hist[-1][1] == len(A)
        cap = hist[-1][0]+1
        cover = {a for a in A}
        for _ in range(cap):
            cover |= {(a+(1 << t)) % m for a in cover for t in range(n)}
        assert not support & ~sum(1 << z for z in cover)
        print("n="+str(n), "difference set", hist)


if __name__ == "__main__":
    sign(14)
    anchored(16)
    carry()
    bounds()
