"""Coded pairing. GF(4) block code; bit-parallel truth tables for responses."""
from random import Random
from collections import Counter
from math import log2


def gf4(a, b):  # x^2 + x + 1
    return (a if b & 1 else 0) ^ ((a << 1) ^ (7 if a >> 1 else 0) if b & 2 else 0)


def encode(y):
    return sum(((y & 3) ^ gf4(z, y >> 2)) << (2*z) for z in range(4))


def support(w):
    return sum(bool((w >> (2*i)) & 3) for i in range(4))


def mobius(arr):
    # Works for truth tables indexed by input masks or the reverse.
    res = arr.copy()
    for k in range((len(arr)-1).bit_length()):
        b = 1 << k
        for i in range(len(arr)):
            if i & b:
                res[i] ^= res[i ^ b]
    return res


def decoder():
    table = [None]*256
    for y in range(16):
        for w in range(256):
            if support(w ^ encode(y)) <= 1:
                assert table[w] is None
                table[w] = int(y == 15)
    assert min(support(encode(y)) for y in range(1,16)) == 3
    print('dist=3 balls', Counter(table))
    poly = [int(bool(x)) for x in table]
    deg = max(i.bit_count() for i, c in enumerate(mobius(poly)) if c)
    # Columns are the coefficients of distinct T-monomials in P(Ey+T).
    by_y = [mobius([poly[encode(y) ^ w] for w in range(256)]) for y in range(16)]
    by_m = mobius(by_y_to_bitwords(by_y))
    pairs = Counter()
    for m, col in enumerate(by_m):
        for w in range(256):
            if col >> w & 1:
                assert not w or support(w) >= 2
                assert m.bit_count() + w.bit_count() <= deg <= 8
                pairs[m.bit_count(), support(w)] += 1
    for y in range(16):
        assert by_y[y][0] == int(y == 15)
        for w in range(256):
            if by_y[y][w] and w:
                assert support(w) >= 2
        assert mobius(by_y[y]) == [poly[encode(y) ^ w] for w in range(256)]
    print('decoder ANF degree', deg, 'bound 8 vs 16', sorted(pairs.items()))
    return [[j for j in range(1, 256) if v[j]] for v in by_y]


def by_y_to_bitwords(rows):
    return [sum(x << j for j,x in enumerate(row)) for row in rows]


# Ring W^10=Z^64=0. Every array is an integer with 10 rows of 64 bits.
def times(a,b):
    def widen(v):
        return sum(((v >> (64*j)) & (2**64-1)) << (128*j) for j in range(10))
    a, b = widen(a), widen(b)
    product = 0
    while b:
        product ^= a << ((b & -b).bit_length() - 1)
        b &= b-1
    return sum(((product >> (128*j)) & (2**64-1)) << (64*j) for j in range(10))


def reciprocal(x):
    L = 1 ^ (x << 64)
    Q = 1
    for _ in range(9):
        Q = 1 ^ times(x << 64, Q)
    assert times(L,Q) == 1
    return Q


def xor_sum(it):
    res = 0
    for x in it:
        res ^= x
    return res


# A truth table for each monomial h_S. Each bit is indexed by an h.
ALL = (1 << 256) - 1
T = [sum(1 << h for h in range(256) if h & j == j) for j in range(256)]
OUT = [j for j in range(256) if j.bit_count() <= 6]
assert len(OUT) == 247
# Fast change of basis on a truth table packed in one integer.
def to_monomials(v):
    for k in range(8):
        v ^= (v << (1 << k)) & T[1 << k]
    return v


assert all(to_monomials(T[k]) == 1 << k for k in range(256))


def answer(arrays, coefficients):
    # No h or x as input. First form the four pairs of encoded arrays.
    y = sum((a & 1) << i for i,a in enumerate(arrays))
    E = [xor_sum(a for j,a in enumerate(arrays) if encode(1 << j) >> k & 1)
         for k in range(8)]
    projections = []
    for i in range(4):
        A, B = E[2*i:2*i+2]
        C = times(A,B)
        pos = []
        for mask in range(4):  # pair of H_{0,0} or H_{1,j} in the old term
            j = 2*i
            w = (mask & 1) + 8*(mask >> 1)
            z = j*(mask & 1) + 8*(j+1)*(mask >> 1)
            ix = 64*w+z
            # 00 -> pi Q, 01/10 -> pi E, 11 -> pi((1+W L) E0 E1).
            double = ALL*((C >> ix) & 1)
            if w:
                for k in range(min(8,z+1)):
                    double ^= T[1 << k]*((C >> (ix-64-k)) & 1)
            pos.append((T[mask << j], ALL*((A >> ix) & 1), ALL*((B >> ix) & 1), double))
        projections.append(pos)
    # Compute all coefficients in the auxiliary h variables symbolically.
    values = []
    for S in range(256):
        a,b,c,d = (projections[i][(S >> (2*i)) & 3] for i in range(4))
        v = xor_sum(a[w & 3] & b[(w >> 2) & 3] & c[(w >> 4) & 3] & d[w >> 6]
                    for w in coefficients[y])
        coeffs = to_monomials(v)
        assert not coeffs & HIGH
        values.append(coeffs)
    # Convert answers on the h_S basis (input polynomial) to unit databases.
    for k in range(8):
        for S in range(256):
            if not S & (1 << k):
                values[S] ^= values[S | (1 << k)]
    return values


HIGH = xor_sum(1 << S for S in range(256) if S.bit_count() > 6)


def example(coeffs):
    rng = Random(0x83C0DE)
    dense = [rng.randrange(8) for _ in range(256)]
    samples = []
    for x in range(256):
        Q = reciprocal(x)
        y = rng.randrange(15)
        left = [(rng.getrandbits(639) << 1) | (y >> j & 1) for j in range(4)]
        right = [v ^ (Q if not v & 1 else 0) for v in left]
        assert all(v & 1 for v in right)
        L, R = (answer(q, coeffs) for q in (left, right))
        # Every column has exactly the same public 247-slot message format.
        use = sum(1 << S for S in OUT if S & x == S)
        for i in range(256):
            assert ((L[i] ^ R[i]) & use).bit_count() % 2 == (i == x)
        if x in (37,138,233):
            def send(ans):
                return [xor_sum(v for v,w in zip(dense,ans) if w >> S & 1) for S in OUT]
            def decode(msg):
                return xor_sum(v for v,S in zip(msg,OUT) if S & x == S)
            l, r = decode(send(L)), decode(send(R))
            assert l ^ r == dense[x]
            samples.append((x,l,r,dense[x]))
    print('full arrays, one sample per x, unit checks', 256**2, 'GF8 dense', samples)
    U, V = 4*640, len(OUT)
    print('per site U,V', U,V, 'raw bits', 2*U+6*V, '3-bit words', 2*((U+2)//3+V),
          'padded bits', 6*((U+2)//3+V))


def recurrence(a):
    n = 1 << a
    r = 1 << int(a**0.8)
    D = m = u = n
    K = 1
    start = r
    steps = 0
    while r > 1:
        s = r // 2
        t = s//4+1
        b = (D+s)//(s-2*t+2)+1
        assert b*(s-2*t+2) > D+s
        assert s*b <= 2*D+3*s
        B = 1 << ((m-1)*K).bit_length()
        M = (1+B)*K
        u *= (M+1)*((m-1)*M+1)
        D,K,r = s*b,max(K,b-1),r-t
        steps += 1
    V = K+1+(m-1)*K*(K+1)//2
    print('a,log2 r,steps,log2 U,V,C (e=1)',a,int(log2(start)),steps,
          *(round(log2(v),2) for v in (u,V,2*(u+V))))


if __name__ == '__main__':
    example(decoder())
    for a in (8,32,64,128,256):
        recurrence(a)
