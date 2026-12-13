"""Exact checks of pair compression, threshold, and composition, Python 3.10+."""
from functools import lru_cache
from itertools import product
from math import comb
from random import Random


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b


def xor(xs):
    z = 0
    for x in xs:
        z ^= x
    return z


class Grid:
    def __init__(self, n, D):
        self.n, self.D = n, D
        self.B = 1 << ((n-1)*D).bit_length()
        self.M = (self.B+1)*D
        self.stride = (n-1)*self.M+1
        self.P = (self.M+1)*self.stride
        self.names = [(k,c) for k in range(D+1) for c in range((n-1)*k+1)]

    def cap(self, pair):
        (k, c), (l, d) = pair
        assert c < self.B and k <= self.D and l <= self.D
        return k+self.B*l, c+self.B*d

    def addr(self, k, c):
        assert 0 <= k <= self.M and 0 <= c <= (self.n-1)*self.M
        return self.stride*k+c

    @lru_cache(None)
    def powers(self, x):
        # Form actual powers by repeated binary convolution.
        p = [1]
        for _ in range(self.M):
            p.append(xor(p[-1] << i for i in bits(x)))
        return p

    def H(self, x, a):
        k, c = a
        return (self.powers(x)[k] >> c) & 1

    @lru_cache(None)
    def Q(self, x):
        return sum(row << (self.stride*k) for k, row in enumerate(self.powers(x)))

    def delta(self, x, old):
        Q = self.Q(x)
        return xor(Q << (i*self.P) for i in bits(old))

    def check_products(self):
        count = 0
        for x in range(1 << self.n):
            packed = wire(self.Q(x), self.P)
            for pair in product(self.names, repeat=2):
                v = bit(packed, self.addr(*self.cap(pair)))
                assert v == self.H(x, pair[0]) * self.H(x, pair[1])
                count += 1
        print("pairs n,D,B,M,P", self.n, self.D, self.B, self.M, self.P, "tests", count)


def coeff(s, rho, f, wrong=False):
    b = s//2
    A = sum(comb(rho, j) for j in range(b+1, rho+1)) & 1
    B = sum(comb(rho, j) for j in range(b-s+rho+1)) & 1
    return A if wrong or not f else B


def check_threshold():
    # Do not assume any independence or nonzero pair values.
    for s in range(1, 8):
        wrong = tests = 0
        full = (1 << s)-1
        for A, E in product(range(1 << s), repeat=2):
            for f in range(2):
                # Equation (8), direct sum over threshold sets.
                G = A*f ^ E
                inv = xor(int((T & G) == T and (((full ^ T) & (A ^ G)) == (full ^ T)))
                          for T in range(1 << s) if T.bit_count() > s//2)
                expected = inv ^ (f * int(A == full))
                # Equation (9) and a negative control dropping the tie branch.
                good = bad = 0
                for R in range(1 << s):
                    rho = R.bit_count()
                    if rho < (s+1)//2 or R & E != R or A | R != full:
                        continue
                    good ^= coeff(s, rho, f)
                    bad ^= coeff(s, rho, f, True)
                assert good == expected
                wrong += bad != expected
                tests += 1
        assert (wrong > 0) == (s % 2 == 0)
        print("threshold s,tests,wrong with tie omitted", s, tests, wrong)


ONE = (0, 0)


def expand_pair(r, pair, key):
    """Expand e, for one mask bit or a product of two. All yielded terms XOR."""
    k, c = r.cap(pair)
    i = key[0]*r.P
    if len(key) == 1:
        yield ONE, (i+r.addr(k, c),)
        return
    assert len(key) == 2
    j = key[1]*r.P
    yield ONE, (i+r.addr(k, c), j)
    yield ONE, (i, j+r.addr(k, c))
    # The two-selected term is L Y_i Y_j.
    for a, b in [ONE]+[(1, q) for q in range(r.n)]:
        for l in range(k-a+1):
            for d in range(c-b+1):
                yield (a,b), (i+r.addr(l, d), j+r.addr(k-a-l, c-b-d))


def initial():
    # Three independent mask bits. Direction (1,x0,x1).
    # y0 + (y1+x0 y0)(y2+x1 y0) has difference 1.
    # Multiply by the complete database polynomial in three target bits.
    # Each coefficient is a packed set of unit columns.
    poly = {}
    for s in range(8):
        value = sum(1 << z for z in range(8) if z & s == z)
        for a, key in [(0,(0,)), (0,(1,2)), (1,(0,2)), (2,(0,1)), (3,(0,0))]:
            word = tuple((1,b) for b in bits(s | a))
            term = (word,key)
            poly[term] = poly.get(term, 0) ^ value
    return {k:v for k,v in poly.items() if v}


def first(r):
    # r=3 -> 2, unchanged terms use only constant coefficients.
    out = {}
    for (word, key), value in initial().items():
        if len(word) < 2:
            term = (word, tuple(r.P*j for j in key))
            out[term] = out.get(term, 0) ^ value
        else:
            for h, keys in expand_pair(r, word[:2], key):
                newword = (() if h == ONE else (h,)) + word[2:]
                term = (newword, keys)
                out[term] = out.get(term, 0) ^ value
    return {k:v for k,v in out.items() if v}


def wire(value, n):
    return value.to_bytes((n+7)//8, 'little')


def bit(row, i):
    return row[i//8] >> (i % 8) & 1


def prepare(r, mid):
    # Compile the final coefficient list into XOR lists of actual bit lookups.
    # No use of the queried label. Keep repetitions in the collected lists.
    out = {h:[] for h in r.names}
    for (word,key), val in mid.items():
        if len(word) < 2:
            out[word[0] if word else ONE].append((val, tuple(i*r.P for i in key)))
        else:
            assert len(word) == 2
            for h, keys in expand_pair(r, word, key):
                out[h].append((val,keys))
    return out


def answer(program, wire_bytes):
    return {h:xor(v for v,key in prog if all(bit(wire_bytes,i) for i in key))
            for h, prog in program.items()}


def network():
    r = Grid(3, 2)
    mid = first(r)
    table = prepare(r, mid)
    U, V = 3*r.P**2, len(r.names)
    print("two passes r 3,2,1 D 2,2,2 intermediate terms", len(mid),
          "last lookups", sum(map(len,table.values())))
    print("per site U bits, V symbols", U, V, "bit-record total", 2*(U+V))
    rng = Random(1138)
    checks = 0
    for _ in range(3):
        seed = rng.getrandbits(U)
        left = answer(table, wire(seed,U))
        for x in range(8):
            base = 1 | ((x & 3) << 1)
            first_delta = r.delta(x,base)
            dx = r.delta(x,first_delta)
            assert dx < 1 << U
            # Check both levels of the constant-coefficient identification.
            assert all(((dx >> (j*r.P)) & 1) == ((first_delta >> j) & 1)
                       for j in range(3*r.P))
            assert all(((first_delta >> (j*r.P)) & 1) == ((base >> j) & 1)
                       for j in range(3))
            right = answer(table, wire(seed ^ dx,U))
            got = xor(left[h] ^ right[h] for h in r.names if r.H(x,h))
            assert got == (1 << x)
            checks += 1
    print("sampled full two-pass edges", checks, "unit columns", 8*checks)


if __name__ == "__main__":
    Grid(3, 2).check_products()
    Grid(5, 5).check_products()
    Grid(6, 7).check_products()
    check_threshold()
    network()
    print("PASS")
