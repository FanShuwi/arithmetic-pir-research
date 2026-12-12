"""Check a single reciprocal shared by every selector. Python 3.10+, stdlib."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import comb
from random import Random


def sub(s):
    m = s
    while True:
        yield m
        if not m:
            return
        m = (m-1) & s


def bits(s):
    while s:
        i = s & -s
        yield i.bit_length()-1
        s ^= i


def xor(items):
    a = 0
    for x in items:
        a ^= x
    return a


def toggle(S, a):
    if a in S:
        S.remove(a)
    else:
        S.add(a)


class Series:
    """Sparse polynomials over F2. Coordinate zero is the W exponent."""
    def __init__(self, n, t, h):
        b = ((max(n, 2)-1).bit_length()+h-1)//h
        B = 1 << b
        self.n, self.t, self.h, self.B = n, t, h, B
        self.M = (B**t-1)//(B-1)
        self.size = (self.M+1,)+(B**t,)*h
        self.P = (self.M+1)*B**(t*h)
        self.zero = (0,)*(h+1)
        self.digits = [tuple(i >> (j*b) & (B-1) for j in range(h)) for i in range(n)]
        self.indices = list(product(*(range(k) for k in self.size)))
        assert len(self.indices) == self.P and self.indices[0] == self.zero

    def mul(self, f, g, max_degree=None):
        out = set()
        limit = self.size if max_degree is None else tuple(i+1 for i in max_degree)
        if max_degree is not None:
            g = [b for b in g if all(x < n for x, n in zip(b, limit))]
        for a in f:
            for b in g:
                c = tuple(x+y for x, y in zip(a, b))
                if all(x < n for x, n in zip(c, limit)):
                    toggle(out, c)
        return frozenset(out)

    def ell(self, x):
        return frozenset((1,)+self.digits[i] for i in bits(x))

    @lru_cache(None)
    def reciprocal(self, x):
        # Compute 1+u+...+u^M by actual repeated convolution, not digit selection.
        e = self.ell(x)
        p = f = frozenset([self.zero])
        for _ in range(self.M):
            p = self.mul(p, e)
            f = f ^ p
        assert self.mul(f, e ^ {self.zero}) == {self.zero}
        return f

    @lru_cache(None)
    def extract(self, T):
        if not T:
            return self.zero
        word = list(bits(T))
        assert len(word) <= self.t
        word += [word[0]]*(self.t-len(word))
        return (self.M,)+tuple(sum(self.B**k * self.digits[i][j]
                                  for k, i in enumerate(word)) for j in range(self.h))

    def check(self):
        tests = 0
        for x in range(1 << self.n):
            f = self.reciprocal(x)
            for T in range(1 << self.n):
                if T.bit_count() <= self.t:
                    assert (self.extract(T) in f) == (x & T == T)
                    tests += 1
        print("coefficient tests n,t,h,B,M,P", self.n, self.t, self.h, self.B,
              self.M, self.P, "tests", tests)


def cycle(indices):
    """List of (selector mask, lookup word) of an unlowered odd-cycle lift."""
    n = len(indices)
    if n == 1:
        return [(0, (indices[0],))]
    w = n//2
    assert n == 2*w+1
    out = []
    for i, p in enumerate(indices):
        after = (indices+indices)[i+1:i+n]
        for a, y in cycle(after[:w]):
            for b, z in cycle(after[w:]):
                out.append((a | b | (1 << p), y+z))
    return out


def terms(n, t, levels):
    # Compute all unit-database columns at once, using a bit mask for their coefficients.
    data = {}
    for z in range(1 << n):
        for A, y in cycle(list(range((1 << levels)-1))):
            real = A & ((1 << n)-1)
            key = tuple(sorted((1 if i >= n else (2 << i) ^ (1 ^ (z >> i & 1)))
                               for i in y))
            for T in sub(real):
                if z & (real ^ T):
                    continue
                chosen = sum(1 << i for i in list(bits(T))[:t])
                term = (T ^ chosen, chosen, key)
                data[term] = data.get(term, 0) ^ (1 << z)
    return [(a, b, c, val) for (a, b, c), val in sorted(data.items()) if val]


def server(ring, records, Y, drop=False):
    """Actual answer slots. This function is never passed the target."""
    lookup = {}
    reply = {}
    for S, T, key, value in records:
        cap = ring.extract(T)
        for name in key:
            if name not in lookup:
                l = frozenset()
                for i in bits(name):
                    l ^= Y[i]
                lookup[name] = (ring.zero in l, l)
        d = len(key)
        # Coefficients in an extra indeterminate distinguish |J|.
        polys = [frozenset([ring.zero])]
        for name in key:
            y, part = lookup[name]
            new = [frozenset()]*(len(polys)+1)
            for i, poly in enumerate(polys):
                if y:
                    new[i] ^= poly
                new[i+1] ^= ring.mul(poly, part, cap)
            polys = new
        for s in range(1, d+1):
            if drop and s > 1:
                continue
            for point in polys[s]:
                target = tuple(i-j for i, j in zip(cap, point))
                k = target[0]
                if k <= s-1 and comb(s-1, k) % 2 and max(target[1:]) <= k*(ring.B-1):
                    name = (S, target)
                    reply[name] = reply.get(name, 0) ^ value
    return {k: v for k, v in reply.items() if v}


def client(ring, D, x, reply):
    p = frozenset([ring.zero])
    e = ring.ell(x)
    out = 0
    for _ in range(D):
        out ^= xor(a for (S, c), a in reply.items() if S & x == S and c in p)
        p = ring.mul(p, e)
    return out


def shifted(ring, Y, x):
    delta = 2*x+1
    return tuple(f ^ ring.reciprocal(x) if delta >> j & 1 else f for j, f in enumerate(Y))


def length(ring, levels):
    D = 1 << (levels-1)
    s = max(D-1-ring.t, 0)
    return (sum(comb(ring.n, k) for k in range(s+1)) *
            sum((k*(ring.B-1)+1)**ring.h for k in range(D)))


def empty(ring):
    return tuple(frozenset() for _ in range(ring.n+1))


def run_all(ring, levels, mode):
    # The full rectangle and a reduced linear-span variant are tested separately.
    n = ring.n
    D = 1 << (levels-1)
    R = terms(n, ring.t, levels)
    if mode == "full":
        size = ring.P*(n+1)
        def name(seed):
            return tuple(frozenset(c for i, c in enumerate(ring.indices)
                                  if seed >> (j*ring.P+i) & 1) for j in range(n+1))
        def offset(x):
            Q = shifted(ring, empty(ring), x)
            return sum(1 << (j*ring.P+i) for j, row in enumerate(Q)
                       for i, c in enumerate(ring.indices) if c in row)
    elif mode == "span":
        # Each seed bit chooses a full change of query at one label.
        size = 1 << n
        def name(seed):
            Y = empty(ring)
            for i in bits(seed):
                Y = shifted(ring, Y, i)
            return Y
        def offset(x):
            return 1 << x
    else:
        raise ValueError(mode)
    total = 1 << size
    names = [name(s) for s in range(total)]
    replies = [server(ring, R, Y) for Y in names]
    bad = [server(ring, R, Y, True) for Y in names]
    assert len(set(names)) == total
    neg = 0
    for x in range(1 << n):
        left, right = Counter(), Counter()
        z = offset(x)
        dec = [client(ring, D, x, reply) for reply in replies]
        decbad = [client(ring, D, x, reply) for reply in bad]
        for s, Y in enumerate(names):
            assert shifted(ring, Y, x) == names[s ^ z]
            left[s] += 1
            right[s ^ z] += 1
            assert dec[s] ^ dec[s ^ z] == (1 << x)
            neg += (decbad[s] ^ decbad[s ^ z] != 1 << x)
        assert left == right == Counter(range(total))
    assert neg > 0
    print(mode, "n,t,h,D", n, ring.t, ring.h, D,
          "per site U bits, V symbols", size, length(ring, levels),
          "seeds per label", total, "edges", total << n,
          "unit checks", total << (2*n), "TV 0,0", "wrong edges if |J|>1 omitted", neg)


def random_full(ring, levels):
    rng = Random(821)
    n = ring.n
    R = terms(n, ring.t, levels)
    D = 1 << (levels-1)
    # Test full independent bits on the two-level example.
    count = 0
    for _ in range(6):
        Y = tuple(frozenset(c for c in ring.indices if rng.getrandbits(1))
                  for j in range(n+1))
        a = server(ring, R, Y)
        for x in range(1 << n):
            b = server(ring, R, shifted(ring, Y, x))
            assert client(ring, D, x, a) ^ client(ring, D, x, b) == (1 << x)
            count += 1
    print("sampled full n,t,h,D", n, ring.t, ring.h, D, "per site U bits, V symbols",
          ring.P*(n+1), length(ring, levels), "edges", count, "unit checks", count << n)


if __name__ == "__main__":
    Series(5, 3, 2).check()
    Series(8, 3, 3).check()
    Series(7, 2, 1).check()
    run_all(Series(2, 1, 1), 2, "full")
    run_all(Series(3, 2, 2), 3, "span")
    random_full(Series(3, 2, 2), 3)
