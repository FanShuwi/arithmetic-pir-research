"""Full nonsymmetric coefficients, dual test and finite protocol for DISTANCE.md."""
from itertools import product
from math import comb
from hashlib import sha256


class Field:
    def __init__(self, size):
        self.size = size
        self.p = 2 if size == 4 else size
        self.mul = [[self.times(i, j) for j in range(size)] for i in range(size)]
        self.sub = [[i ^ j if self.p == 2 else (i-j) % size
                     for j in range(size)] for i in range(size)]
        self.inv = [0]+[self.mul[i].index(1) for i in range(1, size)]

    def times(self, i, j):
        if self.size != 4:
            return i*j % self.p
        z = (i if j & 1 else 0) ^ (i << 1 if j & 2 else 0)
        return z ^ (7 if z & 4 else 0)

    def plus(self, a, b):
        return a ^ b if self.p == 2 else (a+b) % self.p


def subtract(f, a, k, b):
    m = f.mul[k]
    return [f.sub[x][m[y]] for x, y in zip(a, b)]


class Basis:
    def __init__(self, field):
        self.f = field
        self.pivots = {}

    def add(self, vector):
        v = list(vector)
        f = self.f
        for i in sorted(self.pivots):
            if v[i]:
                v = subtract(f, v, v[i], self.pivots[i])
        for i, c in enumerate(v):
            if c:
                self.pivots[i] = [f.mul[f.inv[c]][x] for x in v]
                return True
        return False

    def rows_and_decoder(self):
        f = self.f
        ix = sorted(self.pivots)
        for i in reversed(ix):
            for j in ix:
                if j < i and self.pivots[j][i]:
                    self.pivots[j] = subtract(f, self.pivots[j],
                                              self.pivots[j][i], self.pivots[i])
        return [self.pivots[i] for i in ix], ix


def decompose(field, mat):
    basis = Basis(field)
    for row in mat:
        basis.add(row)
    vectors, positions = basis.rows_and_decoder()
    decoder = [[row[j] for j in positions] for row in mat]
    for row, coefficients in zip(mat, decoder):
        v = list(row)
        for c, vector in zip(coefficients, vectors):
            if c:
                v = subtract(field, v, c, vector)
        assert not any(v)
    return vectors, decoder


def least_degree(f, phase):
    n = len(phase)
    m = n.bit_length()-1
    b = Basis(f)
    # Put the zero mask at the last coordinate so the delta vector is
    # in the span precisely when this last pivot has been reached.
    cols = list(range(1, n))+[0]
    for d in range(m+1):
        for a in range(n):
            if a.bit_count() != d:
                continue
            z = [int(x & a == a) for x in cols]
            for v in (z, [phase[x]*bit for x, bit in zip(cols, z)]):
                b.add(v)
        if n-1 in b.pivots:
            return d, len(b.pivots)
    raise AssertionError


def make(f, d, q, m):
    # A big prime root is not needed for the small tests. Use Newton
    # binomials mod l to handle d >= l with l = 2 or 3.
    l = 3 if f.size == 4 else 2
    h = l
    while h <= d:
        h *= l
    c = pow(q, -1, h)
    val = [1, 2, 3] if l == 3 else [1, f.p-1]
    return [val[comb((t*c-1) % h, d) % l] for t in range(m+1)]


def layers(f, d, q):
    m = (d+1)*q
    phase = make(f, d, q, m)
    assert phase[0] != 1 and all(phase[j*q] == 1 for j in range(1, d+1))
    table = phase[:]
    for _ in range(d):
        table = [f.mul[a][f.inv[b]] for a, b in zip(table[q:], table)]
    assert len(set(table)) == 1
    for degree in range(q):
        def total(r):
            return comb(m-degree, r-degree) % f.p if r >= degree else 0
        assert all(total(r) == total(d*q+r) for r in range(1, q))
        assert sum((-1)**(q-1-r)*total(r) for r in range(q)) % f.p == 1
    for t in range(m):
        assert (phase[t] != 1 and t % q == 0) == (t == 0)
    return phase


def threshold():
    for size, d, q in ((4, 1, 2), (4, 2, 2), (4, 3, 2),
                       (4, 1, 4), (3, 1, 3), (3, 2, 3), (5, 1, 5)):
        f = Field(size)
        phase = layers(f, d, q)
        m = len(phase)-1
        out = []
        for t in (m-1, m):
            val = [phase[x.bit_count()] for x in range(1 << t)]
            out.append(least_degree(f, val))
        assert out[0][0] == q-1 and out[1][0] >= q
        print("size d q", size, d, q, "m", m-1, m, "least degree and rank", out)
    k = 0
    for p in (3, 5, 7):
        for e in range(3):
            for d in range(1, 18):
                layers(Field(p), d, p**e)
                k += 1
    print("layer/step/attainment checks", k)


def dual_exhaustive():
    # Solve the dual independently using full support vectors h' over F3.
    f = Field(3)
    m = 3
    n = 1 << m

    def degree(w):
        v = list(w)
        for j in (1, 2, 4):
            for x in range(n):
                if j & x:
                    v[x] = (v[x]-v[x ^ j]) % 3
        return max(x.bit_count() for x in range(n) if v[x])

    vlist = list(product(range(3), repeat=n-1))
    levels = {}
    for phase in product((1, 2), repeat=n):
        s = least_degree(f, phase)[0]
        best = m
        for tail in vlist:
            v = (1,)+tail
            best = min(best, max(degree(v), degree([a*b % 3 for a, b in zip(v, phase)])))
        assert best == m-s
        levels[s] = levels.get(s, 0)+1
    print("dual all F3 phases m=3", sorted(levels.items()))


def protocol():
    # q=3, d=1, m=5, g=3. All rows are reconstructed from the bases first.
    m, g = 5, 3
    labels = list(product(range(g), repeat=m))
    n = len(labels)
    ts = [[sum(a != b for a, b in zip(x, y)) for y in labels] for x in labels]
    exp = [[(t-3) % 2 for t in row] for row in ts]
    # lambda_0=-1, so (lambda-1)/(lambda_0-1) = lambda-1 in F3.
    b = [[int(t % 3 == 0) for t in row] for row in ts]
    a = [[-x % 3 for x in row] for row in b]
    w, v = decompose(Field(2), exp)
    wa, va = decompose(Field(3), a)
    wb, vb = decompose(Field(3), b)
    u = len(w)
    col = [sum(x << j for j, x in enumerate(row)) for row in zip(*w)]
    vx = [sum(x << j for j, x in enumerate(row)) for row in v]
    signs = [1, 2]
    for i in range(n):
        for j in range(n):
            z = signs[(vx[i] & col[j]).bit_count() & 1]
            assert (a[i][j]+b[i][j]*z) % 3 == int(i == j)
    # Character relation on every upload. Combined with the matrix equalities
    # this verifies every database on every seed, including all padding.
    for x in vx:
        assert len({r ^ x for r in range(1 << u)}) == 1 << u
    for y in set(col):
        c = [(r & y).bit_count() & 1 for r in range(1 << u)]
        for v_i in set(vx):
            # Check the character law against the basis and its recurrence.
            for j in range(u):
                assert c[(1 << j) ^ v_i] == c[1 << j] ^ c[v_i]
        for r in range(1 << u):
            t = r & (r-1)
            assert c[r] == c[t] ^ c[r ^ t]

    def dot(a, b):
        return sum(x*y for x, y in zip(a, b)) % 3

    # Also run actual messages on 243 different dense, deterministic databases.
    def answer(basis, r, db):
        masked = [x*signs[(r & y).bit_count() & 1] % 3 for x, y in zip(db, col)]
        return [dot(row, masked) for row in basis]

    for i in range(n):
        ds = sha256(str(i).encode('ascii')).digest()
        r = int.from_bytes(ds, 'big') % (1 << u)
        db = [(ds[j//8] >> (j % 8)) & 1 for j in range(n)]
        s = dot(va[i], answer(wa, r, db))+dot(vb[i], answer(wb, r ^ vx[i], db))
        assert s*signs[(r & col[i]).bit_count() & 1] % 3 == db[i]
    print("m=5,g=3,N", n, "wire bits", (u, u, 2*len(wa), 2*len(wb)),
          "entries", n*n, "seeds", 1 << u, "dense wire tests", n)


if __name__ == "__main__":
    threshold()
    dual_exhaustive()
    protocol()
