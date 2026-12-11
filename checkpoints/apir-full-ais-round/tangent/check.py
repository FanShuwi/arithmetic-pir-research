"""Exact finite checks for subfield query restriction and generic matrix linearization."""
from collections import Counter
from itertools import product


class Field:
    def __init__(self, n, polynomial=None):
        self.n = n
        self.poly = polynomial

    def add(self, x, y):
        return x ^ y if self.poly is not None else (x + y) % self.n

    def sub(self, x, y):
        return x ^ y if self.poly is not None else (x - y) % self.n

    def mul(self, x, y):
        if self.poly is None:
            return x * y % self.n
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x & self.n:
                x ^= self.poly
        return z

    def safe_inv(self, x):
        # Keep the division gate away from zero, including unused-gate evaluation.
        zero = int(x == 0)
        divisor = self.add(x, zero)
        assert divisor != 0
        reciprocal = next(y for y in range(1, self.n) if self.mul(divisor, y) == 1)
        return self.mul(self.sub(1, zero), reciprocal)


def raw(f, db, q, col):
    return f.add(f.mul(q[0], db[col]), f.mul(q[1], db[2 + col]))


def masked_identity(f, y):
    # If y^2-y=0, emit the locally constant 0/1 test; otherwise compute y^2/y.
    square = f.mul(y, y)
    small = int(f.sub(square, y) == 0)
    value = f.add(f.mul(small, int(y == 1)),
                  f.mul(f.sub(1, small), f.mul(square, f.safe_inv(y))))
    assert value == y
    return value


def answer(f, db, q):
    y = [masked_identity(f, raw(f, db, q, j)) for j in range(2)]
    return tuple(y) + tuple(f.mul(x, x) for x in y)


def decode(f, left, right, j):
    # These four ambient equations hold on every honest answer image.
    ok = all(a[t + 2] == f.mul(a[t], a[t])
             for a in (left, right) for t in range(2))
    return f.sub(right[j], left[j]) if ok else 0


def audit_original(f):
    queries = list(product(range(f.n), repeat=2))
    full = Counter(queries)
    edges = {}
    for i in range(2):
        edges[i] = {q: tuple(f.add(q[h], int(h == i)) for h in range(2))
                    for q in queries}
        assert Counter(edges[i].values()) == full
    count = 0
    for db in product(range(f.n), repeat=4):
        replies = {q: answer(f, db, q) for q in queries}
        for (i,j), q in product(product(range(2), repeat=2), queries):
            assert decode(f, replies[q], replies[edges[i][q]], j) == db[2*i+j]
            count += 1
    print(f"F{f.n} original: both complete two-coordinate marginals uniform; {count} honest database/seed/target checks")


def audit_generic():
    f = Field(8, 0b1011)  # t^3+t+1; 1,t,t^2 form a binary basis.
    base = (2, 4, 4, 2)
    binary_queries = list(product(range(2), repeat=2))
    binary = Field(2)
    for db in product(range(2), repeat=4):
        for q in binary_queries:
            for j in range(2):
                y = raw(binary, db, q, j)
                assert binary.sub(binary.mul(y,y), y) == 0
                # Both tests in the selected branch evaluate to constants.
                assert masked_identity(binary, y) == int(y == 1)
    bad = decode(f, (0,0,0,0), (1,0,0,0), 0)
    assert bad == 0 and f.sub(1,0) == 1
    matrices = {}
    for q in binary_queries:
        rows = []
        for j in range(2):
            y = raw(f, base, q, j)
            if q != (0,0):
                assert y not in (0,1)
            # d(y^2/y) = (2 y dy*y - y^2 dy)/y^2 = dy in char 2.
            derivative = (f.mul(f.mul(y, y), f.safe_inv(f.mul(y, y)))
                          if q != (0,0) else 0)
            rows.append(tuple(f.mul(derivative, q[h]) * int(j == k)
                              for h in range(2) for k in range(2)))
        # The formal derivatives of the two square coordinates vanish in F8.
        matrices[q] = rows + [(0,0,0,0)]*2
    for target in range(4):
        i,j = divmod(target,2)
        for q in binary_queries:
            right = tuple(q[h] ^ int(h == i) for h in range(2))
            v = tuple(f.sub(b,a) for a,b in zip(matrices[q][j],matrices[right][j]))
            assert v == tuple(int(h==target) for h in range(4))
    print("F2: every original database is on the locally constant branch, so all frozen native answer derivatives there vanish.")
    print("F8: one common anchor (t,t^2,t^2,t); all 16 honest F2-name/target pairs yield the target row over F8, retaining 2,2 query bits and 4,4 answer symbols.")
    print("Decoder: the ambient generic comparison of (y,y^2) fails off the image; freezing on each true answer image selects the recovering difference.")


if __name__ == '__main__':
    for native in (Field(2), Field(3), Field(4,0b111)):
        audit_original(native)
    audit_generic()
