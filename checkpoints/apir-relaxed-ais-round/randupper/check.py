"""Native-degree mask packing and effective mixed-difference certificates, exactly."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product


class Field:
    def __init__(self, p, f):
        self.p, self.f = p, tuple(f)
        self.e, self.q = len(f) - 1, p ** (len(f) - 1)
        self.digits = tuple(tuple((x // p**j) % p for j in range(self.e))
                            for x in range(self.q))
        assert all(self.power(x, self.q - 1) == 1 for x in range(1, self.q))

    def pack(self, a):
        return sum((x % self.p) * self.p ** j for j, x in enumerate(a))

    @lru_cache(None)
    def add(self, x, y):
        return self.pack([a + b for a, b in zip(self.digits[x], self.digits[y])])

    @lru_cache(None)
    def neg(self, x):
        return self.pack([-v for v in self.digits[x]])

    @lru_cache(None)
    def mul(self, x, y):
        coeff = [0] * (2 * self.e - 1)
        for j, a in enumerate(self.digits[x]):
            for k, b in enumerate(self.digits[y]):
                coeff[j + k] += a * b
        for i in reversed(range(self.e, len(coeff))):
            for j in range(self.e):
                coeff[i - self.e + j] -= coeff[i] * self.f[j]
        return self.pack(coeff[:self.e])

    @lru_cache(None)
    def power(self, x, n):
        v = 1
        while n:
            if n & 1:
                v = self.mul(v, x)
            x, n = self.mul(x, x), n >> 1
        return v

    def dot(self, xs, ys):
        v = 0
        for x, y in zip(xs, ys):
            v = self.add(v, self.mul(x, y))
        return v

    def moore(self, basis, z):
        rows = []
        line = [*basis, z]
        for _ in basis:
            rows.append(line)
            line = [self.power(v, self.p) for v in line]
        for j in range(len(basis)):
            pivot = next(k for k in range(j, len(basis)) if rows[k][j])
            rows[j], rows[pivot] = rows[pivot], rows[j]
            inv = self.power(rows[j][j], self.q - 2)
            rows[j] = [self.mul(inv, v) for v in rows[j]]
            for k in range(len(basis)):
                if k != j:
                    t = self.neg(rows[k][j])
                    rows[k] = [self.add(x, self.mul(t, y)) for x, y in zip(rows[k], rows[j])]
        return tuple(row[-1] for row in rows)


def check_field(f, N):
    masks = list(product(range(2), repeat=N))
    data = [f.q - 1 - j for j in range(N)]
    left_hist = Counter()
    right_hists = [Counter() for _ in data]
    low, fail, paths = 0, 0, 0
    for g in range(f.q):
        small = any(f.power(g, f.p**d) == g for d in range(1, N))
        low += int(small)
        basis = [f.power(g, j) for j in range(N)]
        packets = {}
        for mask in masks:
            if small:
                # Fixed-role finite control. Set wrong fallback on all high-e, low-g cases.
                name = (0, *mask)
                row = mask if f.e <= 2 * N else (0,) * N
            else:
                z = f.dot(basis, mask)
                name = (1, g, z) + (0,) * (N - 2)
                row = f.moore(basis, z)
                assert row == mask
            packets[mask] = (name, f.dot(row, data))
        for mask in masks:
            name, v = packets[mask]
            left_hist[name] += 1
            for i in range(N):
                partner = tuple(bit ^ (j == i) for j, bit in enumerate(mask))
                rname, w = packets[partner]
                right_hists[i][rname] += 1
                recovered = f.add(w, f.neg(v)) if mask[i] == 0 else f.add(v, f.neg(w))
                assert (recovered != data[i]) == (small and f.e > 2 * N)
                fail += int(recovered != data[i])
                paths += 1
    assert all(hist == left_hist for hist in right_hists)
    if f.e > 2 * N:
        assert low * 2 ** N < f.q
    print(f"F_{f.p}^{f.e}, N={N}: low-degree samples {low}/{f.q}, "
          f"{paths} target/seed paths, {fail} pessimistic fallback errors, exact marginals")


def check_stencil(k):
    vel = list(product((-1, 1), repeat=k))
    m = len(vel)
    support = Counter({(0, (0,) * k): 1})
    for v in vel:
        out = support.copy()
        for (h, b), c in support.items():
            out[(h + 1, tuple(x - t for x, t in zip(b, v)))] += c
        support = out
    for v in vel:
        projected = defaultdict(int)
        for (h, b), c in support.items():
            z = tuple(x + h * t for x, t in zip(b, v))
            projected[z] += (-1) ** (m - h) * c
        assert not any(projected.values())
    assert sum(c * (-1)**(m - h) for (h, _), c in support.items() if not h) == (-1)**m
    assert len(support) <= (m + 1) * (2*m + 1)**k
    print(f"{k} binary phases: {2**m} subset terms, {len(support)} distinct test points, "
          f"all {m} velocity projections vanish, target survives")


if __name__ == "__main__":
    check_field(Field(2, [1, 1, 0, 0, 0, 0, 0, 1]), 3)
    check_field(Field(3, [1, 0, 1]), 3)
    check_field(Field(3, [1, 2, 0, 0, 0, 1]), 2)
    for k in (1, 2, 3, 4):
        check_stencil(k)
    from moments import main as check_moments
    check_moments()
