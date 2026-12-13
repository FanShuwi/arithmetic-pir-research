"""Exact small cases for noise in degree two.  No packages required."""
from itertools import product, combinations
from fractions import Fraction
from math import prod


def linear(rows, x):
    out = 0
    while x:
        p = x & -x
        out ^= rows[p.bit_length()-1]
        x ^= p
    return out


def subspaces(n, r):
    for piv in combinations(range(n), r):
        rows = [1 << p for p in piv]
        free = [(i, j) for i, p in enumerate(piv) for j in range(p+1, n) if j not in piv]
        for fill in range(1 << len(free)):
            a = rows.copy()
            for k, (i, j) in enumerate(free):
                if fill >> k & 1:
                    a[i] ^= 1 << j
            yield a


def affine(m):
    return [sum((((a & x).bit_count() ^ (a >> m)) & 1) << x
                for x in range(1 << m)) for a in range(2 << m)]


def macwilliams():
    m = 3
    # degree <=2 is the even-weight code of length 8
    # functionals on it have representatives modulo the all-ones string
    forms = affine(m)
    atoms = [a & b for a, b in product(forms, repeat=2)]
    L = len(atoms)
    biases = []
    for x in range(128):
        c = sum((-1)**((x & y).bit_count() & 1) for y in atoms)
        assert 0 <= c <= L
        w = min(x.bit_count(), 8-x.bit_count())
        flats = [a for a in range(256) if a.bit_count() == 2]
        reject = sum((x & a).bit_count() & 1 for a in flats)
        assert reject == w*(8-w)
        biases.append(c)
    for r in range(1, 8):
        obs = 0
        best = {j: 0 for j in (1, 2, 4, 8)}
        for basis in subspaces(7, r):
            vals = [biases[linear(basis, x)] for x in range(1 << r)]
            for j in best:
                best[j] = max(best[j], sum(v**j for v in vals))
            obs += 1
        expect = prod(Fraction((1 << 7)-(1 << i), (1 << r)-(1 << i)) for i in range(r))
        assert obs == expect
        probs = [Fraction(val, (1 << r)*L**j) for j, val in best.items()]
        assert all(a >= b for a, b in zip(probs, probs[1:]))
        print("dual dim", r, "subspaces", obs,
              "peak on 1,2,4,8 sums", *(str(a) for a in probs))


def small_pir(m):
    size = 1 << m
    coords = list(range(size))
    forms = affine(m)[:size]
    all_errors = [a & b for a, b in product(forms, repeat=2)]
    totals = []
    for x in coords:
        for j in range(m):
            wrong = 0
            for e in all_errors:
                for q in coords:
                    a = (forms[q] ^ e) >> x & 1
                    b = forms[q ^ (1 << j)] >> x & 1
                    wrong += a ^ b ^ (x >> j & 1)
            assert wrong == (size**3 // 4 if x else 0)
            totals.append(wrong)
    print("real XOR, m", m, "total", size**3*len(totals), "worst failure", Fraction(max(totals), size**3))
    # Standard projection on linear rows. All degree-two images for m=3.
    # ANF coordinates from values on weights one and two.
    def unpack(y):
        idx = [1 << i for i in range(m)]
        z = sum(i for i in idx if y >> i & 1)
        for k, (i, j) in enumerate(combinations(idx, 2)):
            if ((y >> (i+j)) ^ (y >> i) ^ (y >> j)) & 1:
                z |= 1 << (k+m)
        return z
    E = [unpack(y) for y in all_errors]
    obs, best, mostzeros = 0, 0, 0
    n = m*(m-1)//2
    choices = product(coords, repeat=n) if m <= 3 else [[0]*n]
    for h in choices:
        T = [1 << j for j in range(m)] + list(h)
        eps = [linear(T, e) for e in E]
        z = eps.count(0)
        assert z * 4**m <= (size**2) * 3**m
        besti = 0
        for j in range(m):
            idx = 1 << j
            cnt = 0
            for err in eps:
                for q in coords:
                    a, b = q ^ err, q ^ idx
                    cnt += idx in (a, b, a ^ b)
            assert cnt == z*size+2*(len(E)-z)-eps.count(idx)
            besti += cnt
        mostzeros = max(mostzeros, z)
        best = max(besti, best)
        obs += 1
    assert Fraction(mostzeros, len(E)) == Fraction(3, 4)**m
    assert Fraction(best, size**3*m) <= Fraction(3, 4)**m + Fraction(2, size)
    print("fixed projection trials", obs, "m", m,
          "best mean exact", Fraction(best, size**3*m),
          "conditional optimal uniform-table success", (1+Fraction(best, size**3*m))/2)


if __name__ == "__main__":
    macwilliams()
    for n in (3, 5):
        small_pir(n)
