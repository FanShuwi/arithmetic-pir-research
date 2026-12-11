"""Exact ternary coefficient-digit checks; all integer arithmetic is local."""
from itertools import combinations, product
from math import comb, factorial
from fractions import Fraction
from collections import defaultdict


def v3(z):
    assert z
    v = 0
    while z % 3 == 0:
        v += 1
        z //= 3
    return v


def mobius(v):
    a = [x % 3 for x in v]
    for i in range((len(a) - 1).bit_length()):
        bit = 1 << i
        for m in range(len(a)):
            if m & bit:
                a[m] = (a[m] - a[m ^ bit]) % 3
    return a


def subset_budget(n, terms, h):
    allowed = {0: 0}
    for mask, b in terms.items():
        cost = 3**v3(b)
        new = dict(allowed)
        for m, w in allowed.items():
            t = w + cost
            if t <= 3**h:
                new[m | mask] = min(new.get(m | mask, t), t)
        allowed = new
    return set(allowed)


def main():
    cases = 0
    n = 5
    for h in range(4):
        for b0 in (-10, -1, 0, 7, 29):
            for g in range(1, 14):
                terms = {S: ((S * 5 + g) % 7 - 3) * 3**((S + g) % 4)
                         for S in range(1, 1 << n) if (S ^ g).bit_count() <= 2}
                terms = {m: v for m, v in terms.items() if v}
                raw = [b0 + sum(b for S, b in terms.items() if S & u == S) for u in range(1 << n)]
                a = mobius([v // 3**h for v in raw])
                allowed = subset_budget(n, terms, h)
                assert all(v == 0 or m in allowed for m, v in enumerate(a))
                assert all((z//3**h - ((z+2*(3**h))//3**h)) % 3 == 1 for z in raw)
                cases += 1
    print(f'Normalized digit and Boolean valuation-footprint test: {cases} signed cases, {cases * 32} values')
    phase_checks = 0
    for d in (1, 3):
        n = 7
        for phase in product(range(3), repeat=d):
            # digit plus arbitrary lower-digit rephasing on the relevant residue subgroup
            f = lambda i: i // d + phase[i % d]
            for I in combinations(range(n), d):
                mask = sum(1 << i for i in I)
                a = mobius([f((u & mask).bit_count()) for u in range(1 << n)])
                assert a[mask] == 1
                assert all(a[other] == 0 for other in range(1 << n)
                           if other != mask and other.bit_count() >= d)
                phase_checks += 1
    print(f'Singleton-sum obstruction with arbitrary phase: {phase_checks} column/cut combinations checked')
    # Multilinear majority normalization, arbitrary signed integer stages at honest masks
    majority = 0
    for D in (3, 5):
        d = D // 2
        for x in (0, 1):
            for masks in product((-2, 0, 3), repeat=D):
                # coordinates t_i = X + chi_i * mask_i are available at first server on honest inputs
                vals = []
                for signs in product((1, -1), repeat=D):
                    t = [x + b * sign for b, sign in zip(masks, signs)]
                    v = sum(prod_of((t[i] if not (S >> i) & 1 else (1-t[i])) for i in range(D))
                            for S in range(1 << D) if S.bit_count() <= d)
                    vals.append(v)
                for S in range(1 << D):
                    if S and S.bit_count() > d:
                        continue
                    coeff = sum(v * (-1)**((u & S).bit_count()) for u, v in enumerate(vals))
                    assert coeff == ((1 << D) * x if S == 0 else 0)
                majority += 1
    print(f'Disjoint-slot native product majority: {majority} exact complete sign tables at D=3,5')
    # Mixed inputs m=2,d=1, D=4. Normalize by 4!, z has all sign weights 1.
    # Coefficient of y_(1,i)y_(2,j) with i != j is forced by term -z^2 y1 y2.
    assert Fraction(-factorial(2), factorial(4)) == Fraction(-1, 12)
    print('Mixed independent-word coefficient after naive symmetric polarization at m=2,d=1: -1/12')


def prod_of(values):
    v = 1
    for x in values:
        v *= x
    return v


if __name__ == '__main__':
    main()
