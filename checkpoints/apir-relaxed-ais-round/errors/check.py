"""Exhaustive true queries for subfield flags. Only Python's standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product


class Field:
    def __init__(self, p, modulus):
        self.p = p
        self.mod = modulus
        self.e = len(modulus) - 1
        self.size = p**self.e
        self.coords = [self.expand(i) for i in range(self.size)]
        self.tables = {(x, y): self.multiply(x, y) for x, y in product(range(self.size), repeat=2)}
        assert all(any(self.mul(x, y) == 1 for y in range(1, self.size)) for x in range(1, self.size))

    def expand(self, value):
        return [(value // self.p**j) % self.p for j in range(self.e)]

    def pack(self, coeff):
        return sum(self.p**j * (v % self.p) for j, v in enumerate(coeff))

    def add(self, a, b):
        return self.pack([x + y for x, y in zip(self.coords[a], self.coords[b])])

    def neg(self, a):
        return self.pack([-x for x in self.coords[a]])

    def multiply(self, a, b):
        c = [0] * (2 * self.e - 1)
        for i, x in enumerate(self.coords[a]):
            for j, y in enumerate(self.coords[b]):
                c[i+j] += x*y
        for high in range(len(c)-1, self.e-1, -1):
            for j in range(self.e):
                c[high-self.e+j] -= c[high] * self.mod[j]
        return self.pack(c[:self.e])

    def mul(self, x, y):
        return self.tables[x, y]

    def power(self, x, n):
        y = 1
        while n:
            if n & 1:
                y = self.mul(x, y)
            x = self.mul(x, x)
            n //= 2
        return y


def check(f, cap=2, rho=3):
    q = f.size
    sets = [{x for x in range(q) if f.power(x, f.p**d) == x} for d in range(1, cap+1)]

    def contained(xs):
        return any(all(x in sub for x in xs) for sub in sets)

    # The protocol samples rho actual native elements. Marginalize only afterward.
    flags = Counter(contained(seeds) for seeds in product(range(q), repeat=rho))
    query_laws = []
    masks = tuple(product(range(2), repeat=2))
    worst = Fraction()
    for i in (0, 1):
        left, right = Counter(), Counter()
        for mask in masks:
            partner = tuple(k ^ (i == j) for j, k in enumerate(mask))
            for flag, count in flags.items():
                left[mask, flag] += count
                right[partner, flag] += count
        query_laws.append((left, right))

        for data in product(range(q), repeat=2):
            def answer(mask, flag):
                if flag and not contained(data):
                    return 0
                return f.add(f.mul(mask[0], data[0]), f.mul(mask[1], data[1]))
            errors = 0
            for mask in masks:
                partner = tuple(k ^ (i == j) for j, k in enumerate(mask))
                for flag, count in flags.items():
                    diff = f.add(answer(partner, flag), f.neg(answer(mask, flag)))
                    recovered = f.neg(diff) if mask[i] else diff
                    errors += count * (recovered != data[i])
            worst = max(worst, Fraction(errors, len(masks) * q**rho))
    assert query_laws[0] == query_laws[1]
    if f.e <= cap:
        assert flags[True] == q**rho and worst == 0
    else:
        assert worst == Fraction(flags[True], q**rho) <= Fraction(cap, 2**rho)
    print(f'F{q}: flag probability {Fraction(flags[True],q**rho)}, worst database/target error {worst}, full marginals equal')


if __name__ == '__main__':
    for prime, poly in ((2, [0,1]), (2,[1,1,1]), (2,[1,1,0,1]),
                        (2,[1,1,0,0,1]), (3,[0,1]), (3,[1,0,1]),
                        (3,[1,2,0,1])):
        check(Field(prime, poly))
