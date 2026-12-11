from itertools import product
from math import comb


def digits(n, p):
    total = 0
    while n:
        n, residue = divmod(n, p)
        total += residue
    return total


def flat_degree_checks():
    systems = 0
    for p, dmax, hmax in [(2, 5, 10), (3, 4, 10), (5, 3, 13)]:
        for d in range(1, dmax + 1):
            for h in range(1, hmax + 1):
                powers = [0]
                value = 1
                while value < h:
                    powers.append(value)
                    value *= p
                actual = max(
                    sum(e == 0 for e in beta) + p * sum(beta)
                    for beta in product(powers, repeat=d) if sum(beta) < h
                )
                u = max(j for j in range(h) if digits(j, p) <= d)
                assert actual == d + p * u - digits(u, p)
                assert actual >= d + (p - 1) * min(d, h - 1)
                systems += 1
    print(f"grid normal-form degree: {systems} parameter triples")


def extension(p, m):
    # We use only F_3[X]/(X^2+1) and prime fields.
    assert m == 1 or (p, m) == (3, 2)
    def add(a, b):
        return ((a % p + b % p) % p
                + p * ((a // p + b // p) % p))
    def neg(a):
        return (-a % p) + p * (-(a // p) % p)
    def mul(a, b):
        x, u = a % p, a // p
        y, v = b % p, b // p
        return ((x * y - u * v) % p) + p * ((x * v + y * u) % p)
    def power(a, k):
        r = 1
        while k:
            if k & 1:
                r = mul(a, r)
            a = mul(a, a)
            k >>= 1
        return r
    return add, neg, mul, power


def check_lowering(p, m, tail, d, exhaustive):
    add, neg, mul, power = extension(p, m)
    size = p ** m
    core = m * (p - 1)
    t = core + tail
    Q = size - 1
    def alpha(mask):
        result = 0
        for j in range(core):
            if (mask >> j) & 1 == 0:
                result = add(result, p ** (j // (p - 1)))
        return result
    def times(factors):
        value = 1
        for f in factors:
            value = mul(value, f)
        return value
    def new(mask, y, zeta):
        if mask >> core != (1 << tail) - 1:
            return 0
        a = alpha(mask)
        source = times(y) if mask == (1 << t) - 1 else 0
        invariant = mul(power(a, Q-d),
                        times(add(mul(a, v), neg(z)) for v, z in zip(y,zeta)))
        return add(source,invariant)
    ys = list(product(range(p), repeat=d))
    zs = list(product(range(size), repeat=d))
    if not exhaustive:
        ys = ys[::max(1,len(ys)//8)]
        zs = zs[::max(1,len(zs)//9)]
    degree_count = 0
    identity_count = 0
    for y in ys:
        for zeta in zs:
            values = [new(mask, y, zeta) for mask in range(1 << t)]
            top = 0
            for mask, v in enumerate(values):
                top = add(top, neg(v) if (t - mask.bit_count()) & 1 else v)
                a = alpha(mask)
                for delta in product([0, 1], repeat=d):
                    shifted_y = tuple(add(s, v) for s, v in zip(y, delta))
                    shifted_zeta = tuple(add(s, mul(a, v)) for s, v in zip(zeta, delta))
                    change = add(new(mask,shifted_y,shifted_zeta),neg(v))
                    expected = add(times(shifted_y),neg(times(y))) if mask == (1<<t)-1 else 0
                    assert change == expected
                    identity_count += 1
            assert top == 0
            degree_count += 1
    print(f"p={p}, m={m}, t={t}, D={d}: {degree_count} top coefficients zero, {identity_count} shifts exact")


def scalar_two_digit():
    cnt = 0
    for p in [2,3,5,7,11,13]:
        for h in range(1,p):
            for b in range(p):
                c = [0]*(p*p)
                for k in range(1,h+1):
                    e = p-k+p*k
                    scale = (-1)**(k+1)*comb(h,k)
                    for j in range(e+1):
                        c[j] += scale*comb(e,j)*pow(b,e-j,p)
                assert c[0] % p == b
                assert all(c[j] % p == 0 for j in range(1,p*p) if digits(j,p)<h)
                cnt += 1
    print(f"two-digit scalar row: {cnt} translated centers")


if __name__ == "__main__":
    flat_degree_checks()
    check_lowering(3,2,1,2,True)
    check_lowering(5,1,2,2,True)
    check_lowering(5,1,3,4,False)
    scalar_two_digit()
