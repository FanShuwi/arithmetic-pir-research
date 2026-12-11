"""Small exact audit of base-query freezing and generic-database differentiation."""
from collections import Counter
from itertools import product


# GF(16) in the power basis for t^4 + t + 1. The prime field has labels 0 and 1.
def mul(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x & 16:
            x ^= 19
    return z


def inv(x):
    assert x
    return next(y for y in range(1, 16) if mul(x, y) == 1)


def wrapped(x):
    z0, z1 = int(x == 0), int(x == 1)
    safe = x ^ z0
    assert safe
    return z0 ^ mul(1 ^ z0 ^ z1, inv(safe))


def slope(x):
    if x in (0, 1):
        return 0
    return inv(mul(x, x))  # minus equals plus in this test field


def dot(q, x):
    value = 0
    for u, v in zip(q, x):
        value ^= mul(u, v)
    return value


def main():
    n = 3
    base_masks = list(product(range(2), repeat=n))
    common_point = (2, 4, 8)  # 1,t,t^2,t^3 are linearly independent
    assert all(wrapped(wrapped(y)) == y for y in range(16))
    bad = exact = privacy = 0
    for i in range(n):
        right = []
        for q in base_masks:
            r = tuple(b ^ int(j == i) for j, b in enumerate(q))
            right.append(r)
            # At EVERY binary database point the actual frozen answer Jacobians vanish.
            for x in base_masks:
                q_x, r_x = dot(q, x), dot(r, x)
                assert wrapped(wrapped(r_x)) ^ wrapped(wrapped(q_x)) == x[i]
                assert slope(q_x) == slope(r_x) == 0
                bad += 1
            # Generic branch of the *same query name* at a common extension point.
            q_c, r_c = dot(q, common_point), dot(r, common_point)
            j_q = [mul(slope(q_c), b) for b in q]
            j_r = [mul(slope(r_c), b) for b in r]
            coef_q = slope(wrapped(q_c))
            coef_r = slope(wrapped(r_c))
            assert [mul(coef_q, a) ^ mul(coef_r, b) for a, b in zip(j_q, j_r)] == [
                int(j == i) for j in range(n)]
            exact += 1
        assert Counter(right) == Counter(base_masks)
        privacy += len(right)
    print(f"GF(16): all {16} inputs satisfy the zero-test/safe-division involution")
    print(f"GF(2): exact target on {bad} honest target/seed/database triples; both local frozen Jacobians zero on every triple")
    print(f"Frozen names: {privacy} complete translated queries give the correct private marginals")
    print(f"One GF(16) database point: exact unit derivative on all {exact} base-graph seed edges; symbol widths unchanged")


if __name__ == "__main__":
    main()
