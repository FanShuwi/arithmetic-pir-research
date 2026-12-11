"""Exact reconstruction of hidden marginals on the two-symbol slice of a four-symbol design."""
from itertools import product
from collections import Counter

all_words = list(product(range(4), repeat=2))
visible = list(product(range(2), repeat=2))
names = ((), (0,), (1,), (0, 1))


def marginals(mu):
    tab = {}
    for u in names:
        for z, mass in zip(all_words, mu):
            key = u, tuple(z[j] for j in u)
            tab[key] = (tab.get(key, 0) + mass) % 3
    return tab


def lift_cell(u, b):
    mu = []
    for z in all_words:
        v = 1
        for j, s in enumerate(z):
            if j in u:
                v *= int(s == b[u.index(j)]) - int(s == 2)
            else:
                v *= int(s == 2)
        mu.append(v % 3)
    return mu


def evaluate(q, i, z, completed):
    def y(u, mismatch=()):
        subset = tuple(sorted(set(u) | set(mismatch)))
        return q[subset, tuple(z[j] for j in subset)]

    def zeta(mismatch):
        return 2 * y((), mismatch) - y((0,), mismatch) - y((1,), mismatch)

    baseline = y(()) - 2 * zeta(())
    for j in range(2):
        if i[j] == z[j]:
            baseline += zeta(())
        elif completed:
            baseline += zeta((j,))
    return baseline % 3


def rank2(rows):
    pivots = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j not in pivots:
                pivots[j] = x
                break
            x ^= pivots[j]
    return len(pivots)


def run():
    keys = [(u, b) for u in names for b in product(range(2), repeat=len(u))]
    basis = {key: lift_cell(*key) for key in keys}
    for key, mu in basis.items():
        q = marginals(mu)
        assert all(q[other] == int(key == other) for other in keys)
    print('marginal right inverse: all', len(keys) ** 2, 'entries of identity verified')
    supports = [dict.fromkeys(marginals([0] * 16), 0),
                {key: int(key == ((), ())) for key in marginals([0] * 16)}]
    assert sum(supports[1][((0,), (z,))] for z in range(4)) % 3 != supports[1][((), ())]
    count = 0
    shifts = {i: marginals([int(z == i) for z in all_words]) for i in all_words}
    for coset_index, base in enumerate(supports):
        hist = Counter()
        for pattern in product(range(3), repeat=4):
            c = dict(zip(names, pattern))
            mu = [sum((c[u] - base[u, b]) * basis[u, b][j] for u, b in keys) % 3 for j in range(16)]
            q = {key: (v + base[key]) % 3 for key, v in marginals(mu).items()}
            assert all(q[u, b] == c[u] for u, b in keys)
            for completed in (False, True):
                ranks = [rank2([sum((evaluate(q, i, z, completed) == b) << k for k, z in enumerate(visible)) for i in visible]) for b in (0, 1)]
                for b, rank in enumerate(ranks):
                    hist[completed, b] += rank == 4
                for i in all_words:
                    for sign in (-1, 1):
                        q1 = {key: (v + sign * shifts[i][key]) % 3 for key, v in q.items()}
                        for z in all_words:
                            assert (evaluate(q1, i, z, completed) - evaluate(q, i, z, completed)) % 3 == (sign * (i == z)) % 3
                            count += 1
        print('affine coset', coset_index, 'full mod-2 rank counts over 81 true lifts', dict(hist))
        assert all(hist[completed, b] for completed in (False, True) for b in (0, 1))
    print('exact trit column identities, counting both algebraic signs:', count)

if __name__ == '__main__':
    run()
