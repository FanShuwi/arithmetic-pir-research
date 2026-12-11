"""Exact checks for pruning.md. Standard library only."""
from itertools import combinations, product
from math import comb


def sign(x):
    return 1 - 2 * (x.bit_count() % 2)


def xor_sum(items):
    out = 0
    for item in items:
        out ^= item
    return out


def walsh(values):
    out = list(values)
    width = 1
    while width < len(out):
        for base in range(0, len(out), 2 * width):
            for j in range(base, base + width):
                x, y = out[j], out[j + width]
                out[j], out[j + width] = x+y, x-y
        width *= 2
    return out


def support_paths():
    n, layers, k = 7, 2, 2
    menu = [0b1000111, 0b1100110, 0b1101100, 0b1000101, 0b1100101]
    all_tuples = list(combinations(menu, k))
    actual = {0}
    count = 0
    for level in range(layers):
        reached = set(actual)
        for parent in actual:
            for masks in all_tuples:
                values = []
                for u in range(2**n):
                    x, y = (sign(m & u) for m in masks)
                    values.append(sign(parent & u) * (1 - 3*x + 5*y + 2*x*y))
                spec = {idx for idx, val in enumerate(walsh(values)) if val}
                predicted = {parent ^ xor_sum(ms) for j in range(k+1)
                             for ms in combinations(masks, j)}
                assert spec == predicted
                reached.update(spec)
                count += 1
        actual = reached
    ball = {xor_sum(ms) for j in range(min(k*layers, len(menu))+1)
            for ms in combinations(menu, j)}
    assert actual == ball
    assert len(actual) <= sum(comb(len(menu), j) for j in range(k*layers+1))
    print(f"Walsh transitions: {count} physical-sign transforms; two-level reachable labels {len(actual)}/{2**n}")


def common_words(mask, public, n, modulus):
    hidden = [(mask >> i) & 1 for i in range(n)]
    queries = []
    cuts = []
    for masks in ((1, 5), (3, 7), (2, 6)):
        new, words, pads = [], [], []
        for value in hidden:
            for probe in masks:
                beta = 4 - sign(public & probe)*value
                word = (beta + sign(public & probe)*value) % modulus
                words.append(word)
                pads.append(beta)
                new.extend([(beta >> b) & 1 for b in range(modulus.bit_length()-1)])
                new.append(0)  # no-wrap flag
        cuts.append(min(c for c in range(modulus)
                        if all(c not in (t, (t+1) % modulus) for t in pads)))
        queries.append(tuple(words))
        hidden += new
    return (public, tuple(queries), tuple(cuts))


def collisions():
    n, modulus = 3, 16
    pairs = 0
    for u in range(2**n):
        left = common_words(0, u, n, modulus)
        assert left[-1] == (0, 0, 0)
        for t in range(1, 2**n):
            bit = t & -t
            assert left == common_words(bit, u, n, modulus)
            assert sign(t & u) == -sign(t & (u ^ bit))
            pairs += 1
    print(f"Honest common-prefix collisions: {pairs} pairs, three layers of dependent hidden labels")


def weight(q, p):
    s = 0
    while q:
        q, r = divmod(q, p)
        s += r
    return s


def digit_test():
    total = 0
    for p in (3, 5, 7):
        for r in (1, 2, 3):
            for budget in range(17):
                best = max(sum(weight(x,p) for x in ks)
                           for ks in product(range(budget+1), repeat=r)
                           if sum(ks) <= budget)
                for d in range(10):
                    q, b = divmod(d+1, r*(p-1))
                    assert (best > d) == (budget >= r*(p**q-1)+b*p**q)
                    total += 1
    n,p,r = 5,3,2
    domains = range(2**n)
    # Coefficients depend on the entire public address u. As functions of v the
    # surviving digit degrees are 1+1, even though the ordinary degree is six.
    G = []
    for u in domains:
        row = []
        for v in domains:
            a = sum((2*u+i*i+1)*sign((1<<i)&v) for i in range(n))
            b = sum((u*u+u*i+3*i+2)*sign((1<<i)&v) for i in range(n))
            row.append(((u+1)*a**3*b**3 + u*a**3 + b) % p)
        G.append(row)
    spectra = [walsh(row) for row in G]
    assert all(value%p == 0 for row in spectra for j,value in enumerate(row)
               if j.bit_count()>r)
    lhs = sum(G[u][u] for u in domains) % p
    rhs = (sum(sign(u&j)*spectra[u][j] for u in domains for j in domains
               if j.bit_count()<=r) * pow(len(domains),-1,p)) % p
    assert lhs == rhs
    print(f"Digit thresholds: {total} exact comparisons; signed diagonal of {len(G)}x{len(G)} matrix verified mod {p}")


if __name__ == "__main__":
    support_paths()
    collisions()
    digit_test()
