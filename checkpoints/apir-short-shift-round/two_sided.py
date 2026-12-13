"""Check the two-sided forest results. Pass 'large' for the optional width-18 rank."""
from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import product
from math import comb
from sys import argv
from forest import canonical, marks, odd, sub, subroot


def appendable(n, budget, catalog, start=0):
    # A nondecreasing sequence of tree indices.
    if n == 0:
        yield ()
        return
    for i in range(start, len(catalog)):
        t, d, c = catalog[i]
        if d > n:
            break
        if c <= budget:
            for h in appendable(n-d, budget-c, catalog, i):
                yield (t,) + h


@cache
def cost(t):
    # Even vertices when used as a child, with an extra edge at the root.
    return len(marks(t)) - odd(t) - 1 + 2*(len(t) % 2)


def children(n, r):
    catalog = [(t, d, cost(t)) for d in range(1, n) for t in rooted(d, r)]
    yield from appendable(n-1, r, catalog)


@cache
def rooted(n, r):
    return tuple(t for t in children(n, r) if cost(t) <= r)


@cache
def trees(n, r):
    return tuple(sorted({canonical(t) for t in children(n, r) if n-odd(t) <= r}))


@cache
def forests(n, r):
    catalog = [(t, d, d-odd(t)) for d in range(1, n+1) for t in trees(d, r)]
    return tuple(appendable(n, r, catalog))


@cache
def cyclekey(t):
    return min(a[i:] + a[:i] for a in (t, t[::-1]) for i in range(len(a)))


def cycles(n, r, length):
    # Each root on the cycle has two extra edges. Its parity is unchanged.
    catalog = [(t, d, d-odd(t)) for d in range(1, n-length+2)
               for t in rooted(d, r+1) if d-odd(t) <= r]

    def extend(prefix, total, budget, left):
        if left == 0:
            if prefix == cyclekey(prefix):
                for other in forests(total, budget):
                    yield prefix, other
            return
        for t, d, c in catalog:
            if d > total-left+1:
                break
            if c <= budget and (not prefix or t >= prefix[0]):
                yield from extend(prefix+(t,), total-d, budget-c, left-1)
    yield from extend((), n, r, length)


@cache
def path(t):
    if len(t) == 1:
        return t[0]
    return tuple(sorted(t[0] + (path(t[1:]),)))


@cache
def broken(t):
    # Inclusion-exclusion on the event that some cycle edge was dropped.
    # After forcing a nonempty set absent, the remaining graph is a forest.
    n = len(t)
    terms = Counter()
    for mask in range(1, 1 << n):
        starts = [i for i in range(n) if mask >> i & 1]
        pairs = zip(starts, starts[1:] + [n+starts[0]])
        components = tuple(sorted(canonical(path((t+t)[a:b])) for a, b in pairs))
        terms[components] += (-1)**(len(starts)-1)
    return terms


def coefficients(key, bound):
    t, f = key
    if not t:
        return {((), g): w for g, w in sub(f, bound).items()}
    ans = Counter()
    for parts in product(*(subroot(tree).items() for tree in t)):
        u, g, w = (), f, 1
        for (root_and_other, copies) in parts:
            root, other = root_and_other
            u += root,
            g += other
            w *= copies
        u = cyclekey(u)
        order = sum(map(odd, u))
        if order <= bound:
            for rest, mult in sub(tuple(sorted(g)), bound-order).items():
                ans[u, rest] += w*mult
    for h, w in broken(t).items():
        for g, mult in sub(tuple(sorted(f+h)), bound).items():
            ans[(), g] += w*mult
    return ans


def subtract(v, u, c, p):
    for key, x in u.items():
        y = (v.get(key, 0)-c*x) % p
        if y:
            v[key] = y
        else:
            v.pop(key, None)


def solve(n, r, s, p, witness, one_cycle=False):
    bound = n-s-2
    assert (n-s) % 2 == 0 and n < p
    basis = {}
    ids = {((), ()): 0}

    def insert(key):
        a = {ids.setdefault(t, len(ids)+(1 << 40 if t[0] else 0)): x % p
             for t, x in coefficients(key, bound).items() if x % p}
        v = {key: 1} if witness else {}
        while a:
            j = max(a)
            if j == 0 or j not in basis:
                c = pow(a[j], -1, p)
                row = {t: x*c % p for t, x in a.items()}
                combi = {t: x*c % p for t, x in v.items()}
                if j == 0:
                    assert witness
                    return combi
                basis[j] = row, combi
                return None
            c = a[j]
            subtract(a, basis[j][0], c, p)
            if witness:
                subtract(v, basis[j][1], c, p)
        return None

    def count(t):
        return int(len(t) > 1) + sum(count(child) for child in t)
    choices = sorted(forests(n, r), key=lambda f: (sum(map(count, f)), -len(f), f))
    print('width,r,s,p', n, r, s, p, 'forests', len(choices), flush=True)
    for i, f in enumerate(choices, 1):
        answer = insert(((), f))
        if answer:
            # Check directly from the resulting coefficients, with no pivots.
            check = Counter()
            total = 0
            for key, c in answer.items():
                t, f = key
                assert not t and sum(len(marks(a)) for a in f) == n
                assert sum(map(odd, f)) >= n-r
                total += 2**(n-len(f))
                for g, mult in sub(f, bound).items():
                    check[g] += c*mult
            assert {g: x % p for g, x in check.items() if x % p} == {(): 1}
            digest = sha256(repr(sorted(answer.items())).encode()).hexdigest()
            print('YES after', i, 'support', len(answer), 'subsets', total, 'digest', digest)
            U, V = [sum(comb(n, j) for j in range(z+1)) for z in (r, s)]
            M = 1 + n + comb(n, 2)
            lengths = [M, M, U, V]
            print('messages', lengths, 'dense', sum((p**k-1).bit_length() for k in lengths),
                  'padded elements', sum(lengths), 'width', (p-1).bit_length(), flush=True)
            return answer
    assert not witness
    print('NO forest rank', len(basis), 'columns', len(ids), flush=True)
    if one_cycle:
        for length in range(2, (n+r)//2+1):
            count_new = 0
            for key in cycles(n, r, length):
                assert insert(key) is None
                count_new += 1
            print('NO adding cycle', length, 'new inputs', count_new,
                  'rank', len(basis), 'columns', len(ids), flush=True)
    sub.cache_clear()
    subroot.cache_clear()



def dense(answer):
    # All seed entries equal to y just in this check. Evaluate at the actual
    # shifts by summing over vertex signs on each INPUT representative.
    from math import prod
    n, p, y = 12, 13, 5
    right = Counter()
    left = Counter()
    for (_, forest), c in answer.items():
        edges = []
        next_index = 0

        def visit(t):
            nonlocal next_index
            i = next_index
            next_index += 1
            for child in t:
                j = visit(child)
                edges.append((1 << i) | (1 << j))
            return i
        for t in forest:
            visit(t)
        assert next_index == n
        for z in range(1 << n):
            value = prod(1 + (-1)**((z & e).bit_count())*y for e in edges)
            right[z.bit_count()] += c*value
        # Independent expansion of the entire second symbol, using the order
        # and number of retained edges, without the shifted evaluation.
        for b, count in sub(forest, n).items():
            if b:
                k = sum(map(odd, b))
                num_edges = sum(len(marks(t))-1 for t in b)
                left[k] += c*count*pow(y, num_edges, p)
    assert all(k >= n-2 or v % p == 0 for k, v in left.items())
    resid = {}
    for h in range(n+1):
        right[h] = right[h] * pow(comb(n, h), -1, p) % p
        left_value = 0
        for k, weight in left.items():
            for t in range(k+1):
                left_value += (weight * (-1)**t * comb(h, t) * comb(n-h, k-t)
                               * pow(comb(n, k), -1, p))
        # Here left_value has no sign from the original full character yet.
        resid[h] = left_value % p
        assert (right[h] - resid[h]) % p == 1
    # Compute both contractions for every database frequency on selected
    # targets. The common omitted sign is (-1)^h.
    data = [int.from_bytes(sha256(str(i).encode()).digest(), 'big') % p
            for i in range(1 << n)]
    spectrum = data.copy()
    for i in range(n):
        for j in range(1 << n):
            if (j >> i) & 1:
                continue
            k = j | (1 << i)
            a, b = spectrum[j], spectrum[k]
            spectrum[j], spectrum[k] = (a+b) % p, (a-b) % p
    inv = pow(1 << n, -1, p)
    for x in (0, 19, 310, 2026, 4095):
        group = Counter()
        for s, a in enumerate(spectrum):
            h = (s & x).bit_count()
            group[h] += inv*a*(-1)**h
        high = sum(right[h]*v for h, v in group.items()) % p
        low = sum(resid[h]*v for h, v in group.items()) % p
        assert (high-low) % p == data[x]
        print('dense target', x, 'contractions', high, low, 'record', data[x])


if __name__ == '__main__':
    if 'large' in argv:
        solve(18, 2, 4, 1009, False)
    else:
        dense(solve(12, 2, 2, 13, True))
        solve(16, 2, 4, 1009, True)
        solve(14, 2, 2, 1009, False, True)
