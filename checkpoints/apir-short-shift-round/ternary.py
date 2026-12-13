"""Ternary cubic protocol. Standard library, all indices LSB first."""
from collections import Counter
from itertools import combinations, product
from functools import reduce
from operator import xor


def add(items):
    return reduce(xor, items, 0)


def sign(u, x):
    return 1 if (u & x).bit_count() % 2 == 0 else -1


BASES = [b for b in combinations(range(1, 8), 3) if add(b) != 0]
assert len(BASES) == 28


def dual(basis):
    return tuple(next(z for z in range(1, 8)
                      if all((z & v).bit_count() % 2 == (v == u) for v in basis))
                 for u in basis)


def lift(u, a, b):
    return add(a << (b * j) for j in range(3) if u >> j & 1)


def layout(b):
    t = 1 << b
    N = t**3
    names = sorted({lift(u, a, b) for u in range(1, 8) for a in range(t)})
    index = {name: i for i, name in enumerate(names)}
    m = len(names)
    assert m == 1 + 7 * (t - 1)
    slots = []
    for s in range(N):
        things = []
        for basis in BASES:
            ids = []
            for u, v in zip(basis, dual(basis)):
                a = add((s >> (b * j)) & (t - 1) for j in range(3) if v >> j & 1)
                ids.append(index[lift(u, a, b)])
            assert add(names[i] for i in ids) == s
            things.append(tuple(ids))
        c = Counter(i for tup in things for i in tup)
        assert all(num % 3 == 0 for num in c.values())
        slots.append(things)
    print('layout', b, 'padded', N, 'm', m, 'decompositions', 28*N,
          'one-factor occurrences', 84*N)
    return names, slots


def normalize(tris):
    return {t: c for t, c in tris.items() if c % 3}


def formal(names, slots):
    # Expand shifted cubic, subtract the table at the unshifted point
    # and subtract the required character. No multiplicity formula used.
    for s, terms in enumerate(slots):
        z = Counter({((), s): -1})
        for i, j, k in terms:
            t = i, j, k
            for S in range(8):
                pick = add(names[t[l]] for l in range(3) if S >> l & 1)
                rest = tuple(sorted(t[l] for l in range(3) if not (S >> l & 1)))
                z[(rest, pick)] += 1
            z[(tuple(sorted(t)), 0)] -= 1
            for u, v, w in ((i, j, k), (j, k, i), (k, i, j)):
                z[(tuple(sorted((v, w))), names[u])] -= 1
        assert not normalize(z)
    print('formal identity OK for', len(slots), 'characters')


def table(y, terms, m):
    # Entry 0 includes all constant terms.
    values = [0] * m
    for (i, j, k), c in terms:
        a, b, d = y[i], y[j], y[k]
        values[0] += c * a * b * d
        values[i] += c * b * d
        values[j] += c * d * a
        values[k] += c * a * b
    return tuple(v % 3 for v in values)


def scalar(y, terms):
    return sum(c * y[i] * y[j] * y[k] for (i, j, k), c in terms) % 3


def collected(terms):
    d = Counter()
    for triple, c in terms:
        d[tuple(sorted(triple))] += c
    return tuple((t, c % 3) for t, c in d.items() if c % 3)


def exhaustive(names, slots):
    m = len(names)
    N = len(slots)
    terms = [collected((t, 1) for t in ts) for ts in slots]
    assert m == N == 8
    seeds = list(product(range(3), repeat=m))
    masks = {y: tuple(table(y, g, m) for g in terms) for y in seeds}
    delta = [tuple(sign(w, x) for w in names) for x in range(N)]
    count = 0
    for x in range(N):
        d = delta[x]
        seen = set()
        for y in seeds:
            shifted = tuple((v + h) % 3 for v, h in zip(y, d))
            assert shifted not in seen
            seen.add(shifted)
            for s, r in enumerate(masks[y]):
                l = scalar(shifted, terms[s])
                target = (l - sum(c * h for c, h in zip(r, d))) % 3
                assert target == sign(s, x) % 3
                count += 1
        assert seen == masks.keys()
    print('all seeds', len(seeds), 'targets', N, 'Walsh columns', N, 'checks', count)


def digits(num, e):
    return [(num // (3**j)) % 3 for j in range(e)]


def pack(y, e):
    return [sum(t * 3**j for j, t in enumerate(y[i:i+e])) for i in range(0, len(y), e)]


def raw_width(trits):
    return (3**trits - 1).bit_length()


def wire(names, slots, N0, e, show):
    m = len(names)
    N = len(slots)
    db = [(7*z*z + 4*z + z//2 + 5) % (3**e) for z in range(N0)]
    # all field operations are additions or scalar multiplications over F3
    data = [digits(d, e) for d in db]
    coeff = [[(pow(N, -1, 3) * sum(sign(s, j)*row[i] for j, row in enumerate(data))) % 3
              for s in range(N)] for i in range(e)]
    Ts = [collected((t, c) for c, lst in zip(g, slots) for t in lst) for g in coeff]
    y = tuple((5*i*i + i//3 + 2) % 3 for i in range(m))
    q = pack(y, e)
    un = lambda a: tuple(d for word in a for d in digits(word, e))[:m]
    R = [table(un(q), g, m) for g in Ts]
    right = [sum(R[i][j] * 3**i for i in range(e)) for j in range(m)]
    for x in range(N):
        d = [sign(w, x) for w in names]
        left_q = pack([(v+h) % 3 for v,h in zip(y,d)], e)
        l = sum(scalar(un(left_q), g) * 3**i for i,g in enumerate(Ts))
        r = sum((sum(d[j] * digits(right[j], e)[i] for j in range(m)) % 3) * 3**i
                 for i in range(e))
        value = sum(((a-b) % 3) * 3**i for i,(a,b) in enumerate(zip(digits(l,e),digits(r,e))))
        assert value == (db[x] if x < N0 else 0)
        if x == show:
            print('wire N', N0, 'padded', N, 'e', e, 'target', x)
            print('left query', left_q, 'response', l)
            print('right query', q, 'response', right)
            print('contract', r, 'decoded', value)
    padded = 2*len(q)+1+len(right)
    raw = 2*raw_width(m)+raw_width(e)+raw_width(m*e)
    print('all', N, 'indices passed, dense bits', raw, 'packed words', padded,
          'bits per word', raw_width(e), 'padded bits', padded*raw_width(e))


if __name__ == '__main__':
    for b in (1, 2, 3, 4):
        names, slots = layout(b)
        formal(names, slots)
        if b == 1:
            exhaustive(names, slots)
            wire(names, slots, 8, 1, 5)
        if b == 2:
            wire(names, slots, 57, 2, 13)

def pivot_tests(b):
    w = 3*b+1
    whole = (1 << w) - 1
    base = (1 << b) - 1
    a, b1, c = base, base << b, base << (2*b)

    def triple(a, b, c, coeff):
        assert not (a&b or b&c or c&a)
        j = whole ^ (a|b|c)
        assert j.bit_count() == 1
        v = a|j, b|j, c|j
        yield v, coeff
        for h in range(3):
            yield tuple(s ^ (j if i == h else 0) for i,s in enumerate(v)), coeff
            yield v, -coeff

    def path(start, end):
        diff = [1<<i for i in range(w) if start & ~end & (1<<i)]
        fill = [1<<i for i in range(w) if end & ~start & (1<<i)]
        for f, g in zip(diff, fill):
            nxt = start ^ f ^ g
            rest = [1<<i for i in range(w) if not ((nxt|start) & (1<<i))]
            r, s = sum(rest[:b]), sum(rest[b:])
            yield from triple(r,s,nxt,1)
            yield from triple(r,s,start,-1)
            start = nxt
        assert start == end

    ts = collected(list(triple(a,b1,c,1)) + list(path(b1,a)) + list(path(c,a)))
    z = Counter({((), whole): -1})
    for (i,j,k), num in ts:
        assert max(i.bit_count(), j.bit_count(), k.bit_count()) <= b+1
        z[((), i|j|k)] += num
        for u,v,t in ((i,j,k), (j,k,i), (k,i,j)):
            z[((u,), v|t)] += num
    assert not normalize(z)
    print('pivot degree', w, 'to', b+1, 'cubic terms', len(ts))


if __name__ == '__main__':
    for b in [1,2,3,10,100]:
        pivot_tests(b)
