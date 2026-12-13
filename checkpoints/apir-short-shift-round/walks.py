"""Finite checks for WALKS, exact counting except for printed entropies."""
from collections import Counter, defaultdict
from itertools import product
from math import log2, prod
from fractions import Fraction as F


def tensor(blocks, vector):
    u = 1
    for b, x in zip(blocks, vector):
        v = 0
        while u:
            j = (u & -u).bit_length() - 1
            v ^= x << (b * j)
            u &= u - 1
        u = v
    return u


def labels(blocks):
    return [tensor(blocks, x) for x in product(*(range(1 << b) for b in blocks))]


def subspaces(blocks, m):
    a = labels(blocks)
    width = prod(blocks)
    limit = prod(b - m + 1 for b in blocks)
    level = {1}
    count = 0
    best = []
    for dim in range(limit):
        nxt = set()
        peak = 0
        for w in level:
            count += 1
            hits = sum(w >> v & 1 for v in a)
            assert (hits << m) <= len(a) * len(blocks)
            peak = max(peak, hits)
            if dim + 1 == limit:
                continue
            basis = [z for z in range(1 << width) if w >> z & 1]
            assert len(basis) == 1 << dim
            for z in range(1 << width):
                if w >> z & 1:
                    continue
                nxt.add(w | sum(1 << (z ^ y) for y in basis))
        best.append(peak)
        level = nxt
    print('subspaces', blocks, 'm', m, 'count', count, 'best', best, 'labels', len(a))


def hadamard(z):
    d = 1
    while d < len(z):
        for j in range(0, len(z), 2 * d):
            for l in range(j, j + d):
                z[l], z[l+d] = z[l] + z[l+d], z[l] - z[l+d]
        d *= 2


def sums(blocks):
    a = labels(blocks)
    m = blocks[-1]
    k = len(blocks)
    limit = prod(b - m + 1 for b in blocks[:-1])
    z = [0] * (1 << prod(blocks))
    for v in a:
        z[v] += 1
    hadamard(z)
    assert min(z) >= 0
    # Nonnegative Fourier coefficients put a largest convolution value at zero.
    for t in range(1, limit + 1):
        peak = F(sum(y ** t for y in z), len(z))
        if len(z) <= 4096:
            q = [y ** t for y in z]
            hadamard(q)
            assert min(q) >= 0 and max(q) == q[0] and sum(q) == len(z) * len(a)**t
            assert all(y % len(z) == 0 for y in q)
        assert peak.denominator == 1
        prob = peak / len(a)**t
        assert prob <= F(k, 1 << m)**t
        print('blocks', blocks, 't', t, 'max_fraction', prob,
              'sum_bits', round(-log2(prob), 5))


def entropy(law):
    return -sum(p*log2(p) for p in law.values() if p)


def tv(a, b):
    return sum(abs(a[v] - b[v]) for v in a.keys() | b.keys()) / 2


def graph():
    # Omit one bit, have the left value depend on the label, and add both
    # TV and correctness defects. All probabilities here are rational.
    direction = labels((2, 2))
    joint = Counter()
    for x, d in enumerate(direction):
        for y in range(8):
            for slot in range(16):
                l = x % 8 if slot == 0 else y
                r = l ^ (d >> 1) ^ (slot == 1)
                joint[x,l,r] += F(1, 16*8*16)
    assert sum(joint.values()) == 1
    marg = [Counter(), Counter()]
    cond = [[Counter() for x in direction] for i in range(2)]
    for (x,l,r), p in joint.items():
        for i,q in enumerate((l,r)):
            marg[i][q] += p
            cond[i][x][q] += p*16
    etas = [max(tv(y,z) for y in a for z in a) for a in cond]
    err = F()
    edges = Counter()
    for (x,l,r), p in joint.items():
        b = (l*2 + (direction[x]&1), r*2)
        if b[0] ^ b[1] != direction[x]:
            err += p
            continue
        for i,q in enumerate((l,r)):
            p *= min(1, marg[i][q]/cond[i][x][q])
        edges[x,b[0],b[1]] += p
    mass = sum(edges.values())
    rho = 1-err-sum(etas)
    assert 0 < rho <= mass
    for key in edges:
        edges[key] /= mass
    print('graph TV', *etas, 'error', err, 'rho', rho, 'retained', mass)
    adj = [defaultdict(Counter),defaultdict(Counter)]
    laws = [Counter(),Counter()]
    for (x,a,b), p in edges.items():
        for i,v,u in [(0,a,b),(1,b,a)]:
            adj[i][v][x,u] += p
            laws[i][v] += p
    for side in range(2):
        ch = 0.
        for v, law in adj[side].items():
            xs = Counter()
            for (x,u), p in law.items():
                law[x,u] = p / laws[side][v]
                xs[x] += law[x,u]
            ch += laws[side][v] * entropy(xs)
        rhs = 4 - (side == 0) + log2(rho)
        assert ch >= rhs - 1e-10
        print('side', side, 'conditional_bits', round(ch,6), 'lower', round(rhs,6))
    # Three-step path, checking edge marginals and every pair of endpoints.
    state = Counter({(v,v,0): p for v,p in laws[0].items()})
    for j in range(3):
        new = Counter()
        law = Counter()
        for (start,v,s), p in state.items():
            for (x,u), q in adj[j%2][v].items():
                new[start,u,s^direction[x]] += p*q
                law[u] += p*q
        assert law == laws[(j+1)%2]
        assert all(v^u == s for v,u,s in new)
        print('step', j+1, 'endpoint_pairs', len(new), 'mass', sum(new.values()))
        state = new


if __name__ == '__main__':
    subspaces((3,2), 1)
    subspaces((4,2), 2)
    for blocks in [(3,2), (2,3,2), (3,3,2), (6,3), (5,4)]:
        sums(blocks)
    graph()
