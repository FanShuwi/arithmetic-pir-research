"""Exact small transcripts for POSTERIOR.md and COLLISION.md."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import log, log2


def bit(a, d):
    return (a & d).bit_count() & 1


def span(vectors):
    s = {0}
    for h in vectors:
        if h not in s:
            s.update([x ^ h for x in s])
    return frozenset(s)


def h2(p):
    return sum(-t*log2(t) for t in (p, 1-p) if t)


def nonlinear_tree(n=5, steps=4):
    # A receives r, B receives r+e_i, both answer parity plus d_0 d_1.
    # B's hidden parity tree can start with either bit of the product.
    universe = frozenset(range(1 << n))
    single = [1 << i for i in range(n)]

    def ans(r, d):
        return bit(r, d) ^ int(d & 3 == 3)

    def decision(s, d, first):
        rows = [s, first]
        if bit(first, d):
            rows.append(first ^ 3)
        return tuple((h, bit(h, d)) for h in rows)

    def children(i, r, T, P, R):
        s = r ^ single[i]
        choices = defaultdict(set)
        full = defaultdict(set)
        for d in P:
            for first in (1, 2):
                path = (first, decision(s, d, first))
                full[path].add(d)
                if d in T:
                    choices[path].add(d)
                    assert ans(r, d) ^ ans(s, d) == bit(single[i], d)
        assert sum(map(len, full.values())) == 2*len(P)
        assert sum(map(len, choices.values())) == 2*len(T)
        loss, kl, final, miss = 0., 0., [], Q(0)
        for path, tt in choices.items():
            pp = full[path]
            q, q0 = Q(len(tt), 2*len(T)), Q(len(pp), 2*len(P))
            kl += q*log2(q/q0)
            rr = span(tuple(R) + tuple(h for h, _ in path[1]))
            missing = single[i] not in rr
            miss += q*missing
            assert len(rr)*len(pp) == 1 << n
            assert len({bit(single[i], d) for d in tt}) == 1
            for z in (0, 1):
                ttt = frozenset(d for d in tt if bit(single[i], d) == z)
                ppp = frozenset(d for d in pp if bit(single[i], d) == z)
                if ttt:
                    qq = q*Q(len(ttt), len(tt))
                    loss += qq*log2(Q(len(P)*len(ttt), len(T)*len(ppp)))
                    final.append((qq, ttt, ppp, span(tuple(rr)+(single[i],))))
        assert kl >= -1e-10
        assert abs(loss - kl - float(miss)) < 1e-9
        assert loss+1e-10 >= float(miss**2)/(2*log(2))
        return miss, final

    totals = [[Q(0)]*n for _ in range(steps)]
    nodes = 0
    initial = 0.
    for r, y in product(universe, (0, 1)):
        S = frozenset(d for d in universe if ans(r, d) == y)
        if not S:
            continue
        prior = Q(len(S), len(universe)**2)
        initial += prior*log2(Q(len(universe), len(S)))
        states = {(S, universe, frozenset({0})): Q(1)}
        budget = Q(0)
        for step in range(steps):
            nxt = Counter()
            for (T, P, R), w in states.items():
                nodes += 1
                experiments = [children(i, r, T, P, R) for i in range(n)]
                for i, (miss, _) in enumerate(experiments):
                    totals[step][i] += prior*w*miss
                best = max(range(n), key=lambda i: experiments[i][0])
                gain, trial = experiments[best]
                budget += w*gain**2
                for prob, t, p, rr in trial:
                    nxt[t, p, rr] += w*prob
            assert sum(nxt.values()) == 1
            states = nxt
        assert budget <= 2*log(2)*log2(Q(len(universe), len(S)))+1e-9
    assert initial <= 1+1e-10
    m = max(sum(row[i] for row in totals)/steps for i in range(n))
    print("tree: n,steps,nodes,max averaged miss", n, steps, nodes, m)
    print("per-step per-index miss", [[str(x) for x in row] for row in totals])
    for i in range(1, 100):
        p = Q(i, 100)
        assert 1-h2(p)+1e-10 >= (1-2*p)**2/(2*log(2))


def failed_normalization(k):
    m, all1 = 1 << (k-2), (1 << k)-1
    probs = []
    for j in range(k):
        tests = []
        for z in range(1, all1):
            c = 0 if bit(1 << j, z) else all1
            t = z ^ c
            M = span(r for r in range(1 << k) if not bit(t, r))
            assert len(M) == 1 << (k-1) and (1 << j) not in M
            cut = {d for d in range(1 << k) if all(not bit(r, d ^ z) for r in M)}
            assert cut == {c, z}
            tests.append(cut)
        freq = [Q(sum(d in S for S in tests), len(tests)) for d in range(1 << k)]
        assert all(f == Q(1, all1-1) for f in freq[1:-1])
        assert freq[0] == freq[-1] == Q(1, 2)
        probs.append(freq)
    density = Q(all1-1, all1+1)**m
    assert density >= Q(1, 2)
    print("postselection: k,blocks,freq on S,outside", k, m, probs[0][1], probs[0][0])


def feedback(k, h=2, m=2):
    def apply(Y, D):
        return tuple(sum(bit(y << (h*l), D) << p for p, y in enumerate(Y))
                     for l in range(m))

    # Matrix X is packed column first, the k-dimensional Y values as words.
    idx = range(h*m)
    joint = [defaultdict(Counter) for _ in idx]
    views = []
    cases = 0
    for D in range(1 << (h*m)):
        reference = None
        for i in idx:
            a_view, b_view = Counter(), Counter()
            j, l = i % h, i//h
            for Y in product(range(1 << h), repeat=k):
                Z = apply(Y, D)
                M = span(y << (h*b) for y in Y for b in range(m))
                for c, t in product(range(1, 1 << k), range(1 << m)):
                    R = tuple(y ^ ((c >> p & 1) << j) for p, y in enumerate(Y))
                    d = tuple(y ^ (c if t >> b & 1 else 0) for b, y in enumerate(Z))
                    W = tuple(x ^ y for x, y in zip(apply(R, D), d))
                    flags = tuple(int(x == 0) for x in W)
                    assert (1 ^ flags[l] ^ (t >> l & 1)) == bit(1 << i, D)
                    a, b = (R, d, flags), (Y, Z)
                    a_view[a] += 1
                    b_view[b] += 1
                    if not flags[l]:
                        assert W[l] == c
                        for p, r in enumerate(R):
                            assert ((r << (h*l)) ^ ((c >> p & 1) << i)) in M
                    joint[i][a][D, M, W[l]] += 1
                    cases += 1
            if reference is None:
                reference = a_view, b_view
            assert reference == (a_view, b_view)
        views.append(reference[0])

    pair, spec, events = Q(0), Q(0), Q(0)
    for i in idx:
        for a, table in joint[i].items():
            posterior = [z[a] for z in views]
            size = sum(posterior)
            assert size == sum(table.values())
            # Use a larger threshold than the proof requires in this example.
            R = span(x for x in range(1 << (h*m))
                     if 4*abs(sum(v*(-1)**bit(x, D)
                                  for D, v in enumerate(posterior))) >= size)
            for (D, M, c), f in table.items():
                if not c:
                    continue
                events += f
                if (1 << i) in span(tuple(R) + tuple(M)):
                    spec += f
                for (_, L, e), g in table.items():
                    if e and e != c:
                        assert (1 << i) in span(tuple(L) + tuple(M))
                        pair += Q(f*g, size)
    assert events == cases//2
    print("feedback: k,cases,event,spectrum success on event,pair witness",
          k, cases, events/cases, spec/cases, pair/cases)


if __name__ == "__main__":
    nonlinear_tree()
    for k in range(3, 8):
        failed_normalization(k)
    for k in (1, 2, 3):
        feedback(k)
