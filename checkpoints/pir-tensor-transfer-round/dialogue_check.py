"""Exact interleaved test of DIALOGUE. Python >=3.9, standard library.
A and B screens are hypothetical full local transcripts. Consistency is
tested separately at each of the three participants. No quantum simulator.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from functools import cache
from hashlib import sha256

N = 3
Q = 1 << N
U = [N+1, N+2]
V = [3, 2]
h = F(1, 8)
dyads = [F(1, 1 << j) for j in range(12)]


def parity(x):
    return bin(x).count('1') & 1


def pu(d, X):
    # Depends only on the common parity of d = e XOR e_i and the database
    return F(1, 3 if parity(d) == (X & 1) else 5)


def pw(u, X):
    return F(1 + 2*(u ^ parity(X)), 4)


def joint(i, X):
    raw, left, right = Counter(), Counter(), Counter()
    for d, r, s in product(range(Q), range(15), range(4)):
        l = parity(X)
        u = int(r < 15*pu(d, X))
        e = d ^ (1 << i)
        y = parity(e & X)
        w = int(s < 4*pw(u, X)) if l == parity(X) else (e & 1)
        x = parity(d & X)
        a = (d,l,u,w,x)
        b = (e,l,u,w,y)
        raw[a,b] += F(1,Q*60)
        left[a,r] += 1
        right[b,s] += 1
        assert (x ^ y) == ((X >> i) & 1)
    return raw, (left,right)


hist = list(product(range(Q),range(2),range(2),range(2),range(2)))


def replay(a, X, side):
    d,l,u,w,x = a
    if parity(d & X) != x:
        return F(0)
    if side == 0:
        if l != parity(X):
            return F(0)
        p = pu(d,X)
        return p if u else 1-p
    if l != parity(X):
        return F(w == (d & 1))
    p = pw(u,X)
    return p if w else 1-p


def client(a, i):
    d,l,u,w,x = a
    for y in range(2):
        b = (d ^ (1 << i),l,u,w,y)
        yield b, F(1,Q), (1-2*(x ^ y))


def upward(t):
    return min(x for x in dyads if x >= t)


def bins(bound):
    return [x for x in dyads if x >= bound]


def main():
    tests = Counter()
    digest = sha256()
    variations = Counter()
    worst = F()
    for X in range(Q):
        t = [{a:replay(a,X,k) for a in hist} for k in range(2)]
        m = [[{a:sum(r*t[1-k][b] for b,r,z in client(a,i))
              for a in hist} for i in range(N)] for k in range(2)]
        mu = [{a:sum(m[k][i][a] for i in range(N))/N for a in hist}
              for k in range(2)]
        for k in range(2):
            assert sum(t[k].values()) == 2**U[k]
            for i in range(N):
                assert sum(m[k][i].values()) == 2**V[k]
            for a in hist:
                if len({m[k][i][a] for i in range(N)}) > 1:
                    assert t[k][a] == 0
                    variations[k] += 1
        tbin = [bins(h/2**V[k]) for k in range(2)]
        labels = [{a:(upward(t[k][a]),upward(mu[k][a])) for a in hist
                   if t[k][a] >= h/2**V[k] and mu[k][a] >= h/2**U[k]}
                  for k in range(2)]
        norms = [sum(t[k][a]**2*mstar/(4*tstar)
                     for a,(tstar,mstar) in labels[k].items()) for k in range(2)]
        assert sum(norms) <= 1
        views = []
        for i in range(N):
            target = 1-2*((X >> i)&1)
            raw, view = joint(i, X)
            views.append(view)
            tests['physical seeds'] += Q*60
            for a,b in product(hist,repeat=2):
                r = sum(z for c,z,_ in client(a,i) if b == c)
                assert t[0][a]*t[1][b]*r == raw[a,b]
                tests['path probabilities'] += 1
            for k in range(2):
                for a in hist:
                    assert t[k][a]*mu[k][a] == sum(z for pair,z in raw.items()
                                                    if pair[k]==a)
                assert sum(t[k][a]*sum(r for b,r,z in client(a,i))/2**V[1-k]
                           for a in hist) == 1
            # Classical clipped statistic with exact rather than rounded ratios.
            # Test arbitrary small truncations, also a heavy-atom cutoff.
            for cap in (3, 9, 24, 120):
                mug = [{a:t[k][a]*mu[k][a] for a in hist} for k in range(2)]
                total, moment = F(), F()
                cond = [Counter(),Counter()]
                for a,b in raw:
                    if mug[0][a]<F(1,cap) and mug[1][b]<F(1,cap):
                        continue
                    weight = F(1,Q)/(mu[0][a]*mu[1][b])
                    assert weight<=cap
                    score = weight*(1-2*(a[4]^b[4]))
                    total += mug[0][a]*mug[1][b]*score
                    moment += mug[0][a]*mug[1][b]*score**2
                    cond[0][a] += mug[1][b]*score
                    cond[1][b] += mug[0][a]*score
                assert moment<=cap
                assert all(abs(v)<=1 for row in cond for v in row.values())
                assert total == target*sum(val for (a,b),val in raw.items()
                                           if max(mug[0][a],mug[1][b])>=F(1,cap))
                tests['classical caps'] += 1
            # The square roots in (12)-(13) cancel in the mean. Squared
            # entries below are exact rationals even on unused row indices.
            for D in (4,8,16,32):
                means = [F(),F()]
                sums = [F(),F()]
                outside = F()
                for k in range(2):
                    for a in hist:
                        q = sum(r for b,r,z in client(a,i))/2**V[1-k]
                        for tt in tbin[k]:
                            incoming = sum(r*t[1-k][b]*z
                                for b,r,z in client(a,i)
                                if b in labels[1-k]
                                and 2**sum(V)*tt*labels[1-k][b][0] <= D
                                and labels[1-k][b][1]>=h/2**U[1-k])
                            if not incoming:
                                continue
                            for mm in bins(max(h*q,h/2**U[k])):
                                term = tt*incoming**2/mm
                                sums[k] += term
                                if labels[k].get(a) == (tt,mm):
                                    means[k] += incoming*t[k][a]/2
                                else:
                                    outside += term
                                tests['nonzero output entries'] += 1
                kept = sum(val for (a,b),val in raw.items()
                           if a in labels[0] and b in labels[1] and
                           2**sum(V)*labels[0][a][0]*labels[1][b][0]<=D)
                assert sum(means) == target*kept
                assert sum(sums) <= 8*D/h
                assert sum(means)**2 <= sum(sums)
                assert all(z<=4*D/h for z in sums)
                if D==32:
                    assert kept == 1
                    assert sum(sums)>outside>0
                if sum(sums):
                    worst = max(worst,outside/sum(sums))
                digest.update(str((X,i,D,means,sums,outside)).encode('ascii'))
                tests['observables'] += 1
        assert views.count(views[0]) == N
    print(dict(tests))
    print("full views per tape agree, correct outputs, all databases and targets")
    print("target-dependent counterfactual masses by role", (variations[0],variations[1]))
    print("max fraction of squared norm outside occupied labels",worst)
    print("moment checksum",digest.hexdigest())


if __name__=='__main__':
    main()
