"""Exact small cases for the one-table criterion and profile probes."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt, prod

def one_table():
    # Three target bits. A fixed nonlinear term at all sites.
    A = range(8)
    def h(q, x):
        return ((q & x).bit_count() + (x == 7)) % 2
    masks = [[0]*8 for _ in A]
    for a in A:
        for i in range(3):
            q = a ^ (1<<i)
            for x in A:
                assert h(q,x)^h(a,x) == (x>>i)&1
            masks[a][q] = i+1
    # One triple of a helper, extra site, target has weight 1/8.
    for i in range(3):
        assert sorted(a ^ (1<<i) for a in A) == list(A)
    worst = 3
    for deletion in product(range(4), repeat=8):
        best = max(sum(k and k != deletion[q] for q,k in enumerate(row))
                   for row in masks)
        worst = min(worst, best)
    assert worst == 2
    print("nonlinear 3-bit dictionary: all", 4**8, "deletions, worst best =", worst)

    # Twelve singleton sites. With one helper pair it reveals {j,k}.
    # For target i use each ordered distinct pair with i at capacity
    # 1/(N(N-1)) and spread over q != i. At q=i take remaining pairs
    # in equal shares, total mass 1/N. The two deletion lists cover at cost 3.
    N = 12
    for i in range(N):
        left, right = Counter(), Counter()
        for j,k,q in product(range(N), repeat=3):
            if i not in (j,k,q) or j == k:
                continue
            w = (Q(1, N*(N-1)**2) if i in (j,k) and q != i else
                 Q(1, N*(N-1)*(N-2)) if i not in (j,k) and q == i else 0)
            left[j,k] += w
            right[q] += w
        assert max(left.values()) <= Q(1, N*(N-1))
        assert max(right.values()) <= Q(1, N)
        assert sum(right.values()) == Q(3,N)
    print("singleton dictionary: optimum total 3 of 12, all 12 without deletions, 2 after")

def shift_energy(v, t):
    return sum(a*a-a*v[(j-t) % len(v)] for j,a in enumerate(v))

def sum_mod(F, rows):
    return tuple(sum(F[b][x] for b in rows)%5 for x in range(8))

def probe():
    # Four arbitrary row maps to Z/5. Different sites use different
    # partitions of the same 8-point alphabet, each hiding bit zero.
    M, X = range(4), range(8)
    def bit(x, j): return (x >> j)&1
    F = [tuple((a*bit(x,0)+b*bit(x,1)*bit(x,2)+c*bit(x,2)) % 5 for x in X)
         for a,b,c in ((1,1,0),(2,1,0),(3,2,0),(1,0,1))]
    options = [lambda x:bit(x,1), lambda x:bit(x,2),
               lambda x:bit(x,1)^bit(x,2), lambda x:bit(x,1)*bit(x,2)]
    # Each selector string gives a sum of FUNCTIONS, before evaluating
    # either x or x'. Store posterior second moments for each active bit.
    support = {sum_mod(F, [j for j in M if (z>>j)&1]) for z in range(16)}
    print("whole function subset sums", len(support), "of 16")
    masks = {}
    for mask in range(1,16):
        active = [b for b in M if mask>>b&1]
        table = {z:sum_mod(F, [b for b in active if z>>b&1])
                 for z in range(16) if z&mask == z}
        cnt = Counter(table.values())
        for a in active:
            acc = Counter()
            for z, value in table.items():
                acc[value] += 1-2*bit(z,a)
            bound = sum(Q(v*v,cnt[k]) for k,v in acc.items())/len(table)
            masks[mask,a] = table, bound

    trials = 0
    cache = set()
    for a,phi in enumerate(options):
        groups = [[x for x in X if phi(x)==c] for c in (0,1)]
        assert all(sum(1-2*bit(x,0) for x in group)==0 for group in groups)
        counts = Counter()
        for z in product(X,repeat=4):
            counts[tuple(map(phi,z)),sum(f[x] for f,x in zip(F,z))%5] += 1-2*bit(z[a],0)
        gain = Q(sum(map(abs,counts.values())),8**4)
        assert gain > 0
        own_lower = others_upper = mass = Q(0)
        others = [b for b in M if b!=a]
        for g in product(groups,repeat=3):
            cnt = Counter(sum(F[b][x] for b,x in zip(others,word))%5
                          for word in product(*g))
            size = prod(map(len,g))
            assert size == sum(cnt.values())
            # Certified outer bounds on the Hellinger deficits of true P.
            scale = 10**10
            ups = [1-Q(sum(isqrt(scale**2*cnt[i]*cnt[(i-t)%5])
                           for i in range(5)),scale*size) for t in range(5)]
            # For the operator identity use an explicit integer vector.
            v = [isqrt(scale**2*cnt[i]) for i in range(5)]
            norm2 = sum(u*u for u in v)
            for group in groups:
                for x,y in product(group,repeat=2):
                    weight = Q(size, 8**4*len(group))
                    mass += weight
                    shifts = tuple((f[x]-f[y])%5 for f in F)
                    own_lower += weight*(ups[shifts[a]]-Q(5,scale*size))
                    others_upper += weight*sum(ups[shifts[b]] for b in others)
                    key = (a,tuple(v),shifts)
                    if key in cache:
                        continue
                    cache.add(key)
                    E = [shift_energy(v,k) for k in shifts]
                    for (mask,j),(table,post) in masks.items():
                        if j!=a:
                            continue
                        total = [0]*5
                        for z,name in table.items():
                            delta = name[x]-name[y]
                            for r in range(5):
                                total[r] += (1-2*bit(z,a))*v[(r-delta)%5]
                        A = Q(sum(s*s for s in total), norm2*len(table)**2)
                        assert A <= post
                        assert 2*A*norm2 >= E[a]-sum(E[b] for b in others if mask>>b&1)
                        trials += 1
        assert mass==1 and 8*own_lower>=gain**2
        assert others_upper < Q(8,5) # < ln(5) by atanh series
        print("row",a,"gain",gain,"shift lower per 10000",int(own_lower*10000),
              "other shift upper per 10000",int(others_upper*10000)+1)
    assert 2*sum(Q(2,3)**(2*k+1)/(2*k+1) for k in range(6)) > Q(8,5)
    print("exact operator probes",trials)
    # Incorrect shortcut in groups of exponent above two.
    v = [3,2,1,1,2]
    assert shift_energy(v,2) > 2*shift_energy(v,1)
    print("squared shift triangle fails in Z/5:",shift_energy(v,2),"> 2 *",shift_energy(v,1))

one_table()
probe()
