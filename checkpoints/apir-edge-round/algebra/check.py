"""Exact private replay of the count-query star theorem and interpolation.

Python 3, standard library; the test covers one eight-bit table dictionary.
"""
from itertools import combinations, product
from math import ceil, log

n = 8
N = 1 << n
s = 2
names = sorted({0, *(1 << j for j in range(n)), *(3 << j for j in range(0, n, 2))})
def subsets(mask):
    v = mask
    while True:
        yield v
        if not v:
            return
        v = (v - 1) & mask
def indicators(i, u):
    return [int(i & u == key) for key in keys[u]]
keys = {u: list(subsets(u)) for u in names}
blocks = {u: {key:j for j,key in enumerate(keys[u])} for u in names}
covers = [[] for _ in range(N)]
for x in range(1, N):
    covers[x] = min(([u] + covers[x & ~u] for u in names if x & u), key=len)
D = [x for x in range(N) if len(covers[x]) <= s]
assert set(D) == {r for C in combinations(names, s) for r in subsets(C[0] | C[1])}
zeta = [[int(B & ~i == 0) for B in D] for i in D]
for p in (2, 3, 7):
    m = [row[:] for row in zeta]
    for j in range(len(D)):
        assert m[j][j] == 1
        for i in range(j+1, len(D)):
            c = m[i][j]
            m[i] = [(x-c*y) % p for x,y in zip(m[i], m[j])]
    assert m == [[int(i == j) for j in range(len(D))] for i in range(len(D))]
data = [((27*i**3+111*i+3) % 197) - 93 for i in range(N)]
b = [((i*i//17+i.bit_count()) % 2) for i in range(N)]
q0 = {u:[sum(b[i] for i in range(N) if i & u == x) for x in keys[u]] for u in names}
star = []
for i in range(N):
    sign = 1 - 2*b[i]
    bp = b[:]
    bp[i] ^= 1
    q1 = {u:[sum(bp[z] for z in range(N) if z & u == x) for x in keys[u]] for u in names}
    delta = {u:[sign*(v-w) for v,w in zip(q1[u],q0[u])] for u in names}
    assert all(delta[u] == indicators(i,u) for u in names)
    star.append(delta)
uncovered = set(range(N))
translates = []
owner = {}
while uncovered:
    t = max(range(N),key=lambda t:sum((t^B) in uncovered for B in D))
    translates.append(t)
    hits = uncovered & {t^B for B in D}
    assert hits
    owner.update({i:t for i in hits})
    uncovered -= hits
assert len(translates) <= ceil((N / len(D))*(log(N)+1))
checks = 0
for t in translates:
    coeff = {B:sum((-1)**((B^S).bit_count())*data[t^S] for S in subsets(B)) for B in D}
    for i in range(N):
        if owner[i] != t:
            continue
        val = 0
        for B,c in coeff.items():
            term = 1
            left = B
            for u in covers[B]:
                piece = left & u
                term *= sum(star[i][u][a] for key,a in blocks[u].items() if (key^t) & piece == piece)
                left &= ~u
            assert left == 0 and term == int(B & ~(i^t) == 0)
            val += c*term
        assert val == data[i]
        for p in (2,3,7):
            assert val % p == data[i] % p
        checks += 1
print("n, labels, whole tables, interactions =", n, N, len(names), s)
print("integer-coordinate dictionary size =", sum(map(len,keys.values())))
print("d_s =", len(D), "monomials by degree =", [sum(B.bit_count()==j for B in D) for j in range(n+1)])
print("ranks mod 2,3,7 =", [len(D)]*3)
print("honest star centers checked = 1, orientation counts =", [b.count(0),b.count(1)])
print("greedy translates =", len(translates), translates)
print("exact integer recoveries =", checks, "; each also compared mod 2,3,7")
