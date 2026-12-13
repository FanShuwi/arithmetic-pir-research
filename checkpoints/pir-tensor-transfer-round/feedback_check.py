"""Small exact tests of marked affine completions. No approximated LP."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from functools import lru_cache

ALL = frozenset(range(16))
CPS = {1:F(1,2), 2:F(1,4), 3:F(1,4)}


def xor(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def pos(i, u):
    j, l = divmod(i, 2)
    return (l, j) if u else (j, l)


def bit(x, i):
    return (x >> i) & 1


def early(x):
    return bit(x, 0) * bit(x, 3)


def mul(Y, x, u):
    return tuple(
                 (Y[0]*bit(x, pos(l, u)[0]*2+pos(l,u)[1])) ^
                 (Y[1]*bit(x, pos(2+l,u)[0]*2+pos(2+l,u)[1]))
                 for l in range(2))


def offset(c, t):
    return (c*bit(t, 0), c*bit(t, 1))


def flags(s):
    return tuple(int(x == 0) for x in s)


def flip(R, j, c):
    return xor(R, (c, 0) if j == 0 else (0, c))


def flat(S):
    if not S:
        return True
    a = min(S)
    return all((a ^ b ^ c) in S for b, c in product(S, repeat=2))


def missing(S, i):
    # S a nonempty affine flat. e_i not in the equations iff both bits occur.
    return len({bit(x,i) for x in S}) == 2


VV = list(product(range(4), repeat=2))
BUCKETS = product(ALL,range(4),VV,CPS,range(4))
actual = Counter()
views = defaultdict(Counter)
seeds = 0
for x,i,Y,c,t in BUCKETS:
    u = early(x)
    j,l = pos(i,u)
    Z = mul(Y,x,u)
    R = flip(Y,j,c)
    d = xor(Z,offset(c,t))
    f = flags(xor(mul(R,x,u),d))
    assert (bit(t,l) ^ (1-f[l])) == bit(x,i)
    a,b = (u,R,d,f),(u,Y,Z)
    weight = CPS[c]/64
    views[0,x,i][a] += weight
    views[1,x,i][b] += weight
    actual[x,i,a,c,b,t] += weight
    seeds += 1
for s,x,i in product(range(2),ALL,range(4)):
    assert views[s,x,i] == views[s,x,0]
    assert sum(views[s,x,i].values()) == 1
print("honest paths",seeds,"per-view TV",0,"wrong",0)

counts = Counter()
W = F()
unweighted = F()
tot = F()
# Unscaled group weights in three-way mixture. For each true transcript
# and target their sum + the complementary affine dummy flats equals Gamma.
for u,R,d,f in product(range(2), VV, VV, product(range(2),repeat=2)):
    a = (u,R,d,f)
    S = frozenset(x for x in ALL if early(x) == u and
                  flags(xor(mul(R,x,u),d)) == f)
    if not S:
        continue
    counts['nonempty A fibres'] += 1
    rows = []
    mm = []
    for i in range(4):
        j,l = pos(i,u)
        probes = []
        mf = Counter()
        for c in CPS:
            # Independently compute the accepting support without using b.
            P = frozenset(x for x in ALL if
                          set(xor(mul(R,x,u),d)) <= {0,c})
            if not P:
                continue
            assert flat(P)
            Y = flip(R,j,c)
            totals = Counter()
            for t in range(4):
                Z = xor(d,offset(c,t))
                b = (u,Y,Z)
                H = frozenset(x for x in ALL if mul(Y,x,u)==Z)
                if not H:
                    continue
                assert flat(H)
                for x in H:
                    totals[x] += CPS[c]/64
                    mf[x] += CPS[c]/64
                for x in S & H:
                    assert actual[x,i,a,c,b,t] == CPS[c]/64
                    tot += CPS[c]/(64*64)
                probes.append((CPS[c],H,False))
            assert totals == Counter({x:CPS[c]/64 for x in P})
            counts['marked groups'] += 1
            # For this tiny check w=4 allows singleton fillers.
            for x in ALL-P:
                probes.append((CPS[c],frozenset([x]),True))
        # If P was empty the whole group has to be filled as well.
        mass = sum(w for w,H,_ in probes if 0 in H)
        assert all(sum(w for w,H,_ in probes if x in H)==mass for x in ALL)
        if mass < 1:
            probes.append((1-mass,ALL,True))
        rows.append(probes)
        mm.append(mf)
        W += F(len(S),64*64)
    assert all(mm[i]==mm[0] for i in range(4))
    if len({mm[0][x] for x in S}) > 1:
        counts['nonconstant likelihood even on S'] += 1
    for x in S:
        unweighted += mm[0][x]/16
    # Ordered exact tree. A node is identified by its new ambient flat.
    # At zero error a retained branch missing e_i drops at least one bit
    # after adding the bit. Check the equivalent powers-of-two count.
    if not any(mm[0][x] for x in S):
        continue
    @lru_cache(None)
    def visit(A):
        T = S & A
        scores = []
        for i in range(4):
            s = F()
            probs = F()
            probs0 = F()
            for wt,H,dummy in rows[i]:
                I = A & H
                p = wt*len(I & T)/len(T)
                probs += p
                probs0 += wt*len(I)/len(A)
                if p and not dummy and missing(I,i):
                    assert not missing(I & T,i)
                    s += p
            assert probs == probs0 == 1
            scores.append((s,i))
            counts['normalized tests'] += 1
        s,i = max(scores)
        if not s:
            return
        for wt,H,dummy in rows[i]:
            if not wt:
                continue
            I = A & H
            for y in range(2):
                L = frozenset(x for x in I if bit(x,i)==y)
                if L & S:
                    if not dummy and missing(I,i):
                        assert len(I)==2*len(L) and len(I&S)==len(L&S)
                    assert L != A
                    visit(L)
    visit(ALL)
assert tot == unweighted == 1 and W == 4
assert counts['nonconstant likelihood even on S'] > 0
print("unbinned completion W",W,"retained",tot,"counts",dict(sorted(counts.items())))

for k in [3,5,9]:
    one = (1 << k)-1
    words = range(1,one)
    for i in range(k):
        atoms = {z:frozenset([z,(1-bit(z,i))*one]) for z in words}
        cov = Counter(x for H in atoms.values() for x in H)
        assert all(cov[z]==1 for z in words)
        assert cov[0] == cov[one] == len(words)//2
        for z in words:
            U = atoms[z] | atoms[z ^ one]
            assert len(U)==4 and flat(U)
            assert bit(z,i)!=bit(next(iter(atoms[z]-{z})),i)
    print("k",k,"unmarked flats",2,"attained marked minimum",len(words)//2)
