"""Finite checks for WITNESS.md and DEFECT.md, Python 3 standard library."""
from collections import Counter
from itertools import product, combinations
from fractions import Fraction as Q


def largest_star(rows):
    # A negative value means certified rejection. All other values are witnesses.
    n = len(rows[0])
    for k in range(n, -1, -1):
        for I in combinations(range(n), k):
            projected = {tuple(y[i] for i in I) for y in rows}
            for x in sorted(projected):
                if -1 not in x and all(x[:j]+(-1,)+x[j+1:] in projected for j in range(k)):
                    return I, x


def stars():
    n = 3
    X = list(product([0, 1], repeat=n))
    hist = Counter()
    for pat in product(range(2), repeat=n*(1 << (n-1))):
        W = iter(pat)
        rows = [tuple(-1 if val else next(W) for val in x) for x in X]
        I, center = largest_star(rows)
        hist[len(I)] += 1
    assert sum(hist.values()) == 4096
    print("all three-bit choices of binary witnesses, max-star-size histogram", sorted(hist.items()))
    for n, width in [(5, 1), (6, 2), (7, 3)]:
        rows = []
        for x in product(range(2), repeat=n):
            # Include the known zero, an equivalent label of at most width bits.
            def lab(i):
                a = i//(width+1)*(width+1)
                return sum(x[j] << (j-a) for j in range(a, min(n, a+width+1)))
            rows.append(tuple(-1 if x[i] else lab(i) for i in range(n)))
        I, center = largest_star(rows)
        assert len(I) == (n+width)//(width+1)
        print("block witnesses", n, width, "largest", len(I), "example", I)


def parity(v):
    return v.bit_count() & 1


def rank(rows):
    piv = {}
    for v in rows:
        while v:
            k = v.bit_length()
            if k not in piv:
                piv[k] = v
                break
            v ^= piv[k]
    return len(piv)


def matvec(rows, v):
    return sum(parity(r & v) << k for k, r in enumerate(rows))


def xor(a, b):
    return tuple(x ^ y for x,y in zip(a, b))


def experiment(d, r, s, full_prior):
    b = r+s-1
    m = d+r+s
    N = d*r*s
    targets = list(product(range(d), range(r), range(s)))
    def direction(a, i, j):
        return 1 << a | 1 << (d+i) | 1 << (d+r+j)
    def F(X, q):
        mat = [0]*b
        for a in range(d):
            if q >> a & 1:
                for i in range(r):
                    mat[i] ^= X >> ((a*r+i)*s) & ((1 << s)-1)
        for i in range(r):
            if q >> (d+i) & 1:
                for k, l in enumerate(z for z in range(r) if z != i):
                    mat[l] ^= 1 << (s+k)
        for j in range(s):
            if q >> (d+r+j) & 1:
                for k, l in enumerate(z for z in range(s) if z != j):
                    mat[r+k] ^= 1 << l
        return tuple(mat)
    names = list(range(1 << m))
    for a,i,j in targets:
        v = direction(a,i,j)
        assert sorted(q^v for q in names) == names
    # For the small case, tally both complete reply values and all client coins.
    obs = Counter()
    beta_tables = [set() for t in targets]
    trials = 0
    for X in range(1 << N):
        table = [F(X,q) for q in names] if full_prior else None
        for t,(a,i,j) in enumerate(targets):
            v = direction(a,i,j)
            truth = X >> t & 1
            M = F(X, v)
            assert rank(M) == b-1+truth
            if not truth:
                beta = 1 << i
                for k, l in enumerate(z for z in range(s) if z != j):
                    beta |= ((X >> ((a*r+i)*s+l)) & 1) << (r+k)
                assert all(not parity(matvec(M, 1 << l) & beta) for l in range(b))
                beta_tables[t].add(beta)
            if not full_prior:
                continue
            for q in names:
                assert xor(table[q], table[q ^ v]) == M
                for y in range(1 << b):
                    l, h = matvec(table[q],y), matvec(table[q ^ v],y)
                    assert l ^ h == matvec(M,y)
                    obs[(t,q,y,l,h),truth] += 1
                    trials += 1
    assert all(len(betas) == 1 << (s-1) for betas in beta_tables)
    print("matrices d,r,s =", (d,r,s), "all X,target ranks", N*(1 << N),
          "distinct normals per target", 1 << (s-1),
          "full-matrix cost", (m,m,b*b,b*b))
    if full_prior:
        best = sum(max(obs[view, 0], obs[view, 1]) for view in {v for v, _ in obs})
        succ = Q(best, trials)
        assert succ == Q(1,2) + Q(1,1 << (s+1))
        print("all one-pair transcripts with multiplicities", trials, "Bayes success", succ)


def d8():
    # (a,b) represents rotation^a reflection^b.
    G = list(product(range(4),range(2)))
    def mul(x,y):
        return ((x[0]+(-1)**x[1]*y[0]) % 4, x[1]^y[1])
    def inv(x):
        return ((-(-1)**x[1]*x[0]) % 4, x[1])
    e, c, s, r = (0,0), (2,0), (0,1), (1,0)
    assert mul(r,s) != mul(s,r)
    tests = list(product([c,s], [1,2]))
    V = []
    for z, beta in tests:
        H = {e, s if z == c else c}
        U = {g: beta*int(g in H) for g in G}
        def test(T, v, a):
            return tuple(parity(a & (T[g]^T[mul(g,v)])) for g in G)
        assert len(set(test(U,z,beta))) == 2
        assert all(not any(test(U,v,a)) for v,a in tests if (v,a) != (z,beta))
        for mask in range(1, 1 << len(G)):
            W = dict.fromkeys(G,0)
            for k,a in enumerate(G):
                if mask >> k & 1:
                    for g in G:
                        W[g] ^= U[mul(inv(a),g)]
            if all(test(W,z,beta)):
                assert all(not any(test(W,v,a)) for v,a in tests if (v,a) != (z,beta))
                V.append(W)
                break
    assert len(V) == len(tests)
    count = 0
    for Z in range(1 << len(V)):
        T = dict.fromkeys(G,0)
        for j,W in enumerate(V):
            if Z >> j & 1:
                for g in G:
                    T[g] ^= W[g]
        for j,(v,beta) in enumerate(tests):
            assert test(T,v,beta) == ((Z >> j & 1),)*len(G)
            count += len(G)
    print("D8 extracted exact linear code, messages", 1 << len(V),
          "tests", len(tests), "all decodes", count)


if __name__ == "__main__":
    stars()
    experiment(2,2,2,True)
    experiment(1,2,3,True)
    experiment(2,2,3,False)
    d8()
