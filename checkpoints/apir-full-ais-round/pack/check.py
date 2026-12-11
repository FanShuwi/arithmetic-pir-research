"""Exact subgroup query checks and radial Walsh support checks."""
from collections import Counter
from itertools import product
from math import comb


def encode(bits, p):
    name, g = 1, 2
    for b in bits:
        name = name * (g if b else 1) % p
        g = g*g % p
    return name


def decode(name, n, p):
    out, g = [], 2
    for j in range(n):
        bit = int(pow(name, 1 << (n-1-j), p) == p-1)
        out.append(bit)
        denom = g if bit else 1
        inv = (1-int(denom == 0)) * pow((denom+int(denom == 0)) % p, -1, p)
        name = name * inv % p
        g = g*g % p
    assert name == 1
    return tuple(out)


def subgroup(n, p):
    assert p != 2 and pow(2, 1 << (n-1), p) == p-1
    base = list(product(range(2), repeat=n))
    names = [encode(b,p) for b in base]
    assert len(set(names)) == 1 << n
    assert [decode(q,n,p) for q in names] == base
    for i in range(n):
        qr = []
        for b, q in zip(base,names):
            r = encode([x ^ int(j==i) for j,x in enumerate(b)],p)
            qr.append(r)
            by, bz = decode(q,n,p), decode(r,n,p)
            assert [((1-2*b[i])*(bz[j]-by[j])) % p for j in range(n)] == [int(i==j) for j in range(n)]
        assert Counter(qr) == Counter(names)
    print(f"N={n}, p={p}, wire lengths 1,1,1,1; {n*(1<<n)} complete honest edges")


def choose(n,k):
    return comb(n,k) if 0 <= k <= n else 0


def kraw(n,degree,h):
    return sum((-1)**a * choose(h,a) * choose(n-h,degree-a) for a in range(degree+1))


def radial(n,k,p):
    hvals = [(sum(kraw(n,i,d) for i in range(k+1))*pow(1<<n,-1,p))%p for d in range(n+1)]
    ranks = []
    for j in range((p-1).bit_length()):
        vals = [((v>>j)&1) for v in hvals]
        # For a fixed frequency of weight t, sum over sphere sizes d.
        eigs = [sum(v*kraw(n,d,t) for d,v in enumerate(vals)) for t in range(n+1)]
        rank = sum(comb(n,t) for t,l in enumerate(eigs) if l)
        same_parity_changes = any(vals[d] != vals[d+2] for d in range(n-1))
        if same_parity_changes:
            threshold = (n//2+1)//2
            assert any(eigs[t] for t in range(threshold,n-threshold+1))
            assert rank>=comb(n,threshold)
            for native_prime in (37, 53, 83, 139):
                if native_prime > n:
                    assert any(eigs[t] % native_prime for t in range(threshold,n-threshold+1))
        ranks.append(rank)
    assert max(ranks)>=comb(n,(n//2+1)//2)
    print(f"radius {k}, {n} bits, P={p}: canonical bit projection ranks {ranks}; tested exact over Q")


if __name__ == "__main__":
    for n,p in [(2,5),(3,17),(4,257),(5,65537),(6,641),(6,6700417)]:
        subgroup(n,p)
    for n,k,p in [(8,2,37),(12,3,53),(20,5,83),(32,6,139)]:
        radial(n,k,p)
