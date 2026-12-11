"""Exact cubic test of polynomial-share fingerprints; Python standard library."""
from collections import Counter, defaultdict
from itertools import combinations, product
from math import prod


def directional(B, q, i):
    return sum(prod(q[b] for b in B if b != a) for a in B if a in i)


def ordinary_check(r, p):
    labels = tuple(combinations(range(r), 3))
    observations = 0
    for i in labels:
        second_sites = set()
        for q in product(range(p), repeat=r):
            y = tuple((a + (j in i)) % p for j, a in enumerate(q))
            second_sites.add(y)
            for B in labels:
                f0, f1 = (prod(s[b] for b in B) for s in (q, y))
                dl, dr = (directional(B, s, i) for s in (q, y))
                assert (dl + dr - 2*(f1-f0) - int(i == B)) % p == 0
                observations += 1
        assert len(second_sites) == p**r
    print(f"F_{p}, r={r}: {observations} honest unit-column identities; each full right marginal uniform")


def lifted(B, q, target):
    coeff = Counter()
    for a in B:
        if a in target:
            b,c = sorted(set(B) - {a})
            coeff[()] += q[b]*q[c]
            coeff[b,] += q[c]
            coeff[c,] += q[b]
            coeff[b,c] += 1
    return tuple(sorted(t for t,v in coeff.items() if v%2))


def signature_check(r):
    labels = tuple(combinations(range(r), 3))
    families = defaultdict(set)
    fibers = defaultdict(Counter)
    for ix, i in enumerate(labels):
        for q in product(range(2), repeat=r):
            y = tuple(a^(j in i) for j,a in enumerate(q))
            signatures = []
            for side, site in enumerate((q,y)):
                rows = [lifted(B,site,i) for B in labels]
                ordinary = tuple(int(() in p) for p in rows)
                G = tuple(tuple(t for t in p if t) for p in rows)
                shifts = {}
                for B,row in zip(labels,G):
                    for a in B:
                        others=tuple(b for b in B if b != a)
                        assert (others in row) == (a in i)
                        b,c=others
                        shifts[b,c] = int((a,) in row)
                        assert shifts[b,c] == (((b in i)*site[c])^((c in i)*site[b]))
                families[G].add((ix,site))
                invariant = (G,(side+sum(ordinary))%2)
                fibers[invariant][(side,ordinary)] += 1
                signatures.append((G,ordinary))
            assert signatures[0][0] == signatures[1][0]
            assert tuple(a^b for a,b in zip(signatures[0][1],signatures[1][1])) == tuple(j==ix for j in range(len(labels)))
    for vals in families.values():
        (i,q),(j,y)=sorted(vals)
        assert i==j and all((q[a]^y[a]) == (a in labels[i]) for a in range(r))
    for (G,_), atoms in fibers.items():
        (s,x),(t,y)=sorted(atoms)
        assert [s,t]==[0,1] and atoms[s,x]==atoms[t,y]
        ix=next(iter(families[G]))[0]
        assert tuple(j for j,(a,b) in enumerate(zip(x,y)) if a!=b) == (ix,)
    print(f"F_2, r={r}: {len(labels)} targets; {len(families)} exact shared polynomial fingerprints all identify target and unordered native mask pair; {len(fibers)} invariant fibers all have two equiprobable atoms")


if __name__ == "__main__":
    ordinary_check(5,2)
    ordinary_check(5,3)
    signature_check(5)
