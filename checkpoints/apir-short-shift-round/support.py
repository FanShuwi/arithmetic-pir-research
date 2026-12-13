"""Exact projected marginal systems, and explicit mixed directions for every support."""
from collections import Counter
from itertools import combinations, combinations_with_replacement
from math import comb,factorial,prod
from hashlib import sha256
from planes import rays,dot,inverse,addvec,vec


def test(p,q):
    assert all(pow(q,k,p)!=1 for k in range(1,p-1))
    v = q+1
    patterns = list(combinations_with_replacement(range(v+1),p))
    patterns = [t for t in patterns if len(set(t)-{0})>=2]  # 0 denotes zero prefix
    # Prefer to eliminate patterns with more duplicate symbols first.
    patterns.sort(key=lambda t:(p-len(set(t)),t.count(0)))
    index = {t:i for i,t in enumerate(patterns)}
    rows = []
    def put(tail, pairs):
        eq = {}
        for pair,c in pairs:
            n = tuple(sorted(tail+pair))
            if n in index:
                if c%p:
                    eq[index[n]] = c%p
            else:
                return
        if eq:
            rows.append(eq)
    for t in combinations_with_replacement(range(v+1),p-2):
        put(t,[((0,0),comb(q+1,2))])
        for z in range(1,v+1):
            put(t,[((0,z),q),((z,z),comb(q,2))])
    for t in combinations_with_replacement(range(v+1),p-2):
        put(t,[(c,1) for c in combinations(range(1,v+1),2)])
    piv = {}
    def reduce(row):
        row = row.copy()
        while row:
            h = max(row)
            if h not in piv:
                break
            a = row[h]
            for i,c in piv[h].items():
                b = (row.get(i,0)-a*c)%p
                if b:
                    row[i] = b
                else:
                    row.pop(i,None)
        return row
    for row in rows:
        col = reduce(row)
        if col:
            h = max(col)
            s = pow(col[h],-1,p)
            piv[h] = {j:(a*s)%p for j,a in col.items()}
    C0 = q**(2*(p-2))*prod(q**(p-2)-q**i for i in range(p-2))
    totals = {}
    for j,t in enumerate(patterns):
        divisor = (q-1)**t.count(0)*prod(factorial(n) for n in Counter(t).values())
        assert C0 % divisor == 0
        totals[j] = C0//divisor
    assert sum(totals.values())*(q-1)**p*factorial(p)==prod(q**p-q**i for i in range(p))
    success = bool(reduce({i:c%p for i,c in totals.items() if c%p}))
    print('p q',p,q,'patterns equations rank',len(index),len(rows),len(piv),
          'nonzero total',success)
    assert success == (q>=2*p-3 or (p,q)==(3,2))


def grow(p,q):
    # Columns are represented in the first basis. Change only two projected lines
    # at a time. Keep every column outside the chosen pair fixed.
    R = rays(p,q)
    std = [tuple(int(i==j) for j in range(p)) for i in range(p)]
    dy = sha256()
    count = 0
    for mask in range(1,1<<p):
        basis = std[:]
        projected = R[:p]
        a = (mask & -mask).bit_length()-1
        for i in range(a+1,p):
            if not mask>>i & 1:
                continue
            available = [x for x in R if x not in projected]
            # Replace one direction by a third in the plane, retaining the other.
            w = inverse([projected[a],projected[i]],q)
            c,d = [dot(v,available[0],q) for v in w]
            assert c and d
            basis[a] = addvec(vec(c,basis[a],q),vec(d,basis[i],q),q)
            projected[a] = available[0]
            count += 1
        assert sum(1<<j for j,t in enumerate(basis[a]) if t) == mask
        assert tuple(sum(u*t[j] for u,t in zip(basis[a],R))%q for j in range(2))==projected[a]
        assert inverse(basis,q) is not None and len(set(projected))==p
        dy.update(bytes(basis[a]))
    print('p q',p,q,'all supports', (1<<p)-1,'pair changes',count,dy.hexdigest())


if __name__=='__main__':
    for p,q in [(3,2),(3,5),(5,2),(5,3),(5,7),(7,3),(7,5)]:
        test(p,q)
    for p,q in [(3,5),(5,7),(7,17),(11,19)]:
        grow(p,q)
