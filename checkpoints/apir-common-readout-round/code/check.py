"""Exact CRT / Hasse packet tests on a single common interpolation code."""
from itertools import combinations, product
from math import comb


def rank(rows, p):
    basis = {}
    for row in rows:
        v = [x % p for x in row]
        for i in sorted(basis):
            if v[i]:
                factor = v[i]
                v = [(t-factor*u) % p for t,u in zip(v,basis[i])]
        pivot = next((i for i,t in enumerate(v) if t), None)
        if pivot is not None:
            inv = pow(v[pivot], -1, p)
            basis[pivot] = [(u*inv) % p for u in v]
    return len(basis)


def jets(point, amount, K, p):
    return [[comb(k,h)*pow(point,k-h,p)%p if k>=h else 0
             for k in range(K)] for h in range(amount)]


def add(u, v, factor=1):
    return [a + factor*b for a,b in zip(u,v)]


def audit_full():
    tested = 0
    for p in (2,3,11):
        K = p+1
        ev = [jets(i,1,K,p)[0] for i in range(p)]
        # If combined local multiplicities have total <=K-1 every off-packet
        # one-point evaluation increases rank by one, for all mask choices here.
        for u,v,i in product(range(p),repeat=3):
            for l,r in ((0,0),(1,0),(1,1),(2,0),(1,2),(2,2)):
                if l+r >= K:
                    continue
                rows = jets(u,l,K,p) + jets(v,r,K,p)
                included = rank(rows+[ev[i]],p) == rank(rows,p)
                assert included == bool((i==u and l) or (i==v and r))
                tested += 1
    print(f"Full polynomial space: {tested} exact joint row-membership tests including repeated/same-node jets in characteristics 2, 3, 11")


def audit_subcode():
    # These two short global checks include distinct targets indirectly.  A
    # third target is outside the union of the two small check supports.
    p, K = 17, 10
    rows = [jets(i,1,K,p)[0] for i in range(13)]
    protected = range(8)                  # 8 independent records
    checks = [add(add(rows[0],rows[8],-1), rows[9],-1),
              add(add(rows[1],rows[10],-1), rows[11],-1)]
    assert rank(checks+[rows[i] for i in protected],p) == K
    basis_union = {0,8,9,1,10,11}
    indirect = set()
    tested = 0
    for u,v,i in product(range(len(rows)),range(len(rows)),protected):
        packet = checks+[rows[u],rows[v]]
        found = rank(packet+[rows[i]],p) == rank(packet,p)
        if found and i!=u and i!=v:
            assert i in basis_union
            indirect.add((i,min(u,v),max(u,v)))
        tested+=1
    assert indirect == {(0,8,9),(1,10,11)}
    print(f"Codimension-two code: {tested} mask / target tests; only indirect requested evaluations are {sorted(indirect)}")


def audit_nonlinear():
    # For degree<6 over F_7, six distinct value coordinates identify a
    # polynomial. Impose a nonlinear parity check and use five systematic data.
    p, K = 7, 6
    records = []
    for tail in product(range(p),repeat=5):
        y1,y2,_,_,_ = tail
        records.append(((y1 + pow(y2,5,p)) % p,) + tail)
    targets = (0,2,3,4,5)
    assert len({tuple(r[i] for i in targets) for r in records}) == p**5
    hits = set()
    for u,v in combinations(range(6),2):
        for i in targets:
            if i in (u,v):
                continue
            answers = {}
            for r in records:
                key = (r[u],r[v])
                if key in answers and answers[key] != r[i]:
                    break
                answers[key] = r[i]
            else:
                hits.add((i,u,v))
    assert hits == {(0,1,2),(2,0,1)}
    print(f"Nonlinear codimension-one code: all {len(records)} databases, all pairs of different evaluation packets, indirect recoveries = {sorted(hits)}")


if __name__ == "__main__":
    audit_full()
    audit_subcode()
    audit_nonlinear()
