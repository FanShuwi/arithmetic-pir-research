"""Exact test of the connected two-slot shear, including noncoordinate restriction."""
from collections import Counter
from itertools import product

B = 2
SEEDS = range(4)
N = 4+4*2*B


def linear_hash(seed, row):
    # Other physical coordinates are genuine old query coordinates; their
    # simple deterministic weights here suffice for this local fixture.
    columns = [1,3,1,2]+[1 << (j%2) for j in range(N-4)]
    value = 0
    for idx, col in enumerate(columns):
        if (row >> idx) & 1:
            value ^= col
    if seed & 1:
        value = (value >> 1) | ((value & 1) << 1)
    if seed & 2:
        value ^= (value >> 1)
    return value


def sketches(seed, half, word):
    return word << (4+2*B*seed+B*half)


def quotient(row):
    # e_2,e_3 project to the same nonzero vector, old e0 remains independent.
    return (row & 3) | ((((row >> 2) ^ (row >> 3)) & 1) << 2) | ((row >> 4) << 3)


def oldbank(role):
    # Old first mask 0b0011, target zero, its honest right mask 0b0010.
    # The second masks are independent right/left extras and can be 4 and 8.
    return (3,4) if role==0 else (2,8)


def bank(role, seeds):
    first, second = oldbank(role)
    def pick(ds):
        u = (first if ds & 1 else 0) ^ (second if ds & 2 else 0)
        return u, ds >> 2
    by_row = {}
    for ds in product(range(1 << (B+2)), repeat=2):
        terms = [pick(n) for n in ds]
        row = 0
        for seed,(u,xi) in zip(seeds,terms):
            w = linear_hash(seed,u)
            row ^= u ^ sketches(seed,0,w) ^ sketches(seed,1,w) ^ sketches(seed,role,xi)
        loc = quotient(row)
        assert loc not in by_row
        by_row[loc] = terms
    return by_row


def main():
    marg = [Counter(),Counter()]
    support=set()
    n=0
    common=0
    recovered=0
    cases=0
    for l,r,j,fresh in product(SEEDS,SEEDS,range(2),SEEDS):
        s=(l,r)
        p=(l,fresh) if j==0 else (fresh,r)
        support.add((s,p))
        marg[0][s]+=1
        marg[1][p]+=1
        if len(set((l,r,fresh))) != 3:
            continue
        cases+=1
        left,right=bank(0,s),bank(1,p)
        for goal in (0,1):
            vals=set()
            for vec, L in left.items():
                if vec^goal not in right:
                    continue
                R=right[vec^goal]
                assert L[1-j]==(0,0) and R[1-j]==(0,0)
                u,xi=L[j]
                v,eta=R[j]
                assert quotient(u^v)==goal
                assert xi==eta==linear_hash(s[j],u^v)
                vals.add(xi)
                n+=1
            # Psi(k) where k=e2+e3 is a real intersection projection
            expected={linear_hash(s[j],goal), linear_hash(s[j],goal^12)}
            assert len(expected)==2 and vals==expected
            if goal:
                recovered+=len(vals)
            else:
                common+=len(vals-{0})
    assert marg[0]==marg[1] and set(marg[0].values())=={8}
    sites={next(iter(marg[0]))}
    while True:
        expanded=sites|{p for s,p in support if s in sites}
        if sites==expanded:
            break
        sites=expanded
    assert sites==set(marg[0])
    print('two-slot fair seed draws',sum(marg[0].values()),'named marginals',len(sites),'support edges',len(support),'one connected component')
    print('distinct independent sketch cases',cases,'matched restricted row identities',n,'nonzero common extracted values',common,'target extracted values',recovered)


if __name__ == '__main__':
    main()
