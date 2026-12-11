"""Small integer, prime-field, finite-ring and privacy tests. Standard library."""
from collections import Counter
from itertools import product
from math import gcd, prod


def recoverable(rows, target, modulus):
    n = len(target)
    return any(all(sum(c * row[j] for c, row in zip(coeffs, rows)) % modulus == target[j]
                   for j in range(n)) for coeffs in product(range(modulus), repeat=len(rows)))


def subgroup(gens, m):
    subgroup = {(0,) * m}
    for row in gens:
        subgroup = {tuple((x + a*y) % 4 for x, y in zip(base, row))
                    for base in subgroup for a in range(4)}
    return subgroup


def main():
    primes = (2, 3, 5, 7, 11, 13)
    for p in primes:
        assert recoverable([(2,), (3,)], (1,), p)
        rows=[(1,0),(0,2)]
        assert recoverable(rows,(1,0),p)
        assert recoverable(rows,(0,1),p) == (p!=2)
        L = [(4,0), (1,1)]
        R = [(2,1), (1,0)]
        for c,goal in enumerate([(0,1), (1,0)]):
            cells=[(a,a^c) for a in (0,1)]
            assert Counter(a for a,b in cells)==Counter(b for a,b in cells)==Counter([0,1])
            for a,b in cells:
                assert recoverable([L[a],R[b]],goal,p)
    assert not recoverable([L[0],R[0]],(0,1),4)
    assert (4*1%4,(2*1-2)%4)==(0,0)
    print('Bezout, true/harmless rank loss and all 4 honest cells checked at',len(primes),'primes; y/00 fails mod 4')

    m=3
    types=list(product(range(4),repeat=m))
    H=set(product((0,2),repeat=m))
    for u in types:
        for v in types:
            assert not H.issubset(subgroup([u,v],m))
    units=[tuple(int(i==j) for i in range(m)) for j in range(m)]
    assert H.issubset(subgroup(units,m))
    print('repair quotient (Z/4)^3: all',len(types)**2,'ordered pairs of extra rows fail; 3 units succeed')
    # Multivariate check: all original, supplementary and signed decoding rows
    # are independent across blocks, so use all six physical units.
    for col in range(2*m):
        x=[int(col==k) for k in range(m)]
        y=[int(col==m+k) for k in range(m)]
        l=[[4*v for v in x], [a+b for a,b in zip(x,y)]]
        rr=[[2*a+b for a,b in zip(x,y)],x]
        for i in range(m):
            assert rr[0][i]-2*x[i] == y[i]
            assert l[1][i]-rr[1][i] == y[i]
            assert rr[1][i]==rr[0][i]-l[1][i]==x[i]

    S=(2,3,5,7)
    P=prod(S)
    N=13
    D=1+(N-1).bit_length()
    for p in primes:
        hist=[Counter((P**D*r+P*i)%p for r in range(p)) for i in range(N)]
        assert all(z==hist[0] for z in hist)
    sizes=[]
    for p in S:
        order=p
        while order//p < N:
            order*=p
        assert P**D%order==0
        assert len({P*i%order for i in range(N)})==N
        assert order<=p*p*N
        sizes.append(order)
    print('one-coordinate all-field privacy calibration:',N,'targets;',len(primes),'native prime checks; complete mixed-ring leakage at moduli',sizes)

    for p in primes:
        hist0=Counter((b+6*r)%p for b in range(2) for r in range(p))
        hist1=Counter((4-7*b+6*r)%p for b in range(2) for r in range(p))
        assert hist0==hist1
    supp0={(b%2,b%3) for b in (0,1)}
    supp1={((4-7*b)%2,(4-7*b)%3) for b in (0,1)}
    assert not supp0&supp1
    # Rank 2, with invariant factors 4 and 36 (4|36).
    factors=(4,36)
    for p in (2,3,5):
        for k in (1,2,3):
            mod=p**k
            admissible=[]
            for d in factors:
                rad=prod(q for q in (2,3) if d%q==0)
                admissible.append({c%gcd(d,mod) for c in range(0,d,rad)})
            visible=prod(len(s) for s in admissible)
            predicted=prod(max(1,gcd(d,mod)//p) for d in factors)
            assert visible==predicted
    print('common-bit product supports',sorted(supp0),sorted(supp1),'; exact affine Smith-class counts for 9 p^k')
    print('all checks passed')


if __name__ == '__main__':
    main()
