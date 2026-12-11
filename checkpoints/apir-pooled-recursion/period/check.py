"""Exact top-eigenspace and residue/Newton-degree checks over integers and small fields."""
from itertools import combinations, product
from math import comb


def forward(values, p=0):
    out = []
    while values:
        out.append(values[0] % p if p else values[0])
        values = [b-a for a,b in zip(values,values[1:])]
    return out


def main():
    for p in (2,3):
        for power in range(6):
            P = p**power
            for t in range(1,65):
                c = forward([int((k-t)%P == 0) for k in range(t+1)],p)
                assert max(i for i,v in enumerate(c) if v) == min(t,P-1)
    print('Lucas filter Newton degrees: both primes, powers through p^5, t through 64')
    for q,t in [(3,3),(4,2)]:
        labels = list(product(range(q),repeat=t))
        for d in range(t+1):
            f = [sum(((-1)**j)*(j+1)*comb(k,j) for j in range(d+1)) for k in range(t+1)]
            c = forward(f)
            ev = c[d]*q**(t-d)
            for S in combinations(range(t),d):
                for B in product(range(1,q),repeat=d):
                    def v(z):
                        out = 1
                        for i,b in zip(S,B):
                            out *= int(z[i] == b)-int(z[i] == 0)
                        return out
                    for y in labels:
                        value = sum(f[sum(a==b for a,b in zip(y,z))]*v(z) for z in labels)
                        assert value == ev*v(y)
        print(f'full integer action on tensor zero-sum basis, q={q}, t={t}, every degree')
    for p1,p2 in [(2,1),(3,1),(2,3),(4,3)]:
        period = p1*p2
        q = 3
        clique = [tuple(a for a in w for _ in range(period)) for w in product(range(q),repeat=2)]
        assert all(sum(s!=t for s,t in zip(x,y))%p1==0 and
                   sum(s!=t for s,t in zip(x,y))%p2==0 for x in clique for y in clique)
    print('single-period and joint periods: entire repeated-symbol cliques have both fixed colors')
    for s in range(8,81):
        for t in range(1,s):
            u = min(t,s-t)
            if s>=11*u:
                q = max(a for a in range(5,s//u+1) if a%6 in (1,5))
                h = u
                assert 2*q*u >= s
            else:
                q = 5
                h = min(u,(s-u)//4)
            assert u-h+q*h <= s and 4*h+3>=u
    print('transversal restriction room, including complements and dense choices, s through 80')


if __name__ == '__main__':
    main()
