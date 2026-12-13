"""Exact finite checks for MINORS.md. Python 3, no numerical rank."""
from itertools import combinations, permutations, product
from math import comb, prod
from collections import Counter
from flat_check import rank


def char(h, x):
    return 1 if (h & x).bit_count() % 2 == 0 else -1


def det(A, p):
    return sum((-1)**sum(i > j for i, j in combinations(perm, 2))
               * prod(A[i][j] for i, j in enumerate(perm))
               for perm in permutations(range(len(A)))) % p


def elementary(A, k, p):
    return sum(det([[A[i][j] for j in S] for i in S], p)
               for S in combinations(range(len(A)), k)) % p


def modpoly(p, values, t):
    divisor = [1]
    for a in sorted(set(values)):
        for _ in range(t+1):
            divisor = [(u-a*v) % p for u,v in zip([0]+divisor,divisor+[0])]
    r = [0]*p+[1]
    while len(r) >= len(divisor):
        x = r[-1]
        k = len(r)-len(divisor)
        for i, d in enumerate(divisor):
            r[k+i] = (r[k+i]-x*d) % p
        assert r.pop() == 0
    return r + [0]*(p+1-len(r))


def diagonal():
    count = 0
    for p in (3, 5, 7, 11, 13):
        m = 2*p-1
        for t in range(1,p-1):
            for j in range(p+1):
                for i in range(min(t,j)+1):
                    assert (((-1)**(j-i+(j==p))) * comb(m-i,j-i)-comb(j,i))%p==0
                    count += 1
            for D in ((1,-1), (0,1), (0,1,2), tuple(range(p))):
                r = modpoly(p,D,t)
                if D==(1,-1):
                    assert not any(r[::2])
                for x in D:
                    for i in range(t+1):
                        assert sum(r[j]*comb(j,i)*x**(j-i) for j in range(i,p+1))%p == (0 if i else x%p)
    print("binomial coefficients with last-slot sign",count)
    print("p=3 t=1 Q for signs",modpoly(3,[1,-1],1))
    print("p=7 t=2 Q for signs",modpoly(7,[1,-1],2))


def small_pir():
    # G=C_2^3, p=3, m=5, h=0 supplied by a rank-one perturbation.
    p = 3
    A = range(1,8)
    N = 8
    W = [[char(h,x) for h in range(N)] for x in range(N)]
    v = [[char(h,x) % 3 for h in A] for x in range(N)]
    def first(Y):
        M = [[0 if i==j else Y[(i^j)-1] for j in range(5)] for i in range(5)]
        return -elementary(M,3,p)%p
    coeff = Counter()
    for i,j,k in combinations(range(5),3):
        T = tuple(sorted(((i^j)-1,(j^k)-1,(i^k)-1)))
        coeff[T] -= 2
    for z in v:
        assert first(z)==1
        for j in range(7):
            assert sum(c*prod(z[i] for i in T if i!=j) for T,c in coeff.items() if j in T)%3==0
    all_words = list(product(range(3),repeat=7))
    table = {Y:[first(Y)]+[y**3%3 for y in Y] for Y in all_words}
    hist = Counter()
    left_marginal = [Counter() for _ in range(N)]
    checks = 0
    for r in all_words:
        B = []
        for x,z in enumerate(v):
            mask = tuple((i+j)%3 for i,j in zip(r,z))
            left_marginal[x][mask]+=1
            F = table[mask]
            # independent computation of constant and degree-one terms at r
            linear = sum(c*sum(z[j]*prod(r[i] for i in T if i!=j) for j in T)
                         for T,c in coeff.items())
            corr = [(linear+table[r][0])%3]+table[r][1:]
            assert corr==[(a-b)%3 for a,b in zip(F,W[x])]
            B.append(corr)
            for column in range(N):
                # Explicit Walsh inverse on the physical bit columns
                assert (sum((a-b)*w for a,b,w in zip(F,corr,W[column]))*pow(N,-1,p))%p==(x==column)
                checks+=1
        hist[rank(B,p)]+=1
    assert all(c==Counter(all_words) for c in left_marginal)
    print("p=3 t=1 s=7 N=8 all seed/label/physical columns",checks)
    print("actual correction ranks",sorted(hist.items()))
    print("all eight left marginal distributions uniform")


if __name__ == '__main__':
    diagonal()
    small_pir()
