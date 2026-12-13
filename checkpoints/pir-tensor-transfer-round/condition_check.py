"""Rational checks of (8)--(11), with the same signals as unsampled_check.

Strip the two independent nuisance tags by summing them (their conditional
laws in nu are exactly their marginal laws). Conditioning here is not a
change in the privacy game.
"""
from fractions import Fraction as Q
from itertools import product
from unsampled_check import names, N, D, par, v, left, zero, matmul, add
assert N == D == 4
I = [[Q(i == j) for j in range(D)] for i in range(D)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def inverse(m):
    u = [r + t for r,t in zip(m,I)]
    for i in range(D):
        assert u[i][i] > 0
        u[i] = [x/u[i][i] for x in u[i]]
        for j in range(D):
            if i != j:
                u[j] = [x-u[j][i]*y for x,y in zip(u[j],u[i])]
    inv = [row[D:] for row in u]
    assert matmul(inv,m)==I
    return inv


def terms(a,i,x):
    b = a^(1<<i)
    return v(i,(a,0),(b,0),par(b&x))


def info(b,c,S):
    # conditioning leaves the affine slices of a uniform binary
    # vector, so each bit entropy / conditional MI is integral.
    states = {(par(b&x),par(c&x)) for x in S}
    return (len(states)==2 and
            len({u for u,w in states})==2 and
            len({w for u,w in states})==2)


def verify(advice):
    slices = {}
    for x in names:
        slices.setdefault(tuple(par(t&x) for t in advice),[]).append(x)
    prod = joint = indep = onpaths = Q()
    largest = Q()
    noncommute = 0
    uneven = 0
    M=len(names)
    for S in slices.values():
        indep += Q(len(S),M**3) * sum(info(b,c,S) for b,c in product(names,repeat=2))
        for a in names:
            V = {x:[terms(a,i,x) for i in range(N)] for x in S}
            R = zero()
            for x in S:
                for f in V[x]:
                    R=add(R,[[y*z for y in f] for z in f],Q(1,len(S)*N))
            C = inverse(add(I,R))
            CR = matmul(C,R)
            assert all(1+R[k][k]<=2 for k in range(D))
            CV = {x:matmul(V[x],C) for x in S}
            t = Q()
            Wj = [Q() for _ in range(N)]
            for i,j in product(range(N),repeat=2):
                inf = info(a^(1<<i),a^(1<<j),S)
                onpaths += Q(len(S)*inf,M**2*N**2)
                def d(x,y):
                    return 2 * sum(r*s for r,s in zip(CV[x][i],V[y][j]))
                actual = sum(d(x,x)**2 for x in S)/len(S)
                independent = sum(d(x,y)**2 for x,y in product(S,repeat=2))/len(S)**2
                assert actual <= 2*independent + 4*D**2*inf
                t += independent/(N*N)
                Wj[j] += actual/N
                largest = max(largest,abs(actual-independent))
                if actual!=independent:
                    assert inf
            for x in S:
                rx=zero()
                for i,f in enumerate(V[x]):
                    assert f[left((a,0),x)]==1-2*((x>>i)&1)
                    rx=add(rx,[[w*z for w in f] for z in f],Q(1,N))
                noncommute += matmul(rx,R)!=matmul(R,rx)
            uneven+=len(set(Wj))>1
            assert t==4*trace(matmul(CR,CR))<=4*D
            prod += Q(len(S),M*M)*t
            joint += Q(len(S),M*M)*sum(Wj)/N
    assert joint<=2*prod+4*D*D*onpaths
    print("advice",advice,"MI independent",indep,"through A",onpaths)
    print("E_W",joint,"product",prod,"largest pair difference",largest,
          "noncommuting",noncommute,"unequal local columns",uneven)
    return noncommute,uneven


if __name__=="__main__":
    results = [verify(t) for t in ((),(3,),(3,7),(3,7,15))]
    assert all(max(c)>0 for c in zip(*results))
