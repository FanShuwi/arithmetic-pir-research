"""Small crossed kernels, two SVD directions and independent chart choices."""
from fractions import Fraction as Q
from collections import Counter
from sympy import Matrix, diag, eye, zeros, sqrt, simplify


def exact_svd():
    n = 4
    m = 1 << n
    S = [Matrix([1-2*((x>>i)&1) for x in range(m)]) for i in range(n)]
    L = diag(*(int(x%2 == 0) for x in range(m)))
    H = eye(m)-L
    one = Matrix.ones(m,1)
    # Both sites return the full word. Depending on A's first bit
    # the user reads either the A or B copy, including on crossed words.
    K = [(L*s*one.T + H*one*s.T)/m for s in S]
    assert all(k[x,x]*m==s[x] for k,s in zip(K,S) for x in range(m))
    U = Matrix.hstack(H*one,*(L*s for s in S))/sqrt(m//2)
    V = Matrix.hstack(one,*S)/sqrt(m)
    D = diag(1/sqrt(2),*([1/sqrt(2*n)]*n))
    R = D.trace()
    D0 = diag(*(sqrt(D[j,j]/R) for j in range(n+1)))
    assert U.T*U==V.T*V==eye(n+1)
    assert U*D**2*U.T==sum((k*k.T for k in K),zeros(m))/n
    assert V*D**2*V.T==sum((k.T*k for k in K),zeros(m))/n
    P = U*D0
    T = V*D0
    # Check the projection and both second moment formulae (5).
    Hs = [D0.inv()*U.T*k*V*D0.inv() for k in K]
    assert all((P*h*T.T-k).applyfunc(simplify)==zeros(m) for h,k in zip(Hs,K))
    frob2 = lambda x: (x*x.T).trace()
    assert simplify(sum(frob2(h*T.T) for h in Hs)/n-R**2)==0
    assert simplify(sum(frob2(h.T*P.T) for h in Hs)/n-R**2)==0
    mass = [simplify(m*(frob2(P[x,:])+frob2(T[x,:]))/2) for x in range(m)]
    assert sum(mass)==m and len(set(mass))==2
    print("two crossed frames:", n, "targets,", m, "words, both ranks", n+1,
          "trace costs squared", R**2, "norm-squared", sorted(set(mass)))


def sign_flip():
    # K_i is diagonal with entries x_i c_x/16. Both common-database
    # messages identify x. Nonunit means can be private-coin scores.
    c = [Q(1)]*6+[Q(-1,5)]*10
    m = len(c)
    gain = sum(c)/m
    trace = sum(map(abs,c))/m
    mass = [abs(t)/trace for t in c]
    uniform = sum(t/w for t,w in zip(c,mass))/m
    tilted = sum(t/w*w for t,w in zip(c,mass))/m
    assert max(mass)<2/gain
    assert gain==tilted==Q(1,4) and uniform==Q(-1,8)
    print("normalizing at fixed uniform law:", gain, "to", uniform,
          "changed law:", tilted)


def dyadic(a, b, length):
    # Maximal complete intervals in [a,b).
    while a < b:
        d = a & (-a) if a else length
        while a+d > b:
            d //= 2
        yield a,d
        a += d


def runs(v):
    return 1+sum(a!=b for a,b in zip(v,v[1:]))


def factors(orders, sections):
    m = len(orders[0])
    depth = (m-1).bit_length()
    length = 1<<depth
    size = (depth+1)*len(orders)
    # Rows have size ones. Columns are disjoint signed dyadic pieces.
    def row(x):
        return [(j, (o.index(x)>>k)<<k, 1<<k) for j,o in enumerate(orders)
                for k in range(depth+1)]
    indexes = []
    for v in sections:
        j = min(range(len(orders)),key=lambda t:runs([v[x] for x in orders[t]]))
        a = 0
        o = orders[j]
        column = {}
        while a < m:
            b = a+1
            while b<m and v[o[b]]==v[o[a]]: b += 1
            for l,d in dyadic(a,b,length):
                column[j,l,d]=v[o[a]]
            a=b
        assert all(sum(column.get(key,0) for key in row(x)) == v[x] for x in range(m))
        k = runs([v[x] for x in orders[j]])
        assert size*sum(u*u for u in column.values())<=2*size*k*(depth+1)
        indexes.append((j,k))
    return indexes


def menus():
    for m in range(1,34):
        D=(m-1).bit_length()+1
        for a in range(m):
            for b in range(a+1,m+1):
                z=list(dyadic(a,b,1<<(D-1)))
                assert len(z)<=2*D
                assert [i for l,d in z for i in range(l,l+d)]==list(range(a,b))
    o = list(range(16))
    orders = [o, sorted(o,key=lambda x:(x%2, x))]
    f = [[1 if ((i<8) if j<8 else (i%2==0)) ^ (j%2==1 and i<8) else -1
          for j in o] for i in o]
    dx = factors(orders, list(zip(*f)))
    dy = factors(orders, f)
    for pairs in (dx,dy):
        assert len({p[0] for p in pairs})==2
    print("opposite-letter switching:", sorted(Counter(dx).items()),
          sorted(Counter(dy).items()))
    # Full-rank triangular comparison on every row and column.
    f = [[1 if i<=j else -1 for j in o] for i in o]
    assert Matrix(f).rank()==16
    assert all(k<=2 for _,k in factors([o],f)+factors([o],list(zip(*f))))
    print("ordered comparison, dimension 16, rank 16, at most two runs")


if __name__=="__main__":
    exact_svd()
    sign_flip()
    menus()
