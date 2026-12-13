"""Exact finite checks of DICTIONARY, DEGREERANK, POWER. No large PIR claims."""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
from collections import Counter


def basis(seq):
    piv = {}
    for x in seq:
        while x:
            j = x.bit_length()
            if j in piv:
                x ^= piv[j]
            else:
                piv[j] = x
                break
    return list(piv.values())


def all_span(xs):
    s = {0}
    for x in xs:
        s.update({x ^ z for z in s})
    return s


def projected_test():
    X = [0] + [1 << i for i in range(7)]
    P = [0] * 128
    for x in range(1,128):
        P[x] = P[x & (x-1)] ^ (x & -x).bit_length()
    dirs = {x^y for x,y in combinations(X, 2)}
    assert len(dirs)==28
    worst = F(1)
    counts = []
    spaces = {frozenset([0])}
    for k in (1,2,3):
        nxt = set()
        for w in spaces:
            for x in range(1,128):
                if P[x] not in {P[v] for v in w}:
                    nxt.add(w.union(v^x for v in w))
        spaces = nxt
        loss = max(len(w & dirs) for w in spaces)
        assert loss == comb(k+1, 2)
        counts.append((k,len(spaces),loss))
        worst=min(worst,F(28*k-loss,28*k))
    for z in dirs:
        assert sorted(Counter(min(x,x^z) for x in X).values())==[1]*6+[2]
    assert worst==F(13,14) and 3*worst>F(11,4)
    print("Projected rank test (k, injective sections, worst lost directions):",counts)
    print("Rank retention",worst,"versus entropy retention",F(11,12))


def matrix_sections():
    # Every diagonal section for 3x3 symmetric binary matrices.
    n=3
    edge=list(combinations(range(n),2))
    dist=Counter()
    for f in product(range(8),repeat=len(edge)):
        rs=[]
        for x in range(8):
            rows=[x & (1<<i) for i in range(n)]
            for (i,j),form in zip(edge,f):
                if (form&x).bit_count()%2:
                    rows[i]|=1<<j
                    rows[j]|=1<<i
            rs.append(len(basis(rows)))
        for s in range(4):
            assert sum(r<=s for r in rs)<=sum(comb(n,j) for j in range(s+1))
        dist[tuple(sorted(rs))]+=1
    print("Diagonal sections tested",sum(dist.values()),"different rank profiles",len(dist))
    for N,h in [(256,128),(1024,256),(4096,512)]:
        z=F(2*N,2**(h//4))
        assert z<1 and 5*z/(1-z)+F(5*2**N,2**(h*h//4))<F(1,1000)


def derivative():
    # Check the maximum-weight determinant inference for nontrivial common shadows.
    det_results = []
    for p in (2,3,5):
        J=[3,5,6,9,10,12]  # size-two shadows among four low positions
        S=[t|(16 if i%2==0 else 32) for i,t in enumerate(J)]
        rows=[{m: (1 if m==s else (m*(j+2)+1)%p)
              for m in range(64) if m.bit_count()==3 and m<=s}
              for j,s in enumerate(S)]
        def rank(matrix):
            a=[r[:] for r in matrix]
            r=0
            for i in range(len(J)):
                k=next((j for j in range(r,len(a)) if a[j][i]%p),None)
                if k is None: continue
                a[r],a[k]=a[k],a[r]
                a[r]=[z*pow(a[r][i],-1,p)%p for z in a[r]]
                for j in range(r+1,len(a)):
                    a[j]=[(x-a[j][i]*y)%p for x,y in zip(a[j],a[r])]
                r+=1
            return r
        def at(row,y,z):
            a=y*16+z
            return sum(c for m,c in row.items() if m&a==m)%p
        ranks=[]
        for y,yp in product(range(4),repeat=2):
            mat=[[(r.get(t+16,0)*((y&1)-(yp&1))+r.get(t+32,0)*((y>>1)-(yp>>1)))%p
                   for t in J] for r in rows]
            for j,r in enumerate(rows):
                for k,t in enumerate(J):
                    # Independent evaluation and exact Mobius inversion.
                    assert mat[j][k]==sum((-1)**((t^z).bit_count())*(at(r,y,z)-at(r,yp,z))
                          for z in range(16) if (z&t)==z)%p
            ranks.append(rank(mat))
        assert F(sum(ranks),len(ranks))>=F(len(J),2)
        det_results.append((p,sorted(Counter(ranks).items()),F(sum(ranks),len(ranks))))
    print("Derivative rank by field (p, distribution, mean), 6 by 6:",det_results)


def quadratic_reply():
    d=2
    # One fixed pair of testing masks. Small t is for identities, not the rank concentration.
    R=([3,10,13],[5,6,12])
    def Y(x,k,u):
        a=0
        for j,r in enumerate(R[k]):
            m=(u&1)*2**j+(u>>1)*2**(j+2) if j<2 else 0
            a+=(((r^m)&x).bit_count()%2)<<j
        return a
    def read(x,u,v,j,g):
        y=Y(x,0,u)
        z=Y(x,1,v)
        w=(y if g&2 else 0)^(z if g&1 else 0)
        bit=((y if g&1 else z)>>j)&1
        return [bit]+[bit^((w>>s)&(w>>k)&1) for s in range(3) for k in range(s,3)]
    checks=0
    for i,j,g in product(range(d),range(d),(1,2,3)):
        B=set()
        for u,v in product(range(4),repeat=2):
            a=u^((g&1)<<i)
            b=v^((g>>1)<<i)
            B.add((a,b))
            for x in range(16):
                for m,n in zip(read(x,u,v,j,g),read(x,a,b,j,g)):
                    assert (m^n)==(x>>(2*i+j)&1)
                    checks+=1
        assert len(B)==16
    print("Both private query marginals by each shift, correct decoder variants:",checks)


def ellipsoid():
    # t = (1,r,s) on a square. Uniform is optimal as the covariance
    # is identity and all lengths equal. Work without square roots.
    vectors=[(1,a,b) for a,b in product((-1,1),repeat=2)]
    assert [[sum(v[i]*v[j] for v in vectors)//4 for j in range(3)] for i in range(3)]==[
        [1,0,0],[0,1,0],[0,0,1]]
    # Four parities chosen by the partners via their other displayed signs.
    fs=[]
    for i,j,k in product((1,2),(1,2),(1,2)):
        fs.append([[F((1+v[k])*u[i]+(1-v[k])*u[j],2) for v in vectors] for u in vectors])
    for T in fs:
        H=[[sum(T[i][j]*u[a]*v[b] for i,u in enumerate(vectors) for j,v in enumerate(vectors))/16
             for b in range(3)] for a in range(3)]
        for i,u in enumerate(vectors):
            assert sum(sum(H[a][b]*u[a] for a in range(3))**2 for b in range(3))<=1
            for j,v in enumerate(vectors):
                assert T[i][j]==sum(u[a]*H[a][b]*v[b] for a,b in product(range(3),repeat=2))
                assert sum(sum(H[a][b]*v[b] for b in range(3))**2 for a in range(3))<=1
    print("Bounded tests at a shared pair of local spaces:",len(fs))


if __name__=="__main__":
    projected_test()
    matrix_sections()
    derivative()
    quadratic_reply()
    ellipsoid()
