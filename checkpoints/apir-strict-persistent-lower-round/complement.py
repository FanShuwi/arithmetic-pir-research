"""Check projection away from both pivot types, with arithmetic modulo odd primes."""
from random import Random
from guards import rank


def pair(x, y, p):
    return sum(a*b for a,b in zip(x,y)) % p


def units(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def check_quotient():
    # B^t=[I A].  Kernel vectors are (-A e_j,e_j).
    # Random lifts are columns of [I;0]+[-A;I]C.
    # Every row t=(u,v) of T_I killing all lifts is obtained by
    # choosing c=t[-A;I], u=-cC, v=c+uA.
    rng = Random(150120)
    count = 0
    for p in (3,5,13):
        for _ in range(240):
            n,h,l = rng.randrange(2,14),rng.randrange(8),rng.randrange(1,19)
            def v(d): return [rng.randrange(p) for _ in range(d)]
            Acols = [v(n) for j in range(h)]
            Ccols = [v(h) for i in range(n)]
            K = [[-a for a in col]+e for col,e in zip(Acols,units(h))]
            lifts = [[(u+sum(c*k[j] for c,k in zip(col,K)))%p
                      for j,u in enumerate(e+[0]*h)] for e,col in zip(units(n),Ccols)]
            assert rank(lifts+K,p)==n+h
            T, Z = [], []
            for i in range(l):
                c=v(h)
                u=[-pair(c,col,p) for col in Ccols]
                t=u+[(a+pair(u,col,p))%p for a,col in zip(c,Acols)]
                assert all(pair(t,b,p)==0 for b in lifts)
                assert [pair(t,k,p) for k in K]==c
                T.append(t)
                Z.append(c)
            assert rank(T,p)==rank(Z,p)<=h
            count+=1
    print("random quotient and lift identities",count)


def direct_sum(t,d,p):
    # Ordinary paired products, (X,B,Z)->(Z+X(B+v),B), and
    # (X',B',Z')->(Z'+X'B',X',B'). Masks zero at left for
    # the chosen edges. At right use v=1 for each of X,B,Z.
    # Full privacy follows by translating independent uniform masks.
    assert t%2==0
    n0=t*d
    n=n0+6
    m=n0//2+2
    a=0
    w0=5
    H=2*m+w0-n
    width=d+5
    half=pow(2,-1,p)
    Mrows, ws, mus, ys, vs, lifts=[],[],[],[],[],[]
    # The database order is ordinary entries, X,B,Z,X',B',Z'.
    U=units(n)
    raw=U[:n0]+[U[n0+j] for j in (0,1,3,4)]
    W=[ [0]*n for h in range(d) ]+[U[n0+j] for j in (2,1,5,3,4)]
    V=[[int(j//(t//2)==h and j<n0//2) for j in range(m)] for h in range(d)]
    V+=[[int(q is not None and j==n0//2+q) for j in range(m)] for q in [0,None,1,None,None]]
    assert rank(raw+W,p)==n and rank(W,p)==w0
    for i in range(n):
        j=(i%t) if i<n0 else 0
        M=[(-half*int(k%t==j))%p for k in range(n0)]
        M+=[-half%p if n0<=i<n0+3 else 0,0,0,0]
        # Left and right output adjoints at the opposite-input point.
        L,R=[0]*width,[0]*width
        if i<n0:
            L[i//t],R[i//t]=-1,1
        elif i==n0:
            L[d],R[d]=-1,1
        elif i==n0+1:
            L[d+1]=1
        elif i==n0+2:
            L[d],R[d]=half,half
        elif i==n0+3:
            L[d+3]=1
        elif i==n0+4:
            L[d+4]=1
        else:
            L[d+2]=1
        mu=[(x+y)%p for x,y in zip(L,R)]
        y=[pair(mu,c,p) for c in zip(*V)]
        v=[pair([x-y for x,y in zip(L,R)],c,p) for c in zip(*V)]
        w=[b*v[k//2]%p for k,b in enumerate(M)]
        assert [pair(w+mu,col,p) for col in zip(*(raw+W))]==U[i]
        lifts.append(w+mu)
        Mrows.append(M)
        ws.append(w)
        mus.append(mu)
        ys.append(y)
        vs.append(v)
    P={j for j in range(m) if any(y[j] for y in ys)}
    Pstar={j for j in P if any(y[j] and any(M[2*j:2*j+2]) for y,M in zip(ys,Mrows))}
    assert Pstar=={m-2} and P-Pstar=={m-1}
    I=sorted(set(range(m))-P)
    r=rank([[row[k] for k in I] for row in V],p)
    assert all(not y[k] for k in I for y in ys)
    assert rank([[row[k] for k in I] for row in vs],p)==r==d
    # The zero block is essential for killing all y coordinates.
    assert any(row[m-1] for row in ys)
    dimM=rank(Mrows,p)
    assert dimM==t+1
    rankI=rank([[row[2*j+l] for j in I for l in (0,1)] for row in ws],p)
    assert rankI==n0<=r*dimM
    assert n<=w0+2*a+2*len(P)+dimM*r
    assert n<=w0+H*(H+1)+(t+1+H)*(3*H+width-w0)
    return n,rankI,len(Pstar),len(P-Pstar),dimM,r


if __name__=="__main__":
    check_quotient()
    for p in (3,5,11):
        tests=[direct_sum(t,d,p) for t in (2,4,6,8) for d in (1,3,5)]
        print("field, direct sums, largest (N, rank on complement, both pivot counts, p, rank T_I)",
              p,len(tests),tests[-1])
