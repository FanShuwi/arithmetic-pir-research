"""Small finite consistency tests for PRODUCTS. Standard library only."""
from itertools import product
from random import Random

def matrix_example():
    count=0
    for p in (2,3,5):
        for x in product(range(p), repeat=4):
            def val(a,b):
                return [(x[k]+b)*(x[k+1]+a) for k in (0,2)]
            for a,b in product(range(p),repeat=2):
                for j in (0,1):
                    da,db = (j==0),(j==1)
                    for row in (0,1):
                        z=val(a+da,b+db)[row]-val(a,b)[row]-(a+da)*(b+db)+a*b
                        assert (z-x[2*row+j])%p==0
                        count += 1
    print("paired dot product, N=td:",count)

def exception():
    # Y=(x3+x1*(x2+q), x2).  Request q_L=0,q_R=-1 for all indices.
    # X3=YL[0]-YL[1]*(YL[0]-YR[0]). The two product adjoints sum to 1.
    checks=0
    for p in (2,3,5,7):
        for x1,x2,x3 in product(range(p),repeat=3):
            l,r=x3+x1*x2,x3+x1*(x2-1)
            assert l-r==x1 and l-x2*(l-r)==x3
            bL,bR=1-x2,x2
            w=[bL*x2+bR*(x2-1),(bL+bR)*x1]
            assert w==[0,x1] and bL+bR==1
            assert (w[0],w[1]-(l-r),bL+bR)==(0,0,1)
            checks+=1
    print("one exception, h=1, r=0:",checks)

def pivots(vectors,p):
    basis={}
    for x in vectors:
        x=[a%p for a in x]
        while any(x):
            j=max(i for i,t in enumerate(x) if t)
            if j not in basis:
                basis[j]=[a*pow(x[j],-1,p)%p for a in x]
                break
            x=[(a-x[j]*b)%p for a,b in zip(x,basis[j])]
    return set(basis)

def triangular():
    rng=Random(92811)
    prime=5
    def unit(j): return [int(i==j) for i in range(n)]
    def mv(mat,x): return [sum(a*b for a,b in zip(row,x))%prime for row in mat]
    def add(*vectors): return [sum(y)%prime for y in zip(*vectors)]
    def scaled(t,x): return [(t*a)%prime for a in x]
    def randomv(): return [rng.randrange(prime) for _ in range(n)]
    total=nontrivial=0
    for n in (5,8,10,14):
        for it in range(20):
            I={rng.randrange(n)} if it%2 else set()
            P=1+(it%2)
            R=[randomv() for _ in range(1+it%2)]
            # D0^t has zeroes in the jth column pair on/below block diagonal.
            D=[[rng.randrange(prime) if i<j//2 else 0 for j in range(2*n)] for i in range(n)]
            pencil=[]
            for _ in range(P):
                c=[rng.randrange(prime) for _ in range(2*n)]
                pencil.append([[(row[2*j]*c[2*j]+row[2*j+1]*c[2*j+1])%prime
                               for j in range(n)] for row in D])
            def expand(J):
                return [unit(j) for j in J]+[mv(A,[row[2*j+a] for row in D])
                            for A in pencil for j in J for a in (0,1)]
            V=R+[mv(A,b) for A in pencil for b in R]+expand(I)
            chain=[set()]
            for k in range(1,n+1):
                Piv=pivots(V,prime)
                assert chain[-1]<=Piv
                chain.append(Piv)
                if len(Piv)==n or Piv==chain[-2]:
                    chain += [Piv]*(n-k)
                    break
                V += expand(Piv)
            for _ in range(35):
                theta=[rng.randrange(prime) for _ in pencil]
                def act(x):
                    return add(*(scaled(t,mv(A,x)) for t,A in zip(theta,pencil)))
                def sample():
                    return add(*(scaled(rng.randrange(prime),b) for b in R))
                b,bp=sample(),sample()
                y=[0]*n
                for j in reversed(range(n)):
                    y[j]=add(b,act(add(bp,act(y))))[j]
                v=add(bp,act(y))
                assert y==add(b,act(v))
                S={j for j,z in enumerate(y) if z} - I
                assert S<=chain[len(S)]
                total+=1
                if S and len(chain[len(S)])<n: nontrivial+=1
    print("triangular solutions:",total,"nonempty, proper pivot bound:",nontrivial)

def antipodes():
    # Raw pair entries are fresh except the prescribed F blocks.
    rng=Random(30011)
    p=11
    count=0
    for m in range(2,15):
        for _ in range(60):
            F={i for i in range(m) if rng.randrange(4)==0}
            q=[[rng.randrange(p) for _ in range(3)] for s in (0,1)]
            P=[[],[]]
            for j in range(m):
                A=[[],[]]
                for k in (0,1):
                    Q=[rng.randrange(p) for _ in range(3)]
                    D=[rng.randrange(p) for _ in range(j)]
                    def dot(a,b): return sum(u*v for u,v in zip(a,b))
                    c=rng.randrange(p)
                    vals=[c+dot(Q,q[s])+dot(D,P[s]) for s in (0,1)]
                    x=rng.randrange(p) if j in F else -sum(vals)*pow(2,-1,p)
                    for s in (0,1): A[s].append((vals[s]+x)%p)
                    if j not in F:
                        assert sum(a[-1] for a in A)%p==0
                        eq=dot(Q,q[0])-dot(Q,q[1])+sum(D[f]*(P[0][f]-P[1][f]) for f in F if f<j)
                        assert (2*A[0][-1]-eq)%p==0
                for s in (0,1): P[s].append(A[s][0]*A[s][1]%p)
                if j not in F: assert P[0][j]==P[1][j]
            count+=1
    print("opposite inputs with arbitrary exceptional blocks:",count)

if __name__=="__main__":
    matrix_example()
    exception()
    triangular()
    antipodes()
