"""Finite exact tests for the full-offset transfers and their stated obstructions."""
from itertools import combinations, product
from collections import defaultdict

def bitdot(x,y): return (x&y).bit_count()%2
def chi(x): return 1-2*(x%2)
def matvec(A,v): return sum(bitdot(r,v)<<j for j,r in enumerate(A))
def rank3(rows):
    piv={}
    for arr in rows:
        a=[c%3 for c in arr]
        for j in range(len(a)):
            x=a[j]
            if not x: continue
            if j in piv:
                a=[(u-x*v)%3 for u,v in zip(a,piv[j])]
            else:
                piv[j]=[(x*v)%3 for v in a]
                break
    return len(piv)

def test_primitive():
    n=2; M=4; checked=0
    for al,u in product(range(1<<n),repeat=2):
        for beta in product(range(M),repeat=n*n):
            C=[0]*n;Y=[0]*n
            for j,k in product(range(n), repeat=2):
                a=(al>>j)&1; uk=(u>>k)&1
                b=beta[n*j+k]
                y=(b+a*chi(uk))%M
                c=(b+a)%M
                assert c%2==y%2
                assert (y//2-c//2+a*uk)%(M//2)==0
                C[j]|=c//2<<k
                Y[j]|=y//2<<k
            for t in range(1<<n):
                p=bitdot(t,u); z=matvec(C,t)^al; l=matvec(Y,t)
                if p: assert z==l
                # Arbitrary, explicitly nonlinear integer function on the observation
                f=lambda x: (x+1)**3 + 7*(((x&1)*((x>>1)&1))*t) -13
                assert chi(p)*f(z)==f(z)+(chi(p)-1)*f(l)
                q=bitdot(t,al)
                assert chi(bitdot(t,matvec(C,t)))*chi(p+q)==chi(bitdot(t,matvec(C,t)))*chi(q)+chi(bitdot(t,l))*(chi(p)-1)
                checked+=1
    print('actual n=2, M=4, all 4096 (alpha,u,beta) configurations; primitive identities:',checked)

def test_components():
    n=3; m=4
    for e in (1,3,7):
        u0=e&-e
        left=[u for u in range(1<<n) if bitdot(e,u)]
        group=list(product(range(m),repeat=n))
        parent={}
        def find(x):
            parent.setdefault(x,x)
            if parent[x]!=x:parent[x]=find(parent[x])
            return parent[x]
        for a,C in product(range(2),group):
            for u in left:
                Y=tuple((c-a*((u>>k)&1))%m for k,c in enumerate(C))
                x=find(('r',a,C));y=find(('l',u,Y));parent[x]=y
        classes=defaultdict(set)
        modulus=2 if e.bit_count()>=3 else m
        for a,C in product(range(2),group):
            s=(sum(C[j] for j in range(n) if (e>>j)&1)-a)%modulus
            classes[s].add(find(('r',a,C)))
        assert len(set.union(*classes.values()))==modulus and all(len(x)==1 for x in classes.values())
        print('full honest subchannel, one label, n=3, M=8, eta weight / components:',e.bit_count(),modulus)

def test_twist():
    m,s=5,2
    lab=[t for t in range(1<<m) if t.bit_count()<=s]
    A=[[chi(bitdot(I,J)) for J in lab] for I in lab]
    assert all(sum((-2)**h.bit_count() for h in lab if h&I==h and h&J==h)==A[i][j] for i,I in enumerate(lab) for j,J in enumerate(lab))
    assert rank3(A)==len(lab)
    print('untwisting test m=5, s=2, chirp flattening rank over F3:',rank3(A), '/',len(lab))

def test_minrank():
    n=4; C=[5,14,6,3]; al=11; labels=[t for t in range(1<<n) if t.bit_count()==2]
    H=[]; L=[]
    for u in range(1<<n):
        Y=[x^(u if (al>>j)&1 else 0) for j,x in enumerate(C)]
        H.append([chi(bitdot(t,matvec(C,t))+bitdot(t,u^al)) for t in labels])
        L.append([(chi(bitdot(t,u))-1)*chi(bitdot(t,matvec(Y,t))) for t in labels])
    residual=[[a-b for a,b in zip(h,l)] for h,l in zip(H,L)]
    assert rank3(H)==len(labels) and rank3(residual)==1 and not any(L[0])
    print('raw target coefficient rank / optimal second rank for actual chirped band:',rank3(H),rank3(residual))
def test_gate_lower():
    # Exact Fourier projection after conditioning on anchor-zero addresses; arbitrary
    # seed-dependent shares with forced equality only for modes live at shared q*.
    n=4;j=1;k=3;anchor=2
    modes=[s for s in range(1<<n) if s.bit_count()<=k and (s>>j)&1]
    out=[]
    for s in modes:
        g=[[],[]]
        for rho in range(2):
            for u in range(1<<n):
                first=0
                for eta in range(1<<(n+anchor)):
                    t=eta% (1<<n)
                    gated=bool(t & (1<<j))
                    ref=(eta*eta+s*13+rho*(not gated)*(s+eta)+s*eta*eta)%3
                    first+=(chi(bitdot(t,u))-1)*ref
                full=chi(bitdot(s,u^(rho<<j)))
                g[rho].append((full-first)%3)
        residual=[(x-y)%3 for x,y in zip(*g)]
        out.append([sum(chi(bitdot(t,u))*residual[u] for u in range(1<<n))%3 for t in modes])
    assert rank3(out)==len(modes)
    print('gated two-seed projection sanity check n_tail=4,k=3, rank (abstract quotient test):',rank3(out))

if __name__=='__main__':
    test_primitive();test_components();test_twist();test_minrank();test_gate_lower()

def test_ternary():
    M=16
    W=((1,0),(0,1),(-1,-1))
    tests=0; cuts=set(); projections=0
    for x,u,v in product(range(2),repeat=3):
        gp,gm=(u+v)%3,(-u+v)%3
        for beta in product((0,1,7,14,15),repeat=4):
            avoid=set(beta)|{(b+1)%M for b in beta}
            c=next(t for t in range(M) if t not in avoid)
            cuts.add(c)
            def lift(t): return (t-c)%M+c
            Y=[(b+x*inc)%M for b,inc in zip(beta,W[gp]+W[gm])]
            lin=lambda t: 2*(lift(t[0])-lift(t[1])-lift(t[2])+lift(t[3]))
            D,C=lin(Y)%3,lin(beta)%3
            assert (D-C)%3==x*u
            for eta in (1,2):
                d=eta*u%3
                if d:
                    assert D*eta%3==(C*eta+d*x)%3
                    projections+=1
            tests+=1
    print('ternary physical masks; two probes each with both Eisenstein coordinates; checks:',tests,'nonzero projections:',projections,'true cuts:',sorted(cuts))

if __name__=='__main__': test_ternary()
