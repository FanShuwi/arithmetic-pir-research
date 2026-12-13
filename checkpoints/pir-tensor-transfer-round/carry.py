"""Exact tests for the obstruction, using only CPython integer operations."""
from itertools import product, permutations
from math import comb
from fractions import Fraction
from random import Random
from collections import Counter

def linear_basis(rows):
    piv = {}
    for x in rows:
        while x:
            j = x.bit_length() - 1
            if j not in piv:
                piv[j] = x
                break
            x ^= piv[j]
    return tuple(piv.values())

def span(rows):
    S = [0]
    for x in rows:
        S += [v^x for v in S]
    return S

def dot(x,y):
    return (x&y).bit_count() & 1

def xs(vals):
    a = 0
    for b in vals:
        a ^= b
    return a

def matmul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)

def carry_cycle():
    mats = []
    for u in range(2):
        mats.append(tuple(tuple(sum((2 if x else 5)*(2 if y else 5)
                        for x,y in product(range(2),repeat=2) if x+y+c == u+2*d)
                        for d in range(2)) for c in range(2)))
    norms = [max(map(sum,matmul(a,b))) for a,b in product(mats,repeat=2)]
    assert max(norms)==805
    print('step matrices',mats,'ordered pair norms',norms)
    total = 0
    for n in range(2,11):
        M=(1<<n)-1
        l=(4*(n+1))//29
        assert max(comb(n,r)*4**r*25**(n-r) for r in range(n+1))==comb(n,l)*4**l*25**(n-l)
        mlist=[d for d in range(M+1) if d.bit_count()<=l]
        cnt=Counter((x+y)%M for x in mlist for y in mlist)
        def pol(j):
            return 2**j.bit_count()*5**(n-j.bit_count())
        for t in range(M):
            z=((1,0),(0,1))
            for j in range(n):
                z=matmul(z,mats[(t>>j)&1])
            trace=z[0][0]+z[1][1]
            true=sum(pol(x)*pol((t-x)%M) for x in range(M+1))
            true+=pol(t)*pol(M)
            # At zero, (M,M) would require a carry 2 and is not counted.
            assert true==trace
            assert cnt[t]*4**l*25**(n-l)<=trace<=2*805**(n//2)*29**(n%2)
            total+=1
    print('all cyclic residues checked, n=2..10',total)

def gf(n):
    modulus={2:7,3:11,4:19,5:37,6:67,7:131,8:283}[n]
    q=1<<n
    def mul(x,y):
        z=0
        while x:
            if x&1: z^=y
            y<<=1
            if y>=q: y ^= modulus
            x>>=1
        return z
    def power(x,k):
        v=1
        while k:
            if k&1: v=mul(v,x)
            x=mul(x,x)
            k>>=1
        return v
    assert all(power(x,q-1)==1 for x in range(1,q))
    return mul,power

def gfrank(M,mul,power,q):
    A=[row[:] for row in M]
    r=0
    for j in range(len(A[0])):
        for i in range(r,len(A)):
            if A[i][j]: break
        else: continue
        A[i],A[r]=A[r],A[i]
        z=power(A[r][j],q-2)
        A[r]=[mul(z,b) for b in A[r]]
        for t in range(r+1,len(A)):
            c=A[t][j]
            if c: A[t]=[b^mul(c,d) for b,d in zip(A[t],A[r])]
        r+=1
    return r

def affine(n,rng):
    q=1<<n
    while True:
        S=span(rng.sample(range(1,q),n))
        if len(set(S))==q: break
    b=rng.randrange(q)
    return [b^x for x in S]

def moment_rank():
    rng=Random(1212)
    checks=0
    for n,l in [(4,1),(5,2),(6,2)]:
        mul,power=gf(n)
        q=1<<n
        rr=[d for d in range(q) if d.bit_count()<=l]
        powers=[sum(1<<x for x in range(q) if x&d==d) for d in rr]
        mult=[[(p&w) for w in powers] for p in powers]
        for e in range(q):
            phi=affine(n,rng)
            a=[power(x,e) for x in phi]
            F=[[xs(a[x] for x in range(q) if u>>x&1) for u in row] for row in mult]
            G=[[int(r+s+e>0 and not (r+s+e)%(q-1)) for s in rr] for r in rr]
            rank=gfrank(F,mul,power,q)
            assert rank==gfrank(G,mul,power,q)
            binary=[sum(((a[x]>>j)&1)<<x for x in range(q)) for j in range(n)]
            rb=len(linear_basis(sum(dot(w,p)<<j for j,p in enumerate(row)) for w in binary for row in mult))
            assert rb<=n*rank
            checks+=1
    print('affine-chart equality of ranks and binary restriction',checks)

def permutations_check():
    n=3
    q=1<<n
    mul,power=gf(n)
    addrs=[]
    for cols in permutations(range(1,q),n):
        v=span(cols)
        if len(set(v))!=q: continue
        for t in range(q):
            addrs.append(tuple(t^x for x in v))
    valid=set(addrs)
    assert len(valid)==1344
    def move(x,z):
        if x==0: return z
        w=mul(z,power(x,q-2))
        # Invertible affine, genuinely mixes Frobenius powers; T(1) != 0.
        h=span((3,6,4))[w]^1
        return mul(x,h)
    for i in range(q):
        assert {tuple(move(g[i],z) for z in g) for g in addrs} == valid
    bad={tuple(z^g[1] for z in g) for g in addrs}
    assert len(bad)*q==len(valid)
    assert all(g[1]==0 for g in bad)
    print('AGL(3,2) permutations',len(valid)*q,'bad near-solution support',len(bad),'of',len(valid))

def triangular():
    # Tiny code test with nonlinear right labels. Greedy choices are
    # recomputed at each step from the full subspace, without common g.
    n=5
    q=1<<n
    basis=[(1<<q)-1]+[sum(((x>>i)&1)<<x for x in range(q)) for i in range(n)]
    code=span(basis)
    picked=[]
    history=[]
    for label in (0,1,2,4,8):
        off=label^16
        row=1<<off
        kernel=[g for g in code if all(dot(row,g&h)==0 for h in basis)]
        assert len(kernel)==len(code)//2
        g=next((v for v in code if v>>label&1 and all(v in old and not (v>>j&1) for j,old in history)),None)
        if g is None: break
        h=next(v for v in kernel if v>>label&1)
        picked.append((label,row,g&h))
        history.append((label,kernel))
    assert len(picked)>=3
    for j,(label,row,w) in enumerate(picked):
        assert w>>label&1 and all(not (a>>label&1) for _,_,a in picked[j+1:])
        assert all(dot(row,a)==0 for _,_,a in picked[j:])
    Z=span(w for _,_,w in picked)
    assert len(set(Z))==2**len(picked)
    for u in range(len(Z)):
        for v in range(u):
            j=((u^v)&-(u^v)).bit_length()-1
            i,row,_=picked[j]
            assert not dot(row,Z[u]^Z[v]) and ((Z[u]^Z[v])>>i)&1
    print('triangular private directions',len(picked),'distinct right strings forced',len(Z))

if __name__=='__main__':
    carry_cycle()
    moment_rank()
    permutations_check()
    triangular()
