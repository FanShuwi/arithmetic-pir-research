"""Exact Singer tests. Pure Python, no optional solver, deterministic."""
from collections import Counter
from itertools import combinations


def profile(w, k, r, cap=6, full=True):
    M = (1 << w)-1
    E = [e for e in range(1, M) if e.bit_count() <= k]
    # All nonempty mask supports, with 2=red, 1=regular, 0=forbidden.
    table = bytearray([0] * M)
    for s in range(M):
        table[s] = 2 if not s else int((M-s).bit_count() <= r)
    m = len(E)
    lookup = bytearray(1 << m)
    bysize = [[] for _ in range(m+1)]
    for e in range(1, 1 << m):
        lo = e & -e
        lookup[e] = (lookup[e ^ lo]+E[lo.bit_length()-1]) % M
        if table[lookup[e]]: bysize[e.bit_count()].append(e)
    for i in range(1, len(lookup)): lookup[i] = table[lookup[i]]
    print(f"w={w} k={k} r={r} m={m} red={lookup.count(2)} ordinary={lookup.count(1)}")
    if full:
        # For the largest surviving degree only top faces can contribute.
        for t in range(cap+1,m+1):
            piv = {}
            for I in bysize[t]:
                row = set()
                s = I
                while s:
                    lo = s & -s
                    if lookup[I ^ lo] != 1: row.add(I ^ lo)
                    s ^= lo
                while row:
                    high = max(row)
                    if high in piv: row ^= piv[high]
                    else:
                        piv[high] = row
                        break
            print("degree",t,"top rank",len(piv),"/",len(bysize[t]))
            assert len(piv)==len(bysize[t])
    # Lower layers together. Keep witnesses if the system is feasible.
    piv = {}
    cols = []
    for t in range(1, min(cap,m)+1):
        for I in bysize[t]:
            row = set()
            J = I
            while J:
                J = (J-1)&I
                if lookup[J]!=1: row.add(J)
            u = 1<<len(cols)
            cols.append(I)
            while row:
                top = max(row,key=lambda x:(x.bit_count(),x))
                if top in piv:
                    a, b = piv[top]
                    row ^= a
                    u ^= b
                else:
                    piv[top] = row,u
                    break
    print("through degree",cap,"rank",len(piv),"/",len(cols),"feasible",0 in piv)
    if 0 not in piv: return None
    assert piv[0][0] == {0}
    f = [I for p,I in enumerate(cols) if piv[0][1]>>p & 1]
    g = Counter()
    for I in f:
        J = I
        while J:
            g[J]+=1
            J=(J-1)&I
    g = [J for J in g if g[J]&1]
    A=lambda J: tuple(e for p,e in enumerate(E) if J>>p&1)
    print("R",list(map(A,f)))
    print("L",list(map(A,g)))
    assert len(f)%2==1 and all(lookup[J] for J in g)
    assert {J for J in g if lookup[J]==2}=={I for I in f if lookup[I]==2}
    return list(map(A,g)),list(map(A,f))


def check_real(w,k,r,ans,modulus):
    # Actual binary mask assignments via a subfield-compatible basis.
    M = (1<<w)-1
    def mul(a,b):
        out=0
        while b:
            if b&1: out^=a
            b>>=1
            a<<=1
            if a>M: a^=modulus
        return out
    exp=[1]
    for _ in range(M): exp.append(mul(exp[-1],2))
    assert exp[-1]==1 and len(set(exp[:-1]))==M
    E={e for e in range(1,M) if e.bit_count()<=k}
    orbit=[]
    while E:
        e=min(E)
        chain=[]
        while e in E:
            E.remove(e)
            chain.append(e)
            e=e*2%M
        o=len(chain)
        v=[exp[(j*M)//((1<<o)-1)] for j in range(o)]
        assert len({xor(v,j) for j in range(1<<o)})==1<<o
        orbit.append((chain,v))
    m=sum(len(t) for t,_ in orbit)
    def power(x,d):
        z=1
        while d:
            if d&1: z=mul(z,x)
            x=mul(x,x)
            d>>=1
        return z
    def mask(y):
        Y={}
        for t,v in orbit:
            c=xor(v,y)
            y>>=len(t)
            for e in t:
                Y[e]=c
                c=mul(c,c)
            assert c==Y[t[0]]
        return Y
    def vec(x):
        return {e:power(x,e) for t,_ in orbit for e in t}
    vals = [vec(x) for x in range(M+1)]
    def row(f,x,Y):
        a=0
        for I in f:
            u=power(x,(-sum(I))%M)
            for e in I: u=mul(u,Y[e])
            a^=u
        return a
    # Every actual shift, also t=0. For w=5 the seed count is 2^15.
    terms=0
    for y in range(1<<m):
        Y=mask(y)
        for x in range(M+1):
            Z={e:Y[e]^v for e,v in vals[x].items()}
            assert row(ans[0],x,Y)^row(ans[1],x,Z)==int(bool(x))
            terms+=1
    print("physical masks times inputs",terms,"all correct")


def xor(v,j):
    a=0
    for p,b in enumerate(v):
        if j>>p & 1:a^=b
    return a


def naive(w,k,r):
    # Unreduced truth-table rank test on all point-monomial rows per mask.
    keys=[e for e in range(1,1<<w) if e.bit_count()<=k]
    B=[e for e in range(1<<w) if e.bit_count()<=r]
    M=1<<len(keys)
    piv={}
    ok=True
    for x in range(1<<w):
        v=sum(1<<j for j,e in enumerate(keys) if (e&x)==e)
        d=sum(1<<j for j,e in enumerate(B) if (e&x)==e)
        for y in range(M):
            a=(int(bool(x))|(d<<(1+len(B)*y))|(d<<(1+len(B)*(M+(y^v)))))
            while a:
                j=a.bit_length()-1
                if j==0:return False
                if j not in piv:
                    piv[j]=a
                    break
                a^=piv[j]
    return True


if __name__=='__main__':
    for param in ((3,1,0),(3,1,1),(3,2,0),(3,2,1),(4,1,1),(4,1,2)):
        res=profile(*param)
        ok=naive(*param)
        print('naive',param,ok)
        assert bool(res)==ok
    ans=profile(5,2,1,2,False)
    check_real(5,2,1,ans,37)
    assert profile(6,2,1,6) is None
