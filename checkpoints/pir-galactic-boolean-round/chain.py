"""Formal ANF verification of the two-selector / six-variable pass."""
from math import comb

def toggle(P,item):
    if item in P:
        P.remove(item)
    else:
        P.add(item)

def mul(P,Q):
    R=set()
    for a in P:
        for b in Q:
            toggle(R,a|b)
    return R

def product(Ps):
    ans={0}
    for W in Ps: ans=mul(ans,W)
    return ans

def bits(v):
    while v:
        x=v&-v
        v-=x
        yield x

d=6
Z=(1<<d)-1
keys=sorted([j for j in range(64) if j.bit_count()<=2])
width=len(keys)
def cell(level,sub):
    return 1<<(d+level*width+keys.index(sub))

def shift(P,active):
    # A table coordinate is W_j[U]+z^U when its selector is active.
    # Masks and original variables are independent formal Boolean bits.
    out=set()
    for t in P:
        parts=[]
        for b in bits(t):
            k=b.bit_length()-1-d
            v={b}
            if k>=0:
                j,i=divmod(k,width)
                if j in active: v.add(keys[i])
            parts.append(v)
        out^=product(parts)
    return out

def first():
    # Base list of the independent six-variable check in the previous round.
    seed = """12 13 46 56
12 23 46 56
12 34 16 56
12 34 36 56
12 24 36 56
12 35 26 46
12 34 46 56
12 35 36 46
13 24 16 56"""
    P=set()
    for r in range(5):
        def pos(b):
            return (int(b)-1+r)%5 if b!='6' else 5
        for row in seed.splitlines():
            term=0
            for i,j in row.split():
                term|=cell(0,(1<<pos(i))|(1<<pos(j)))
            toggle(P,term)
    assert len(P)==45
    return P

def later(G,level):
    K=set()
    for term in G:
        a=term&Z
        t=term^a
        if a.bit_count()<=2:
            t|=cell(level,a)
        else:
            assert a.bit_count()==3 and level==1
            for b in bits(a):
                t|=cell(level,b)
        toggle(K,t)
    return K

def trial():
    P=[]
    G={Z}
    for j,t in enumerate((3,2,0)):
        K=first() if j==0 else later(G,j)
        # A step only touches old rows and the fresh one.
        assert not any(k>>(d+(j+1)*width) for k in K)
        P.append(K)
        G=G^shift(K,{j})
        r=max((k&Z).bit_count() for k in G)
        print("step",j+1,"sent polynomial terms",len(K),
              "residual terms",len(G),"z-degree",r)
        assert r<=t
    P.append(G)
    assert all(not (t&Z) for Pi in P for t in Pi)
    selected=(3,2,1)
    Q={}
    for v,y in zip(P,(3,2,1,0)):
        active={j for j,U in enumerate(selected) if U&y==U}
        Q[y]=shift(v,active)^({Z} if y==3 else set())
    coeff=[Q[0],Q[0]^Q[1],Q[0]^Q[2]]
    for v,y in zip(P,(3,2,1,0)):
        active={j for j,U in enumerate(selected) if not (U&~y)}
        F=shift(v,active)^coeff[0]
        for i in range(2):
            if y>>i&1:F^=coeff[1+i]
        assert F==({Z} if y==3 else set())
    print("selector masks",selected,"width",3*width,"Q terms",list(map(len,coeff)))
    print("formal identity for every 6-bit z and every 66-bit W passed")
    assert Q[0]^Q[1]^Q[2]^Q[3]==set()

def rank(u):
    piv={}
    for x in u:
        while x:
            b=x.bit_length()
            if b not in piv:
                piv[b]=x
                break
            x^=piv[b]
    return len(piv)

def triangular():
    total=0
    for h in range(1,10):
        for k in range(1,h+1):
            U=sorted([i for i in range(1,1<<h) if i.bit_count()<=k],
                     key=lambda i: (-i.bit_count(),i))
            rows=[sum((s&x==s)<<j for j,s in enumerate(U)) for x in U+[0]]
            assert all(r and not (r&((1<<j)-1)) and (r>>j)&1
                       for j,r in enumerate(rows[:-1]))
            assert rows[-1]==0 and rank(rows)==len(U)
            total+=1
    print("triangular schedules",total)
    for a in (16,64,256,1024,4096):
        # Exact recurrence from Proposition 7.14, then elementary steps.
        t=1<<a
        R=0
        while t:
            R+=1
            t=0 if t<=2 else t-max(t//8,1)
        ans=[]
        for k in (1,2,3,None):
            if k is None: h=R.bit_length()
            else:
                l,h=0,R
                while h-l>1:
                    b=(l+h)//2
                    if sum(comb(b,j) for j in range(1,k+1))>=R:h=b
                    else:l=b
            ans.append(h)
        print("log2 z width",a,"steps",R,"minimal selector sizes",ans)

def separation():
    # P(y,W)+P(y,W+y)=all(y) with degree r controls.
    for r in (1,2,3):
        m=2*r+1
        full=(1<<m)-1
        def maj(y,W):
            return sum(not (S&~W) and not ((full^S)&~(W^y))
                       for S in range(1<<m) if S.bit_count()>r)&1
        for y in range(1<<m):
            for W in range(1<<m):
                assert maj(y,W)^maj(y,W^y)==(y==full)
        print("actual functions over formal flow cap",m,r+1,"pairs",1<<(2*m))

if __name__=="__main__":
    trial()
    triangular()
    separation()
