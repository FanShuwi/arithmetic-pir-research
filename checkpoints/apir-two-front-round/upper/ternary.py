"""Characteristic-two paired ternary probes and blank filling, exact F4 arithmetic."""
from itertools import product
from collections import Counter
from check import K, solve


def system(H,R):
    # d=1, d'=2. Work over the prime subfield.
    seq=list(product(range(R+1),repeat=H))
    allowed=[w for w in seq if w.count(0)<=2]
    small=[s for s in seq if sum(s.count(v)%3!=0 for v in range(1,R+1))<=1]
    rows=[[int(all(not x or x==y for x,y in zip(s,w))) for w in allowed]+[int(not any(s))]
          for s in small]
    ans,rank=solve(rows,2)
    W=[w for w,a in zip(allowed,ans) if a]
    # Rebuild all marginal counts in the opposite order.
    c=Counter()
    for w in W:
        for s in product(*([0,x] if x else [0] for x in w)):
            c[s]+=1
    assert all(c[s]%2==int(not any(s)) for s in small)
    print("H R variables rank support marginals",H,R,len(allowed),rank,len(W),len(small))
    return W


def filler(k):
    if not k:return [()]
    s=k+2
    rows=[]
    words=list(product(range(k+1),repeat=s))
    for x in product((0,1),repeat=k):
        for slot in range(-1,s):
            for val in range(1,2 if slot==-1 else k+1):
                a=[]
                for w in words:
                    a.append(int(all((w[j]==val if j==slot else (w[j]==0 or x[w[j]-1]))
                                     for j in range(s))))
                rows.append(a+[int(slot==-1 and all(x))])
    coeff,_=solve(rows,2)
    return [w for w,v in zip(words,coeff) if v]


def pair():
    f=K(2,[1,1]); f.verify()
    root=[1,2,3]
    assert f.mul(2,2)==3 and f.mul(2,3)==1
    ncase=0
    for a,b,u,v in product((1,2),(1,2),range(3),range(3)):
        for k in (1,2):
            old=(a*u+b*v)%3
            test=(a*u-b*v)%3
            freq=(a*(1+k)%3,b*(1-k)%3)
            assert freq.count(0)==1
            assert f.mul(root[old],root[k*test%3])==root[(freq[0]*u+freq[1]*v)%3]
            ncase+=1
    print('paired physical characters, nonzero steps checked',ncase)
    H=4; R=3
    W=system(H,R)
    fillers=[filler(i) for i in range(3)]
    # Compute by independent formal expansion in mask errors. v_j each in mu_3.
    # Exponents pack in base 3. Check every low order, and direct evaluation
    # on a full set of probe vectors in one nontrivial mask instance.
    steps=[]
    for w in W:
        blank=[i for i,j in enumerate(w) if not j]
        for word in fillers[len(blank)]:
            term=[(j-1,i) for i,j in enumerate(w) if j]
            term += [(k+R,blank[v-1]) for k,v in enumerate(word) if v]
            steps.append(term)
    n=R+4
    def pad(k):
        return [[(1+7*i+3*j+k+(i*j)%3)%4 for i in range(H)] for j in range(n)]
    walsh=[]
    for bits in product(range(2),repeat=H):
        for k in range(3):
            B=pad(k)
            out=Counter()
            for term in steps:
                for s in range(1<<len(term)):
                    f0=[0]*n; val=1
                    for r,(j,i) in enumerate(term):
                        if s>>r&1:
                            f0[j]=(f0[j]+1)%3
                            val=f.mul(val,B[j][i])
                        else:
                            val=f.mul(val,bits[i])
                    out[tuple(f0)]^=val
            assert out[(0,)*n]==int(all(bits))
            assert all(not a for freq,a in out.items() if sum(bool(x) for x in freq)==1)
            walsh.append((bits,k,[(t,v) for t,v in out.items() if v]))
    bits,k,w=max(walsh,key=lambda row:len(row[2]))
    assert w
    B=pad(k)
    count=0
    for v in product(range(3),repeat=n):
        y=[[B[j][i]^f.mul(root[-v[j]%3],bits[i]) for i in range(H)] for j in range(n)]
        a=0
        for term in steps:
            x=1
            for j,i in term:
                x=f.mul(x,f.mul(root[v[j]],y[j][i]))
            a^=x
        c=0
        for h,z in w:
            c^=f.mul(root[sum(i*j for i,j in zip(h,v))%3],z)
        assert a==c
        count+=1
    print("slot terms / center-pad tests / peak surviving support count / direct F4 probe points",
          len(steps),len(walsh),len(w),count)


if __name__=='__main__':
    assert __debug__
    pair()
