"""Exact checks of the high-multiplicity one-symbol proposal. Python 3 only."""
from collections import Counter
from functools import reduce
from itertools import combinations as choose, combinations_with_replacement as multisets, product
from math import comb, prod, factorial
from operator import xor


def rank(rows,p):
    piv={}
    for v in rows:
        x=dict((j,a%p) for j,a in enumerate(v) if a%p)
        while x:
            i=min(x)
            if i not in piv:
                piv[i]={j:b*pow(x[i],-1,p)%p for j,b in x.items()}
                break
            a=x[i]
            for j,b in piv[i].items():
                x[j]=(x.get(j,0)-a*b)%p
                if not x[j]:
                    del x[j]
    return len(piv)


def exps(n,total,cap=None):
    for x in multisets(range(n),total):
        e=tuple(x.count(i) for i in range(n))
        if cap is None or max(e)<cap:
            yield e


def jet(alpha,v,t,p):
    if any(i<j for i,j in zip(alpha,t)):
        return 0
    return prod(comb(i,j)*pow(x,i-j,p) for i,j,x in zip(alpha,t,v))%p


def criterion(p,d,s,extras):
    """Compare unrestricted jet ranks, top constraints, and the quotient."""
    directions=[tuple(int(i==j) for i in range(s)) for j in range(s)]+extras
    terms=list(exps(s,p))
    zero=(0,)*s
    values=[[jet(t,x,zero,p) for t in terms] for x in directions]
    diffs=[[jet(t,x,b,p) for t in terms]
           for i in range(p-d,0,-1) for b in exps(s,i) for x in directions]
    full=rank(diffs,p)
    assert rank(diffs[:comb(s+p-d-1,p-d)*len(directions)],p)==full
    h=rank(diffs+values,p)-full
    rem=list(exps(s,p,d))
    I=[]
    for x,b in product(extras,exps(s,p-d,d)):
        row=[]
        for a in rem:
            if all(i>=j for i,j in zip(a,b)):
                c=tuple(i-j for i,j in zip(a,b))
                row.append(factorial(d)//prod(factorial(i) for i in c)*
                           prod(z**k for z,k in zip(x,c)))
            else:
                row.append(0)
        I.append(row)
    theta=[[prod(pow(z,k,p)*pow(factorial(k),-1,p) for k,z in zip(a,x))%p
             for a in rem] for x in extras]
    h2=s+rank(I+theta,p)-rank(I,p)
    assert h==h2
    return h


def squarezero_tests():
    for p,d in ((3,2),(5,2),(5,3),(7,5)):
        for D in (2*p-d-1,2*p-d):
            rows=list(choose(range(D),p))
            labels=list(choose(range(D),p-d))
            C=[[int(set(v)<=set(w)) for w in rows] for v in labels]
            r=rank(C,p)
            q=rank(C+[[1]*len(rows)],p)
            print("square-zero p d D dim rank raised",p,d,D,len(rows),r,q-r)
            if D==2*p-d:
                assert q-r==1
            else:
                assert r==len(rows)
    # F_9 = F_3[t]/(t^2+1), u=1+t
    def mul(z,w):
        x,y=divmod(z,3)
        c,d=divmod(w,3)
        return 3*((x*d+y*c)%3)+(y*d-x*c)%3
    a=[1]
    for _ in range(8):
        a.append(mul(a[-1],4))
    assert len(set(a))==8 and a[-1]==1
    assert rank([[int(i!=j) for j in range(4)] for i in range(4)],3)==3
    print("F9 eight distinct nonzero powers",a[:-1])


def test():
    for p,d,s,extra in [(3,2,4,[(1,1,1,1)]),(3,2,4,[(1,1,1,1),(1,2,1,1)]),
                        (5,2,6,[(1,)*6]),(5,3,7,[(1,)*7])]:
        print("p d s rows accessible_by_gap",p,d,s,len(extra)+s,criterion(p,d,s,extra))
    p=3
    inputs=list(product(range(p),repeat=4))
    labels=[tuple(int(i==j) for j in range(4)) for i in range(4)]+[(1,)*4]
    add=lambda v,w:tuple((a+b)%p for a,b in zip(v,w))
    def E(x):
        return sum(prod(a) for a in choose(x,3))%p
    def P(x):
        return tuple((a**3-E(x))%p for a in x)+(E(x),)
    def reply(x,w):
        return sum(z*y for z,y in zip(x,w))%p
    def correction(r,v):
        dE=sum(v[j]*sum(prod(c) for c in choose(r[:j]+r[j+1:],2)) for j in range(4))
        return tuple((x-dE)%p for x in P(r)[:-1])+((P(r)[-1]+dE)%p,)
    hist=Counter()
    for i,v in enumerate(labels):
        assert Counter(add(v,x) for x in inputs)==Counter(inputs)
        assert P(v)==tuple(int(i==j) for j in range(5))
        for r,w in product(inputs,product(range(2),repeat=5)):
            got=(reply(P(add(r,v)),w)-reply(correction(r,v),w))%p
            assert got==w[i]
    for r in inputs:
        hist[rank([correction(r,v) for v in labels],p)]+=1
    print("all target-seed-database checks",81*5*32,"local bank ranks",sorted(hist.items()))
    for p in (3,5,7,11,101):
        for d in (2,p-1):
            k=2*p-d
            assert comb(k,p)%p==1
            assert all(comb(k-j,p-j)%p==0 for j in range(1,p-d+1))
    print("symmetric gaps p=3,5,7,11,101 at d in {2,p-1}")


def frequency(p,d,n,A):
    """By character projection, degree p splits into independent frequency blocks."""
    parts={}
    for entry in multisets(A,p):
        parts.setdefault(reduce(xor,entry,0),[]).append(entry)
    found=[]
    for b in range(1<<n):
        if b in A:
            found.append(b)
            continue
        if b not in parts:
            continue
        family=parts[b]
        rows={}
        for j,w in enumerate(family):
            for e in choose(w,p-d):
                rows.setdefault(e,[0]*len(family))[j]+=1
        rr=list(rows.values())
        if rank(rr,p)<rank(rr+[[1]*len(family)],p):
            found.append(b)
    return found


if __name__=="__main__":
    test()
    squarezero_tests()
    for p,d,n,k in [(3,2,3,1),(3,2,4,2),(3,2,5,2),(5,2,4,2),(5,2,4,3)]:
        A=[i for i in range(1<<n) if i.bit_count()<=k]
        Z=frequency(p,d,n,A)
        print("sign dictionary p d n k width accessible",p,d,n,k,len(A),len(Z))
        if (2**(k+1)-1)*(d-1)<2*p-d:
            assert Z==A
        if k*p<n:
            assert (1<<n)-1 not in Z
        if p==5 and k==3:
            assert len(Z)==16
