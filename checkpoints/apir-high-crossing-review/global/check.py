"""Exact local and column tests for full-offset shallow re-use. No communication asymptotics inferred."""
from itertools import product, combinations
from math import prod

def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]-a[1]*b[1])
def scale(c,a): return (c*a[0],c*a[1])
def root(ell,e): return [((1,0),(-1,0)),((1,0),(0,1),(-1,-1))][ell-2][e%ell]
def choose_cut(mask,M): return next(i for i in range(M) if all(i not in (v,(v+1)%M) for v in mask))
def lift(x,c,M): return x+M*(x<c)
def dot(a,b): return sum(x*y for x,y in zip(a,b))

def two_stages():
    M=128; w=7
    counts={}; flag_changed={}
    for ell in (2,3):
        f=ell-1
        total=0; flagged=0
        for gamma,g1,g2,case in product(range(2),range(ell),range(ell),range(5)):
            e1=root(ell,g1);e2=root(ell,g2)
            selected=([2,3],[5,7],[0,1],[M-1,0],[11,15])[case][:f]
            dummy=([0,4],[0,1,3],[2,3],[1,2],[1,3,5])[case]
            c=choose_cut(selected+dummy,M)
            csmall=choose_cut(selected,M)
            flagged+=sum((x<c)!=(x<csmall) for x in selected)
            y=[(b+gamma*e)%M for b,e in zip(selected,e1)]
            if f==1: y.append(0)
            A1=mul(tuple(lift(y[i],c,M) if i<f else 0 for i in range(2)),e2)
            # Second layer probes the retained raw bits and exactly the global flags.
            right_labels=[];weights=[]
            for j,beta in enumerate(selected):
                for h in range(w+1):
                    right_labels.append(((beta>>h)&1) if h<w else int(beta<c))
                    weights.append(((1<<h),0) if j==0 else (0,(1<<h)))
            newbeta=[[(11+13*case+5*j+17*i)%M for i in range(f)] for j in range(len(right_labels))]
            masks=[b for row in newbeta for b in row]+[0,2,4]
            assert 2*len(masks)<M
            c2=choose_cut(masks,M)
            A2=B2=(0,0)
            for label,coef,betas in zip(right_labels,weights,newbeta):
                yy=[(beta+label*e2[i])%M for i,beta in enumerate(betas)]
                q=tuple(lift(yy[i],c2,M) if i<f else 0 for i in range(2))
                r=tuple(lift(betas[i],c2,M) if i<f else 0 for i in range(2))
                A2=add(A2,neg(mul(coef,q)));B2=add(B2,mul(coef,r))
            assert add(A1,add(A2,B2))==scale(gamma,mul(e1,e2))
            total+=1
        assert flagged
        counts[ell]=total;flag_changed[ell]=flagged
    print("full-query 2-layer integer transfers",counts,"raw flags differing from subset cut, aggregated cases",flag_changed)

def small_coefficients():
    n=4;d=2; masks=range(1<<n)
    coeff={s:(-1 if s%3==1 else 1)*(1+s) for s in masks if s.bit_count()<=d}
    val=lambda i:sum(a for s,a in coeff.items() if s&i==s)
    extracted={s:sum((-1)**(s.bit_count()-u.bit_count())*val(u) for u in masks if u&s==u) for s in coeff}
    assert extracted==coeff
    branches={}
    for ell in (2,3):
        count=0
        for i,al in product(masks,masks):
            u=i^al; total=(0,0)
            for s,c in extracted.items():
                coords=[j for j in range(n) if s>>j&1]
                h=(0,0)
                for t in product(range(ell),repeat=len(coords)):
                    exp=sum(tt*(((u>>j)&1)-(1-((al>>j)&1))) for tt,j in zip(t,coords))
                    h=add(h,root(ell,exp))
                total=add(total,scale(c*ell**(d-len(coords)),h))
            assert total==(ell**d*val(i),0)
            branches[ell,i,al]=total[0]; count+=1
        print("native coefficient Mobius expansion and full branch root identity",ell,count)
    c3=pow(3**d,-1,2**d);c2=(1-c3*3**d)//(2**d)
    count=0
    for i,b2,b3,p in product(masks,masks,masks,(2,3,5,7,11)):
        assert (c2*branches[2,i,b2]+c3*branches[3,i,b3]-val(i))%p==0
        count+=1
    print("coprime scale decoding, all independent initial masks",count)
def middle_anchor():
    n=5;r=1;h=2
    def sign(b,x):return 1 if b==0 and x==1 else (-1 if b==1 and x==0 else 0)
    def db(z):
        return prod(sign((z>>(2*j))&1,(z>>(2*j+1))&1) for j in range(h))*(3-8*((z>>4)&1))
    target=0b01010; checks=0
    for ell,i in product((2,3),(target,target+16)):
        middle=0
        for S in range(1<<n):
            D=lambda z:prod((-1)**((z>>j)&1) if (S>>j)&1 else ((ell-1) if (z>>j)&1 else 1) for j in range(n))
            coeff=sum(db(z)*D(z) for z in range(1<<n))
            if any(((S>>(2*j))&3) not in (1,2) for j in range(h)):
                assert coeff==0
            if r<S.bit_count()<n-r:
                middle+=coeff*prod((ell-1 if not (i>>j)&1 else -1) for j in range(n) if S>>j&1)
            checks+=1
        assert middle==ell**n*db(i)
    print("antisymmetric paired-anchor integer support/branch checks",checks)

if __name__=="__main__":
    two_stages();small_coefficients();middle_anchor()
