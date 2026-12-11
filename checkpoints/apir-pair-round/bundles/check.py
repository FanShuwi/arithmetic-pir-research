"""Exhaustive honesty/graph check on the archived four-record trit lowering."""
from itertools import product
from fractions import Fraction
from collections import Counter

SITES = list(product(range(4), repeat=3))
SITE_ID = {x:t for t,x in enumerate(SITES)}
LABEL = list(product(range(2), repeat=2))
M = len(LABEL)
G = len(SITES)


def endpoint(x, bits):
    return tuple((a+b)%4 for a,b in zip(x,(1,*bits)))


def native(mom, i, z):
    e,s,t = mom
    p = s if z[0] else e-s
    q = t if z[1] else e-t
    h = (2*e-p-q)%3
    return (e - 2*h + ((i[0]==z[0])+(i[1]==z[1]))*h) % 3


def child_data():
    rows = []
    for i,bits in enumerate(LABEL):
        ends = []
        for x in SITES:
            y = endpoint(x,bits)
            cut = next(c for c in range(4) if all(not k or (a+c)%4!=3 for a,k in zip(x,(1,*bits))))
            l = tuple((a+cut)%4 for a in x)
            r = tuple((a+cut)%4 for a in y)
            A = [(-native(l,bits,z))%3 for z in LABEL]
            B = [native(r,bits,z) for z in LABEL]
            assert all((a+b)%3 == int(i==z) for z,(a,b) in enumerate(zip(A,B)))
            # In F3[j]/(j²+1) the coefficients A+θ and B-θ have a nonzero
            # second coordinate even if a canonical endpoint component vanished.
            assert all((a,1)!=(0,0) and (b,2)!=(0,0) for a,b in zip(A,B))
            ends.append((SITE_ID[y],A,B,cut))
        assert len({e[0] for e in ends})==G
        rows.append(ends)
    return rows


class UF:
    def __init__(self,n):
        self.parent = list(range(n))
    def get(self,x):
        while self.parent[x]!=x:
            self.parent[x] = self.parent[self.parent[x]]
            x=self.parent[x]
        return x
    def join(self,x,y):
        self.parent[self.get(y)]=self.get(x)


def branches(i,x,y,cut,j,u,v,h):
    if h==1: return 0,0
    # Each role's branch may depend on true outer AND inner edges. It is
    # selected by the client; no partner information goes to the server.
    return (i+j+cut+x[0]*u[1]+y[2]*v[0])%2,(i+2*j+y[0]*u[2]+x[1]*v[2])%2


def component_test(rows,h,dense):
    Lcounts = {}
    Rcounts = {}
    detours = 0
    for j,inner_target in enumerate(LABEL):
        for u in SITES:
            v = endpoint(u,inner_target)
            by_colour=[[] for _ in LABEL]
            for i in range(M):
                for xidx,x in enumerate(SITES):
                    yidx,A,B,c=rows[i][xidx]
                    y=SITES[yidx]
                    left,right=branches(i,x,y,c,j,u,v,h)
                    by_colour[i].append((h*xidx+left,h*G+h*yidx+right,xidx,yidx,A,B))
            for z in range(M):
                uf=UF(2*h*G)
                for i in range(M):
                    if i==z: continue
                    for a,b,_,_,A,_ in by_colour[i]:
                        if dense or A[z]:
                            uf.join(a,b)
                for a,b,xidx,yidx,A,B in by_colour[z]:
                    if uf.get(a)==uf.get(b):
                        detours+=1
                        if dense or A[z]:
                            Lcounts.setdefault((z,xidx,u),set()).add(j)
                        if dense or B[z]:
                            Rcounts.setdefault((z,yidx,v),set()).add(j)
    tot=(M*G)**2
    print("channels per role",h,"F9 gauge" if dense else "raw F3",
          "detoured honest edges",str(Fraction(detours,tot)),
          "max forced inner units at a single site L,R",
          max(map(len,Lcounts.values()), default=0), max(map(len,Rcounts.values()), default=0),
          "out of",M)


def integer_component_count(rows):
    # No selected channels: exhibit the three-edge detour for each target,
    # including when the displayed dyadic roots wrap.
    count=wrap=0
    for z,(z0,z1) in enumerate(LABEL):
        a,b,c=(1-z0,z1),(1-z0,1-z1),(z0,1-z1)
        for x in SITES:
            y1=endpoint(x,a)
            x2=tuple((a-b)%4 for a,b in zip(y1,(1,*b)))
            end=endpoint(x2,c)
            assert end==endpoint(x,(z0,z1)) and endpoint(x2,b)==y1
            assert (z0,z1) not in (a,b,c)
            count+=1;wrap+=any(t<s for s,t in zip(x,end))
    print("explicit three-edge detours on all target edges:",count,"wrapped:",wrap)


def forced_cuts():
    # Minimal native fixture, r=3, true target 11, m=4.
    for chosen in (1,3):
        forbidden=[0]+[c for c in (1,2,3) if c!=chosen]
        x=tuple(3-f for f in forbidden)
        y=endpoint(x,(1,1))
        valid=[c for c in range(4) if all((a+c)%4!=3 for a in x)]
        assert valid==[chosen]
        left=tuple((a+chosen)%4 for a in x)
        right=tuple((a+chosen)%4 for a in y)
        pair=((-native(left,(1,1),(1,1)))%3,native(right,(1,1),(1,1)))
        assert pair==((0,1) if chosen==1 else (1,0))
        print("unique genuine cut",chosen,"outer addresses",x,y,"diagonal shares",pair)
    for r in (3,4,7,8,15,16,31,32):
        m=1<<r.bit_length()
        bad={0}|{c for c in range(m) if ((m-1+c)%m)%3==1}
        assert len(bad)<=r
        good=set(range(m))-bad
        assert good and all(((m-1+c)%m)%3!=1 for c in good)
    print("extended full-period cut calibration passed at eight boundary ranks")


def full_raw_tensor_check():
    # F9 arithmetic, j²=-1; use the archived four-mask lowering.
    def add(a,b): return ((a[0]+b[0])%3,(a[1]+b[1])%3)
    def mul(a,b): return ((a[0]*b[0]-a[1]*b[1])%3,(a[0]*b[1]+a[1]*b[0])%3)
    def scale(c,a): return ((c*a[0])%3,(c*a[1])%3)
    def power(a,t):
        out=(1,0)
        for _ in range(t): out=mul(out,a)
        return out
    def squarefree(c):
        coeff=[]
        for mask in range(16):
            alpha=(0,0);zeta=(0,0)
            for b,e in enumerate(((1,0),(1,0),(0,1),(0,1))):
                alpha=add(alpha,scale(int(not(mask>>b&1)),e))
                zeta=add(zeta,scale(c,e))
            v=add(scale(c,alpha),scale(-1,zeta))
            value=(c if mask==15 else 0,0)
            for t in (5,7):
                value=add(value,scale(2,mul(power(alpha,8-t),power(v,t))))
            coeff.append(value[0])
        for b in range(4):
            for mask in range(16):
                if mask>>b&1:
                    coeff[mask]=(coeff[mask]-coeff[mask^(1<<b)])%3
        assert all(c==0 for mask,c in enumerate(coeff) if mask.bit_count()>2)
        return coeff
    cols=list(product((0,1),repeat=4))
    sign=[(-1)**sum(z) for z in cols]
    assert sign[0]==1
    tests=0
    for value in (0,3):
        for cut in range(30):
            q=(cut+value)%32
            for key in (0,1):
                raw=sum((-1)**tail.bit_count()*q for tail in range(8) if not(tail&key))
                assert raw==0
            coeff=squarefree(q%3)
            if cut==0: assert not any(coeff)
            for mask,c in enumerate(coeff):
                if mask.bit_count()>2: continue
                chosen=[b for b in range(4) if mask>>b&1]
                for key in product((0,1),repeat=len(chosen)):
                    total=sum(c*v for z,v in zip(cols,sign) if tuple(z[b] for b in chosen)==key)
                    assert total==0
                    tests+=1
    print("native four-block annihilator: physical 4096-record pool, 16 real support columns,",
          tests,"all-cut row restrictions checked on the two homogeneous sites; target 1")

if __name__=="__main__":
    full_raw_tensor_check()
    forced_cuts()
    rows=child_data()
    hist=Counter(a for i,edges in enumerate(rows) for _,A,_,_ in edges for z,a in enumerate(A) if i!=z)
    print("all physical edges",M*G,"native off-target left coefficients mod 3",dict(sorted(hist.items())))
    integer_component_count(rows)
    for h,dense in product((1,2),(False,True)):
        component_test(rows,h,dense)
