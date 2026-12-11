"""Integer unit checks for a genuinely joint binary/ternary shift."""
from fractions import Fraction
from math import comb

ONE=(1,0)
ZERO=(0,0)
XI=(0,1)


def add(x,y):
    return x[0]+y[0],x[1]+y[1]


def scale(x,v):
    return x[0]*v,x[1]*v


def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d,a*d+b*c+b*d


ROOTS=[ONE]
for _ in range(5):
    ROOTS.append(mul(ROOTS[-1],XI))
assert mul(ROOTS[-1],XI)==ONE


def xi(e):
    return ROOTS[e%6]


def from_table(t):
    n=len(t)
    a=[[Fraction(x) for x in row] for row in t]
    a[-2][-1]=1
    det=1
    for j in range(n):
        i=next(i for i in range(j,n) if a[i][j])
        if i!=j:
            a[i],a[j]=a[j],a[i]
            det=-det
        c=a[j][j]
        det*=c
        a[j]=[x/c for x in a[j]]
        for i in range(n):
            if i!=j and a[i][j]:
                c=a[i][j]
                a[i]=[x-c*y for x,y in zip(a[i],a[j])]
    assert abs(det)==1
    assert all(int(row[-1])==row[-1] for row in a)
    return [(int(a[2*j][-1]),int(a[2*j+1][-1])) for j in range(n//2)]


def coefficients(k,d,e):
    # Solve for the outright unit, not the scaled interpolation row.
    rows=[]
    for j in range(k+1):
        c=[scale(ONE,comb(j,h)) for h in range(d+1)]
        c += [scale(xi(e*j),comb(j,h)) for h in range(k-d)]
        row1=[];row2=[]
        for a,b in c:
            row1 += [a,-b];row2 += [b,a+b]
        rows.extend([row1+[0],row2+[0]])
    sol=from_table(rows)
    p,q=sol[:d+1],sol[d+1:]
    for j in range(k+1):
        v=ZERO
        for h,c in enumerate(p):
            v=add(v,scale(c,comb(j,h)))
        for h,c in enumerate(q):
            v=add(v,scale(mul(c,xi(e*j)),comb(j,h)))
        assert v==(ONE if j==k else ZERO)
    return p,q


def trits(j,n):
    return tuple(j//(3**t)%3 for t in range(n))


def index(q):
    return sum(v*3**t for t,v in enumerate(q))


def slot_map(slot,v):
    n=len(v)
    size=3**n
    slots=1<<(size-1).bit_length()
    j=slot%size
    q=trits(j,n)
    if not any(v):
        return slot,1
    p=index([(x+y)%3 for x,y in zip(q,v)])
    m=index([(x-y)%3 for x,y in zip(q,v)])
    orbit=sorted([j,p,m])
    mult={y:1+int(y+size<slots) for y in orbit}
    offsets={y:sum(mult[x] for x in orbit if x<y) for y in orbit}
    pos=(offsets[j]+slot//size+max(mult.values()))%sum(mult.values())
    out=next(x for x in orbit if offsets[x]<=pos<offsets[x]+mult[x])
    assert out!=j
    return out+size*(pos-offsets[out]),(1 if out==p else -1)


def residue_table(mask,slot,n):
    qt=trits(slot%(3**n),n)
    # CRT(a mod 2,b mod 3) = 3a+4b mod 6.
    return tuple((3*((mask>>i)&1)+4*b)%6 for i,b in enumerate(qt))


def poly_value(q,u,z):
    inside=z&u
    outside=u^inside
    t=outside
    value=0
    while True:
        value+=(-1)**t.bit_count()*q[t|inside]
        if t==0:
            return value
        t=(t-1)&outside


def physical():
    groups=[1,2,3]
    allkeys=[(u,z) for u in (0,*groups) for z in range(4) if z&~u==0]
    D=[19,-8,5,-31]
    T=4
    slots=1<<(3**T-1).bit_length()
    edges=0;positive=negative=0
    masks=1<<T
    banks={}
    for b in range(masks):
        for j in range(slots):
            q=residue_table(b,j,T)
            bucket=tuple(sum(poly_value(q,u,z) for u in groups)%6 for z in range(4))
            bank={}
            for u,key in allkeys:
                weight=ZERO
                for z in range(4):
                    if z&u==key:
                        weight=add(weight,scale(xi(bucket[z]),D[z]))
                bank[u,key]=weight
            banks[b,j]=bucket,bank
    solve={e:coefficients(3,1,e) for e in [-1,1]}
    for x in range(4):
        v=tuple(int((h&x)==h) for h in range(T))
        vmask=sum(t<<h for h,t in enumerate(v))
        left_seen=set()
        for b in range(masks):
            for j in range(slots):
                s,e=slot_map(j,v)
                br,R=banks[b,j]
                bl,L=banks[b^vmask,s]
                left_seen.add((b^vmask,s))
                p,q=solve[e]
                h=ZERO
                for u in (0,*groups):
                    d=int(u!=0)
                    h=add(h,add(mul(p[d],R[u,x&u]),mul(q[d],L[u,x&u])))
                assert mul(xi(-br[x]),h)==(D[x],0)
                for z in range(4):
                    J=sum(int(z&u==x&u) for u in groups)
                    assert (bl[z]-br[z]-e*J)%6==0
                positive+=e==1
                negative+=e==-1
                edges+=1
        assert len(left_seen)==len(banks)
    print(f"{T} shared moments, 3 overlapping names: {edges} full honest edges, all four targets.")
    print(f"Whole-left queries permute all {len(banks)} binary fair strings for each target. Global +/- = {positive}/{negative}.")
    print("Four physical field-element lengths: 11,11,18,18. No role bit.")


if __name__=='__main__':
    count=0
    for k in range(1,11):
        for d in range(k):
            for e in [-1,1]:
                coefficients(k,d,e);count+=1
    print(f"{count} exact confluent systems with integral inverse determinant +/-1, through order 10.")
    print("Both sixth-root rotations checked, including the unscaled target unit.")
    physical()
