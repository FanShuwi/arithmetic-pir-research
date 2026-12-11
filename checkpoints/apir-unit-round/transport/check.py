"""Check different, nonnested effective views and odd integer scales on true moment edges."""
from collections import Counter
from fractions import Fraction
from itertools import product

# Actual dictionary = empty, singleton 0, singleton 1, singleton 2, pair {0,1}.
m=8
N=8
def direction(i):
    a,b,c=((i>>j)&1 for j in range(3))
    return (1,a,b,c,a*b)
def add(x,y):
    return tuple((u+v)%m for u,v in zip(x,y))
def corr(x):
    return ((x[0]+x[4])%4, x[1]%2)
def left(x):
    return (*corr(x),x[2]%2)
def right(x):
    a,b=corr(x)
    return ((a+2*b)%4,b,x[3]%2)
def choose_lift(i):
    di=direction(i)
    h,k=corr(di)
    q=(h%2,k)
    p=((q[0]-h)%4,0)
    assert p[0] in (0,2)
    dep=(3*i+2)%m
    x=((p[0]-dep)%m,p[1],p[0]//2,(q[1]-di[3])%m,dep)
    assert left(x)==(p[0],0,p[0]//2)
    assert right(add(x,di))==((q[0]+2*q[1])%4,q[1],q[1])
    return x
def row_positions(x,y):
    a,b,e=left(x)
    c,d,f=right(y)
    s=(a+4*b+e)%8
    t=(s+1)%8
    v=(c+2*d+4*f)%8
    return s,t,v
def scales(s,t,v,i):
    # Left row = 3 e_s+e_t, right row=e_v. Return an exact unit-axis witness.
    if i==v:
        return (1,0,1)
    if i==s and t==v:
        return (3,1,-1)
    if i==t and s==v:
        return (1,1,-3)
    return (0,0,0)
def honest(x,i):
    s,t,v=row_positions(x,add(x,direction(i)))
    scale,l,r=scales(s,t,v,i)
    assert all(l*(3*(j==s)+(j==t))+r*(j==v)==scale*(j==i) for j in range(N))
    return scale
all_x=list(product(range(m),repeat=5))
support=Counter((left(x),right(x)) for x in all_x)
assert len(support)==32 and set(support.values())=={1024}
bases=[choose_lift(i) for i in range(8)]
print('true torus addresses',len(all_x),'effective pairs',len(support),'equal preimage size',next(iter(support.values())))
print('shared lifts: left/right states',len(set(map(left,bases))),len(set(right(add(x,direction(i))) for i,x in enumerate(bases))))
# The selected relative lifts above cover all labels; every common translate must obey 2+4.
reps={}
for x in all_x:reps.setdefault((left(x),right(x)),x)
total=Counter()
for i in range(N):
    scale_i=Counter(honest(x,i) for x in reps.values())
    print('label',i,'global odd fraction',Fraction(32-scale_i[0],32),'exact scale 3 events',scale_i[3])
    total.update(scale_i)
events=0; maximum=0
for t in reps.values():
    count=sum(honest(add(x,t),i)!=0 for i,x in enumerate(bases))
    # The reconstructed independent target axes must lie in the joint integer row span.
    l={left(add(x,t)) for x in bases}
    r={right(add(add(x,t),direction(i))) for i,x in enumerate(bases)}
    assert count<=len(l)+len(r)<=2+4
    events+=count
    maximum=max(maximum,count)
assert events==total[1]+total[3] and total[3]>0
print('sum of integer-odd target probabilities',Fraction(events,32),'shared-list bound',2+4,'maximum on a shifted list',maximum)
