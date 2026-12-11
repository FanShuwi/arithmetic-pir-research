"""Small true dyadic torus edge. Python 3 standard library."""
from itertools import product
from collections import defaultdict
n=8; m=16
assert m==(1<<(n+1).bit_length())
c=[(1,y) for y in (0,2,1,6,3,3,5,5)]
d=[(1,y) for y in (2,2,3,3,7,7,9,9)]
i=85
bit=lambda z,k:(z>>k)&1
q=[0 if k<4 else -bit(i,k)%m for k in range(n)]
y=[(a+bit(i,k))%m for k,a in enumerate(q)]
def score(Q,empty,z):
    return tuple(sum(c[k][j]*(empty*bit(z,k)+(1-2*bit(z,k))*Q[k]) for k in range(n))%m for j in (0,1))
def label(z):
    return tuple(sum(d[k][j]*bit(z,k) for k in range(n))%m for j in (0,1))
witness={};rows=defaultdict(int)
for bits in product((0,1),repeat=4):
    z=i
    for t,v in enumerate(bits):
        if v:z^=3<<(2*t)
    weight=(-1)**sum(bits);witness[z]=weight
    L,R=score(q,0,z),score(y,1,z)
    assert all((R[j]-L[j])%m==sum(c[k][j]*bit(z^i,k) for k in range(n))%m for j in (0,1))
    assert label(z)==label(i)
    for role,B in enumerate((L,R)):
        for k in range(-1,n):
            if k<0 or bit(z,k):rows[(role,B,label(z),k)]+=weight
assert len(witness)==16 and witness[i]==1 and all(v==0 for v in rows.values())
print('n,r,m,i:',n,n+1,m,i,'; left (empty,singletons):',[0]+q,'; right:',[1]+y)
print('Integer database relation:', sorted(witness.items()))
print('Number of live role/bucket/hash/weight rows checked:',len(rows),'all sums 0; target value 1.')
print('First score displacement is distance in [0,8] mod 16, hence the target is uniquely stationary on the full 256-column database.')
