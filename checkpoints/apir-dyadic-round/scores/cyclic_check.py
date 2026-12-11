"""Three real parity descents followed by two populated shifts on the actual torus."""
from collections import deque
n=15; N=1<<n; r=n+1; m=1<<r.bit_length()
assert m==32
def direction(i):
    return [1]+[(i>>j)&1 for j in range(n)]
def shift_a(z):
    return 2 if z==0 else z&1
def beta(z):
    return 5+8*((z>>3)&1)
C=[(3*j+1)%m for j in range(r)]
def raw(z):
    return [u+8*v for u,v in zip(C,[shift_a(z)]+direction(z)[1:])]
def dot(v,w):return sum(a*b for a,b in zip(v,w))
i=0
# x=v(2)+2v(4)-3v(0), so this is a genuine coefficient-subtorus query as well.
x=[u+2*v-3*w for u,v,w in zip(direction(2),direction(4),direction(0))]
y=[a+b for a,b in zip(x,direction(i))]
ref=raw(0); bl=beta(0)+dot(x,ref);br=beta(0)+dot(y,ref)
representatives=[0]+[1<<k for k in range(n)]
profiles=set();hit={};pathgraph={}
for z in range(N):
    f=raw(z);df=[a-b for a,b in zip(f,ref)]
    assert all(t%8==0 for t in df) and (beta(z)-beta(0))%8==0
    f4=[t//8 for t in df]
    b4=(beta(z)-beta(0))//8
    L=(beta(z)+dot(x,f))%32;R=(beta(z)+dot(y,f))%32
    l=(b4+dot(x,f4))%4;r4=(b4+dot(y,f4))%4
    assert (L-bl)%32==8*l and (R-br)%32==8*r4
    # Coordinates at the zero and singleton label directions. Their parity rank is <=16.
    p=[f4[0]&1]+[(f4[j+1]+f4[0])&1 for j in range(n)]
    profiles.add(tuple(p))
    if z:
        d=(r4-l)%4
        assert d==(shift_a(z)-2)%4
        hit.setdefault((d,l),z)
assert len(profiles)==N and len(hit)==8
for (d,l),z in hit.items():
    a,b=(0,l),(1,(l+d)%4)
    pathgraph.setdefault(a,[]).append((b,z))
    pathgraph.setdefault(b,[]).append((a,z))
src,tar=(0,0),(1,0);back={src:None};Q=deque([src])
while tar not in back:
    u=Q.popleft()
    for v,z in pathgraph[u]:
        if v not in back:
            back[v]=(u,z);Q.append(v)
path=[];v=tar
while v!=src:
    v,z=back[v];path.append(z)
path.reverse()
assert len(path)>=3 and len(path)%2
w={0:1,**{z:(-1 if j%2==0 else 1) for j,z in enumerate(path)}}
assert len(w)==len(path)+1
for q in (x,y):
    buckets=[0]*32
    for z,sgn in w.items():buckets[(beta(z)+dot(q,raw(z)))%32]+=sgn
    assert not any(buckets)
print('n,N,r,m:',n,N,r,m,'target',i)
print('Genuine x, y:',x,y)
print('Verified 32 ->16 ->8 ->4 via reference subtraction and exact division by 8 on every one of',N,'columns.')
print('Distinct parity profiles on the retained 16 test rows:',len(profiles),'nonzero:',len(profiles)-1)
print('Populated reduced shifts and all left-bin representatives:',sorted(hit.items()))
print('Path:',path,'integer witness:',w,'directly zero on all 32 left and all 32 right original bins, target value 1.')
