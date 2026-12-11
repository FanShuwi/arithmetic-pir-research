"""A genuine 2-register obstruction: all three populated shifts are required."""
from collections import defaultdict, deque
from itertools import combinations
n=15;N=1<<n;r=n+1;m=1<<r.bit_length()
assert m==32 and r==16
def gf_mul(x,y):
    z=0
    while y:
        if y&1:z^=x
        x<<=1
        if x&4:x^=7
        y>>=1
    return z
def design(z):
    d=3 if not z else z%3
    return [d,1]+[(z>>(2*j))&3 for j in range(6)]
def residue(q,z):
    s=0
    for j,f in enumerate(design(z)):
        x=(q[2*j]&1)+2*(q[2*j+1]&1)
        s^=gf_mul(x,f)
    return s
def source(q,z):
    s=residue(q,z)
    return (1+q[0]+q[-1]+2*(s&1))%4, (3+3*q[1]+q[4]+2*(s>>1))%4
q=[0]*r;q[4]=1
y=q.copy();y[0]+=1
def sub(p,h):return tuple((a-b)%4 for a,b in zip(p,h))
def unwrap(p,h):
    v=sub(p,h)
    assert all(a%2==0 for a in v)
    return (v[0]//2)+2*(v[1]//2)
ref0,ref1=source(q,0),source(y,0)
hits={};profiles=defaultdict(set)
for z in range(N):
    a,b=unwrap(source(q,z),ref0),unwrap(source(y,z),ref1)
    d=b^a
    assert d==(design(0)[0]^design(z)[0])
    if z:
        hits.setdefault((d,a),z)
        profiles[d].add(tuple(design(z)))
assert len(hits)==12 and set(profiles)=={1,2,3}
# Every two distinct normalized F4 forms have independent F4 values, since both
# have second coordinate 1 and a differing other coordinate. Exhaust basis coordinates on a sample pair per group.
for d,family in profiles.items():
    U,V=sorted(family)[:2]
    t=next(j for j in range(8) if U[j]!=V[j])
    assert len({(u^gf_mul(v,U[t]),u^gf_mul(v,V[t])) for u in range(4) for v in range(4)})==16
def path(D):
    graph=defaultdict(list)
    for (d,a),z in hits.items():
        if d not in D:continue
        b=(1,a^d);a=(0,a)
        graph[a].append((b,z));graph[b].append((a,z))
    start=(0,0);stop=(1,0); Q=deque([start]);back={start:None}
    while Q and stop not in back:
        v=Q.popleft()
        for u,z in graph[v]:
            if u not in back:back[u]=(v,z);Q.append(u)
    if stop not in back:return None
    v=stop;out=[]
    while v!=start:v,z=back[v];out.append(z)
    return out[::-1]
assert all(path(D) is None for D in combinations(profiles,2))
p=path(profiles)
assert p is not None and len(p)==3
w={0:1,**{z:(-1 if j%2==0 else 1) for j,z in enumerate(p)}}
assert len(w)==4
for P in (q,y):
    vals=defaultdict(int)
    for z,sgn in w.items():vals[source(P,z)]+=sgn
    assert all(t==0 for t in vals.values())
print('n,N,r,m:',n,N,r,m,'target 0; x:',q,'; y:',y)
print('Original group Z/4 x Z/4, reference residues:',ref0,ref1,'; verified two parity descents on every column.')
print('After dividing the common parity in both components, F2^2 shifts and distinct pairwise-independent F4 profiles:',{d:len(v) for d,v in profiles.items()})
print('All 12 off-target joint shift/bucket combinations realized. No two populated shifts connect the target bins.')
print('All three shifts give path:',p,'; unit-coefficient witness:',w,'; summed back in the full original group at both endpoints.')
