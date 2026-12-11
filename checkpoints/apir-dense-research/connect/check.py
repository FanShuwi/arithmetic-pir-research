"""Exact finite tests for honest-query cycles, transport and root recovery."""
from itertools import combinations, product
import math
import numpy as np

def bits(x,n):
    return [(x>>j)&1 for j in range(n)]

def phase(ell,n,u):
    x=bits(u,n)
    if ell==2:
        return np.array([1-2*z for z in x],dtype=np.int64)
    v=((1,0),(0,1),(-1,-1))
    return np.array([g for j,k in combinations(range(n),2) for t,tt in product((1,2),repeat=2)
                     for g in v[(t*x[j]-tt*x[k])%3]],dtype=np.int64)

def labels(raw0,w,al,n):
    flags=np.zeros((raw0.size,1),dtype=np.int64)
    extra=np.concatenate((((raw0.ravel()[:,None] >> np.arange(w)) & 1),flags),axis=1).ravel()
    return np.concatenate((bits(al,n),extra))

def move(layers,n,w,el,al,u,up):
    p0,p1=phase(el,n,u),phase(el,n,up)
    x=np.array(bits(al,n))
    raw=[]; out=[]
    m=1<<w
    for stage,Y in enumerate(layers):
        B=(Y-x[:,None]*p0[None,:])%m
        assert 2*B.size<m and np.all((B>0)&(B<m-1))
        raw.append(B)
        out.append((B+x[:,None]*p1[None,:])%m)
        if not stage:
            x=labels(B,w,al,n)
    return out,raw

def equal(L,R):
    return all(np.array_equal(x,y) for x,y in zip(L,R,strict=True))

def full_faces():
    n,w=4,20
    rng=np.random.default_rng(15)
    sources={2:5,3:9}
    starts={}
    for el,u in sources.items():
        ph=len(phase(el,n,u))
        starts[el]=[rng.integers(18,(1<<w)-18,(n,ph)),
                    rng.integers(18,(1<<w)-18,(n+n*ph*(w+1),ph))]
    ct=branches=0
    for p,q,k in combinations(range(n),3):
        for base in range(1<<n):
            if any((base>>j)&1 for j in (p,q,k)):
                continue
            face=set(base^t for t in range(1<<n) if t & ~((1<<p)|(1<<q)|(1<<k))==0)
            for el,u in sources.items():
                out=starts[el]
                order=[]
                for step,delta in enumerate((0,1<<p,(1<<p)|(1<<q),1<<q)):
                    al=u^base^delta
                    prev=u^((step%2)<<k)
                    nxt=prev^(1<<k)
                    order.extend((prev^al,nxt^al))
                    views,raw=move(out,n,w,el,al,prev,nxt)
                    check,again=move(views,n,w,el,al,nxt,prev)
                    assert equal(check,out) and equal(again,raw)
                    out=views
                assert equal(starts[el],out) and len(order)==8 and set(order)==face
                branches+=1
            ct+=1
    print('n=4 forced two late-stage dictionaries, both branches, all',ct,
          'coordinate 3-faces at SAME complete first query, round-trip branch walks',branches)
    print('binary stages / ternary stages raw scalar counts:',
          *[tuple(x.size for x in starts[ell]) for ell in (2,3)])

def finite_face_rank():
    n=6; m=1<<n
    rows=[]
    for axes in combinations(range(n),3):
        mask=sum(1<<j for j in axes)
        for v in range(m):
            if v&mask: continue
            row=np.zeros(m,dtype=int)
            for t in range(m):
                if t&~mask==0:
                    row[v^t]=(-1)**t.bit_count()
            rows.append(row)
    mat=np.array(rows)%3
    k=0
    for j in range(m):
        where=np.flatnonzero(mat[k:,j])
        if len(where)==0:continue
        pivot=k+where[0]
        mat[[k,pivot]]=mat[[pivot,k]]
        mat[k]=(mat[k]*pow(int(mat[k,j]),-1,3))%3
        red=np.arange(mat.shape[0])!=k
        mat[red]=(mat[red]-mat[red,j,None]*mat[k])%3
        k+=1
    expected=m-(1+n+math.comb(n,2))
    assert k==expected
    x=np.array([(z**3+4*int(z).bit_count()+17*z+5)//7%3 for z in range(m)])
    mem={z:x[z] for z in range(m) if z.bit_count()<=2}
    for z in sorted(range(m),key=int.bit_count):
        if z in mem:continue
        axes=[j for j in range(n) if z>>j&1][:3]
        mask=sum(1<<j for j in axes)
        v=z^mask
        C=next(row for row in rows if row[z]!=0 and row[v]!=0)
        known=sum(C[j]*mem[j] for j in np.flatnonzero(C) if j!=z)%3
        mem[z]=((C@x-known)*pow(int(C[z]),-1,3))%3
    assert np.all(x==[mem[z] for z in range(m)])
    print('n=6 oriented 3-face checks over F3: rows',len(rows),'rank',k,
          'low-weight side information',m-k,'recovered coordinates',m)

def single_cycle():
    order=[0,4,5,1,3,7,6,2]
    count=0
    for x in product(range(3),repeat=8):
        root=pow(2,-1,3)*(x[order[-1]]-sum(x[j] for j in order[:-1]))%3
        vals=[root]
        for j in order[:-1]:vals.append((vals[-1]+x[j])%3)
        assert (vals[0]+vals[-1])%3==x[order[-1]]
        for i in range(7):
            assert (vals[i+1]-vals[i])%3==x[order[i]]
        count+=1
    print('one honest 8-cycle, all',count,'ternary databases: raw target-row rank 8,'
          ' constructed two-sided scalar transport width 1 at every vertex, exact on the cycle')

if __name__=='__main__':
    full_faces()
    finite_face_rank()
    single_cycle()

def signed_collision(weights,block,mod):
    seen={}
    for s in range(1<<len(block)):
        subset=[j for k,j in enumerate(block) if (s>>k)&1]
        key=tuple(sum(weights[j][r] for j in subset)%v for r,v in enumerate(mod))
        if key in seen:
            previous=set(seen[key]); here=set(subset)
            return sorted(here-previous),sorted(previous-here)
        seen[key]=subset
    raise AssertionError('Collision not found')

def full_distance_candidate():
    mod=(4,3)
    n=10
    weight=[(value % 4,value % 3) for value in (1,3,5,7,1,2,3,7,2,5)]
    # One antisymmetric pair at 8,9; free blocks have size 4 so 16 > |G|=12.
    pa,ma=signed_collision(weight,range(4),mod)
    pb,mb=signed_collision(weight,range(4,8),mod)
    target=sum(1<<i for i in ma+mb+[9])
    c=32; w=10
    beta=[c+int(j in pa) for j in range(n)]
    # alpha=0. Every actual y is beta; honest lift at cut 0 is just beta.
    assert all(0<y<(1<<w)-1 for y in beta)
    fa=sum(1<<j for j in pa+ma); fb=sum(1<<j for j in pb+mb)
    def keys(z):
        a=[0,0]; b=[0,0]
        for j in range(n):
            zz=(z>>j)&1
            ii=(target>>j)&1
            A=zz+(1-2*zz)*(ii+beta[j])
            B=(1-2*zz)*beta[j]
            assert A-B==(ii^zz)
            for r,p in enumerate(mod):
                a[r]=(a[r]+weight[j][r]*A)%p
                b[r]=(b[r]+weight[j][r]*B)%p
        return tuple(a),tuple(b)
    from collections import defaultdict
    left=defaultdict(int)
    right=defaultdict(int)
    for reverse,k,l in product(range(2),repeat=3):
        z=target^(fa*k)^(fb*l)^(((1<<8)|(1<<9))*reverse)
        a,b=keys(z)
        data=(-1)**(reverse+k+l)
        left[a]+=data
        right[b]+=data
    assert all(t==0 for t in (*left.values(),*right.values()))
    assert all(sum(weight[j][r] for j in pa)%p==sum(weight[j][r] for j in ma)%p
               for r,p in enumerate(mod))
    print('G=Z4 x Z3, |G|=12, 2 blocks of 4 flexible bits, one signed anchor pair:',
          'flips',pa+ma,pb+mb,'different local keys',len(left),len(right),
          'all signed integer bucket sums zero; target value +1')
    # Stronger F3-specific collision with complete vector and all hashes.
    beta=[8,9,8,9]; i=0b1000
    table={}
    for z in range(16):
        zbits=bits(z,4)
        b3=tuple(((1-2*e)*B)%3 for e,B in zip(zbits,beta))
        a3=tuple((e+(1-2*e)*(u+B))%3 for e,u,B in zip(zbits,bits(i,4),beta))
        table[z]=(a3,b3)
    left.clear();right.clear()
    for rev,j,k in product(range(2),repeat=3):
        z=i^j^(k<<1)^((12)*rev)
        a,b=table[z]
        left[a]+=(-1)**(rev+j+k)
        right[b]+=(-1)**(rev+j+k)
    assert not any(left.values()) and not any(right.values())
    print('F3 full per-coordinate keys, genuine interior masks [8,9,8,9],'
          ' 8-point signed middle input: both full histograms vanish')

if __name__=='__main__': full_distance_candidate()
