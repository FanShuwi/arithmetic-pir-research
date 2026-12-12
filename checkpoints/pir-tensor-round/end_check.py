"""An end-to-end two-lift design with a real r=3 -> 2 pass.
Tighter than the sufficient schedule, with a directly solved affine chart."""
from itertools import combinations, product
from random import Random
from pass_check import tensors, dot, bits, prod, mul, subst

def chart():
    basis={}
    columns=[]
    for v in range(8):
        forms=[2*z+dot(v,z) for z in range(1,8)]
        for f1,f2 in combinations(forms,2):
            for fs in product((1,f1,f2),repeat=4):
                if fs.count(1)>1: continue
                row=tensors(fs,4)
                x=1<<len(columns)
                columns.append((v,fs))
                while row:
                    j=row.bit_length()-1
                    if j not in basis:
                        basis[j]=row,x
                        break
                    a,b=basis[j]
                    row ^= a
                    x ^= b
        if 0 in basis:break
    assert basis[0][0]==1
    out=[columns[i] for i in bits(basis[0][1])]
    check=1
    for v,fs in out:check^=tensors(fs,4)
    assert check==0
    return out

def pass3():
    # v is a 3-vector, phi=first coordinate form.
    def X(k):return {1<<k}
    def Y(i,k=0):return X(3+4*i+k)
    def sig(i,f):return {next(iter(Y(i,k))) for k in bits(f)}
    def point(v):return prod([X(k)^({0} if not (v>>k&1) else set()) for k in range(3)])
    old=prod([X(k) for k in range(3)]+[Y(i) for i in range(4)])
    result=old.copy()
    terms=chart()
    for v,fs in terms:
        factors=[sig(i,f) for i,f in enumerate(fs) if f!=1]
        assert all(dot(f,2*v+1)==(f==1) for f in fs)
        if 1 not in fs:
            result ^= mul(point(v),prod(factors))
            continue
        i=fs.index(1)
        # take the two-point affine line through v in the common kernel
        d=next(d for d in range(1,8) if all(dot(f,2*d)==0 for f in fs))
        k=next(bits(d))
        mu=X(k)^({0} if not (v>>k&1) else set())
        Z=Y(i,k+1)^(Y(i) if not (v>>k&1) else set())
        result ^= prod([point(v)^point(v^d),Z^mul(mu,Y(i))]+factors)
    assert max((m&7).bit_count() for m in result)==2
    print('h=1, four slots, chart entries',len(terms),'local terms',len(result))
    return result

def expand():
    # Design F on the 2*3+1 binary positions. The three answer positions
    # of each unlowered term are its parent and the two child pivots.
    w=7
    poly=pass3()
    def X(k):return {1<<k}
    addresses={}
    def Y(u):
        return X(addresses.setdefault(u,w+len(addresses)))
    result=set()
    for p,i,j in product(range(w),range(3),range(3)):
        B=[(p+1+k)%w for k in range(3)]
        C=[(p+4+k)%w for k in range(3)]
        A=[p,B[i],C[j]]
        h=[X(a) for a in A]
        for c in B+C:
            if c in A:continue
            h += [Y(1<<c)]+[Y((1<<c)|(1<<a)) for a in A]
        assert len(h)==19
        result ^= subst(poly,h)
    # Check the ANF on ALL formal local table bits and equality bits.
    shifts=[X(k) for k in range(w)]+[X(k)^{u} for u,k in addresses.items()]
    assert subst(result,shifts)^result=={(1<<w)-1}
    assert max((m&127).bit_count() for m in result)==2
    print('lifted terms',len(result),'all masks and match vectors verified in ANF,',
          len(addresses),'query sets')
    return result,addresses


def physical():
    poly,names=expand()
    w=7
    assert len(names)==28
    # Use all singleton and pair masks. Coalescing happens only inside
    # one coefficient of a single local answer polynomial.
    lookup={u:{} for u in names}
    offsets={}
    for u in names:
        for z in range(128):
            offsets.setdefault((u,z&u),len(offsets))
            lookup[u][z]=offsets[u,z&u]
    U=len(offsets)
    out={(A,z&A) for A in range(128) for z in range(128) if A.bit_count()<=2}
    V=len(out)
    print('fixed widths (bits)',U,U,V,V)
    # Explicit answer vectors with simultaneous basis databases as lanes.
    # J is a vector over physical record indices, stored as a bit mask.
    allbits=(1<<128)-1
    masks={a:sum(1<<z for z in range(128) if (z&a[0])==a[1]) for a in out}
    def reply(tape):
        ys={k:sum(((tape>>lookup[u][z])&1)<<z for z in range(128)) for u,k in names.items()}
        J=[0]*128
        for mon in poly:
            t=allbits
            for k in bits(mon&~127):t&=ys[k]
            J[mon&127]^=t
        return {(A,v):J[A]&masks[A,v] for A,v in out}
    rng=Random(731)
    seeds=[0,(1<<U)-1,rng.getrandbits(U),rng.getrandbits(U)]
    for tape in seeds:
        left=reply(tape)
        for i in range(128):
            e=sum(1<<lookup[u][i] for u in names)
            assert ((tape^e)^e)==tape
            right=reply(tape^e)
            v=0
            for A,t in out:
                if i&A==t:v^=left[A,t]^right[A,t]
            assert v==1<<i
    print(len(seeds)*128*128,'physical unit-coefficient checks')

if __name__=='__main__':
    physical()
