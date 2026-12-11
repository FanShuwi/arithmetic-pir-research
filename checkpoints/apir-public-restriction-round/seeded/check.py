"""Test native signed recovery and two restrictions of the same honest star (standard Python)."""
from functools import lru_cache
from random import Random

@lru_cache(maxsize=65536)
def mul(n, x, y):
    if not (x and y): return 0
    if y == 1: return x
    if x == 1: return y
    if n == 1: return x & y
    half = n//2
    low = (1<<half)-1
    a,b=x&low,x>>half
    c,d=y&low,y>>half
    ac=mul(half,a,c)
    bd=mul(half,b,d)
    return (ac ^ mul(half,bd,1<<(half-1))) | ((mul(half,a^b,c^d) ^ ac)<<half)


def sketch_columns(n,b,alpha,beta,degree):
    result=[]
    value=beta
    for i in range(n):
        result.append(value & ((1<<b)-1))
        value=mul(degree,value,alpha)
    return result


def trans(columns,b):
    rows=[0]*b
    for j,c in enumerate(columns):
        while c:
            bit=c&-c
            rows[bit.bit_length()-1] |= 1<<j
            c ^= bit
    return rows


def apply(column_images, vector):
    result=0
    while vector:
        b=vector&-vector
        result ^= column_images[b.bit_length()-1]
        vector ^= b
    return result


def rank(vs):
    basis={}
    for v in vs:
        while v:
            p=v.bit_length()-1
            if p not in basis:
                basis[p]=v
                break
            v^=basis[p]
    return len(basis)


def check_star():
    n,K,h = 256,224,4
    L=n.bit_length()
    b=h*(L+2+1)+6*L
    mw=1<<((b+6*L-1).bit_length())
    mr=1<<((2*b+6*L-1).bit_length())
    rnd=Random(20261211)
    q=rnd.getrandbits(n) | (1<<(n-1))
    wc=sketch_columns(n,b,rnd.getrandbits(mw),rnd.getrandbits(mw),mw)
    rc=sketch_columns(n,2*b,rnd.getrandbits(mr),rnd.getrandbits(mr),mr)
    rows=trans(rc,2*b)
    mask=(1<<b)-1
    target=[1<<j for j in range(K)]
    # Every W-column is formed by the paper's polynomial-evaluation seed.
    catalog = {0,q,*target,*(q^e for e in target)}
    cat_images = [(v,apply(wc,v)) for v in sorted(catalog)]
    table={}
    for v,a in cat_images:
        for w,z in cat_images:
            raw,hashed = v^w,a^z
            assert table.setdefault(hashed,raw)==raw
    print('N,K,b,W-seed field degree,R-seed field degree:',n,K,b,mw,mr)
    print('true fixed-left star:',K,'neighbors; h=4, distinct two-sums in original catalog:',len(table))
    # Check over Z on all physical database basis vectors, without reducing signs.
    # Precompute the coefficient rows for Y on the original database columns.
    rsum= [ [(v & (col&mask)).bit_count() + (v & (col>>b)).bit_count()
              for col in rc] for v in wc]
    Y = [[int(i==j)-x for j,x in enumerate(row)] for i,row in enumerate(rsum)]
    ls=[sum(row[j] for i,row in enumerate(Y) if q>>i & 1) for j in range(n)]
    for i in range(K):
        p=q^(1<<i)
        sign=1 if q>>i & 1 else -1
        right=[sum(row[j] for a,row in enumerate(Y) if p>>a & 1) for j in range(n)]
        decoded=[sign*(a-z)+correction for a,z,correction in zip(ls,right,rsum[i])]
        assert decoded==[int(z==i) for z in range(n)]
    print('all physical integer target coefficients on true star:',K*n)
    coord=target+[0]*(n-K)
    # Preserve all problem demands, but force the OLD q to vanish on the dense restriction.
    dense=target+[rnd.getrandbits(K) for _ in range(n-K-1)]+[0]
    dense[-1]=apply(dense,q)
    assert apply(dense,q)==0 and rank(dense)==K
    for name,P in [('coordinate',coord),('dense killing old left row',dense)]:
        pr=[apply(P,v) for v in rows]
        rq=apply(P,q)
        assert rank(pr)==2*b
        # Pre-reduce the sketch rows once.
        base={}
        for v in pr:
            while v:
                lead=v.bit_length()-1
                if lead not in base: base[lead]=v; break
                v^=base[lead]
        def reduce(v):
            for p in sorted(base,reverse=True):
                if v>>p&1: v^=base[p]
            return v
        lifts=0
        for e in target:
            p=q^e
            assert rank([reduce(rq),reduce(apply(P,e))]) == rank([rq,apply(P,e)])
            for u in (0,q):
                for v in (0,p):
                    if apply(P,u^v)!=apply(P,e): continue
                    alpha=apply(wc,u^v)
                    wu,wv=apply(wc,u),apply(wc,v)
                    left=apply(P,u) ^ apply(pr[:b],alpha^wu) ^ apply(pr[b:],wu)
                    right=apply(P,v) ^ apply(pr[:b],wv) ^ apply(pr[b:],alpha^wv)
                    assert left^right==apply(P,e)
                    lifts+=1
        print(name,'rank modulo old edge space',2*b,'on all',K,'honest edges; checked all',lifts,'alternative old lifts')
    # If a restriction could use the actual seed, it could kill R itself.
    # The exceptional event is genuinely possible and is not part of an all-seed rank claim.
    assert rank(rows)==2*b and n-rank(rows)>0
    print('chosen sketch kernel codimension',rank(rows),'(seed-dependent restriction, outside theorem)')


if __name__=='__main__':
    check_star()
