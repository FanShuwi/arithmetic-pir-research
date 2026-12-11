"""Finite exact witnesses. No network, additional Python packages, or archived-table substitutes."""
from itertools import combinations, product
from math import comb
from fractions import Fraction


def rank(rows,p):
    basis={}
    for orig in rows:
        row=[(x%p if p else Fraction(x)) for x in orig]
        for j,b in sorted(basis.items()):
            m=row[j]
            if m:
                row=[((a-m*c)%p if p else a-m*c) for a,c in zip(row,b)]
        j=next((j for j,c in enumerate(row) if c),None)
        if j is not None:
            inv=pow(row[j],-1,p) if p else 1/row[j]
            basis[j]=[(a*inv%p if p else a*inv) for a in row]
    return len(basis)


def cut(masks,M):
    return next(c for c in range(M) if all(c not in (b,(b+1)%M) for b in masks))


def core():
    M=8
    def sign(u,j): return 1-2*((u>>j)&1)
    def encode(a,u,raw):
        b,d=raw[:2],raw[2:]
        c=cut(b,M)
        g=[a&1,a>>1]
        h=[b[0]%2,int(b[1]<c)]
        return tuple((v+x*e)%M for v,x,e in
            zip(raw,g+h,[sign(u,0),sign(u,1),sign(u,1),sign(u,0)]))
    count=0
    for a,u in product(range(4),repeat=2):
        image=set(encode(a,u,b) for b in product(range(M),repeat=4))
        assert len(image)==M**4
        count+=len(image)
    print('two honest binary layers, including genuine previous-cut flag: conditional image sizes 4096, seeds checked',count)
    for n in [3,5]:
        N=1<<n
        rows=[]
        for label in range(N):
            y=[M-1 if label>>j&1 else 1 for j in range(n)]
            mask_ok=lambda a:all((x-(a>>j&1))%M not in (0,M-1) for j,x in enumerate(y))
            rows.append([int(mask_ok(a)) for a in range(N)])
        assert rows==[[int(i==j) for j in range(N)] for i in range(N)]
        print('fixed-u first-view selector of real cut 0, n, rank F3',n,rank(rows,3))


def flat():
    for d,s in [(3,2),(4,1),(4,2),(6,2)]:
        D=(1<<d)-1
        # J-I is invertible mod 2 for even d; identity for odd d.
        M=[D^(1<<i) if d%2==0 else (1<<i) for i in range(d)]
        subsets=[x for x in range(D+1) if x.bit_count()<=s]
        def mul(j):
            return sum((((r&j).bit_count()%2)<<i) for i,r in enumerate(M))
        rows=[[(-1)**((u&mul(j)).bit_count()%2) for j in subsets] for u in subsets]
        want=len(subsets)
        q,t=rank(rows,0),rank(rows,3)
        assert q==want
        if d==4 and s==1: assert t==4
        print('truncated bilinear chirp d,s, expected, rational rank, F3 rank',d,s,want,q,t)


def local_center():
    n=3;N=1<<n
    def vcolumns(mask,cols):
        value=0
        for i,c in enumerate(cols):
            if mask>>i&1:value^=c
        return value
    def image(cols):return {vcolumns(x,cols) for x in range(N)}
    def xor(x,y):return tuple(a^b for a,b in zip(x,y))
    def diag(v):return tuple((v&(1<<i)) for i in range(n))
    def outer(a,u):return tuple(a if u>>i&1 else 0 for i in range(n))
    alts=[]
    for pat in range(1<<(n*(n-1)//2)):
        cols=[0]*n
        for l,(i,j) in enumerate(combinations(range(n),2)):
            if pat>>l&1:
                cols[i]^=1<<j;cols[j]^=1<<i
        alts.append(tuple(cols))
    count=0
    # Translation by a shared K already absorbed in base E. Test all local diagonal completions.
    for E in alts:
        for a,u in product(range(N),repeat=2):
            F=xor(E,xor(outer(a,u),outer(u,a)))
            for sl,sr in product(range(N),repeat=2):
                Fs,Es=xor(F,diag(sl)),xor(E,diag(sr))
                fl,er=image(Fs),image(Es)
                v=sl^sr
                assert v.bit_count()<=len(fl).bit_length()-1+len(er).bit_length()-1+2
                exceptions=[t for t in range(N) if (t&~v)==0]
                right={e^h^j for e in er for h in (0,a) for j in exceptions}
                assert (u in right or a in fl)
                count+=1
    print('private local centers, arbitrary two diagonal completions: graph states',count)

if __name__=='__main__':
    core();flat();local_center()
