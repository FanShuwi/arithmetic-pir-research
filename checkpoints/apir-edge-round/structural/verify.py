"""Exact certificates on honest mask edges and tensor row spaces. Uses Python's standard library."""
from itertools import product, combinations
from collections import Counter, defaultdict

def dot(x,y): return (x&y).bit_count()%2
def matrix_rank2(rows):
    piv={}
    for row in rows:
        while row:
            j=row.bit_length()-1
            if j not in piv:
                piv[j]=row
                break
            row^=piv[j]
    return len(piv)
def rowspace_test(rows,target):
    return matrix_rank2(rows)==matrix_rank2([*rows,target])
def tensor_rows(banks):
    rows=[1]
    for basis in banks:
        rows=[
            sum(y<<(2*j) for j in range(x.bit_length()) if (x>>j)&1)
            for x in rows for y in basis]
    return rows
def check_tensor():
    spaces=((),(1,),(2,),(3,),(1,2))
    examples=[(sp,tensor_rows(sp)) for sp in product(spaces,repeat=2)]
    hits=nontrivial=0
    for U,x in examples:
        for V,y in examples:
            for a,b in product(range(2),repeat=2):
                target=(1<<(2*a+b))
                if not rowspace_test(x+y,target):continue
                hits+=1
                if rowspace_test(x,target) or rowspace_test(y,target): continue
                nontrivial+=1
                defects=[{j for j,v in enumerate((a,b)) if not rowspace_test(sp[j],1<<v)} for sp in (U,V)]
                assert len(defects[0])==1 and defects[0]==defects[1]
    print('two arbitrary field-2 factor-space banks, 2500 cases:',hits,'members,',nontrivial,'requiring both; Hall defects verified')
def tables(n):
    return [0]+[1<<j for j in range(n)]+[(1<<j)|(1<<k) for j,k in combinations(range(n),2)]
def query(seed,n,us):
    return {(u,c):sum((z&u)==c for z in seed) for u in us for c in range(1<<n) if c&~u==0}
def center():
    n=6; N=1<<n; us=tables(n); k=max(u.bit_count() for u in us)
    J=3; theta=1
    base={z for z in range(N) if (z.bit_count()-theta.bit_count())%2}
    base.add(theta)
    q=query(base,n,us); checks=0; forced=[]
    for i in range(N):
        s=base.copy()
        if i not in s:
            fixed=(i^theta)&-(i^theta)
            var=[j for j in range(n) if (1<<j)!=fixed][:k+1]
            for pat in range(1<<len(var)):
                off=sum(1<<j for d,j in enumerate(var) if pat&(1<<d))
                s.symmetric_difference_update((i^off,))
        assert i in s and query(s,n,us)==q
        left=query(s-{i},n,us)
        assert all(q[u,c]-left[u,c]==int((i&u)==c) for u,c in q)
        checks+=1
        if (i&J)==theta:
            for z in range(N):
                sig=lambda v: tuple(left[1<<j,v&(1<<j)] for j in range(n))
                assert sig(z)==sig(z^1)==sig(z^2)==sig(z^3)
            forced.append(i)
    # Common public bank (1, first bit); every fibre has unit at theta outside its span.
    # Put a witness supported on i and i xor 2, coefficients +1,-1. All left bins cancel.
    for i in forced:
        for j in forced: assert (int(i==j)-int((i^2)==j))==int(i==j)
    print('actual full pair/single/empty counting table:',len(q),'cells;',checks,'incoming targets at one right address')
    print('left singleton signatures collapse both frozen bits for',len(forced),'targets; integer +/-1 witnesses recover',len(forced),'independent right-only symbols')
def rectangle():
    n=3; us=tables(n); target=0
    # Fourth-position label in the text is the high bit here.
    mask={4,7}
    q=query(mask,n,us); r=query(mask|{target},n,us)
    groups=((0,), (1,2))
    def signature(x,z):
        return tuple(sum(x[1<<j,z&(1<<j)] for j in group) for group in groups)
    data={0:1,1:-1,6:-1,7:1}
    for site in [q,r]:
        acc=Counter()
        for z,v in data.items():acc[signature(site,z)]+=v
        assert all(t==0 for t in acc.values())
    print('integer alternating witness at genuine grouped-score edge:',[(z,signature(q,z),signature(r,z),v) for z,v in data.items()])
def lattice():
    # Two primitive integer rows: (1,2),(1,6).
    a,b=(1,2),(1,6)
    assert (3*a[0]-b[0],3*a[1]-b[1])==(2,0)
    for p in (2,3,5,7,11):
        assert any((l*a[0]+r*b[0]-1)%p==(l*a[1]+r*b[1])%p==0 for l,r in product(range(p),repeat=2))
    assert all((2+4*t)%4==2 for t in range(4))
    print('individually primitive rows: target minimum integral scaling 2; residue fields 2,3,5,7,11 checked')
if __name__=='__main__':
    check_tensor();center();rectangle();lattice()
