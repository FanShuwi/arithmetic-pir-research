"""Fixed raw endpoint at the logical terminal pass. Native field F_27.
Small parameters check the algebra and the common-kernel count. No encoder
degree promise is asserted in this toy instance.
"""
from itertools import combinations
from check import K
from resolvent import Series


def rank(f,mat):
    rows=[r[:] for r in mat]
    i=0
    for j in range(len(rows[0])):
        pivot=next((r for r in range(i,len(rows)) if rows[r][j]),None)
        if pivot is None: continue
        rows[i],rows[pivot]=rows[pivot],rows[i]
        u=f.power(rows[i][j],f.size-2)
        rows[i]=[f.mul(u,x) for x in rows[i]]
        for r in range(i+1,len(rows)):
            if rows[r][j]:
                c=f.neg(rows[r][j])
                rows[r]=[f.add(x,f.mul(c,y)) for x,y in zip(rows[r],rows[i])]
        i+=1
    return i


def main():
    p=3
    f=K(3,[1,2,0])
    f.verify()
    m,k=5,2
    N=2**m
    nodes=[f.pack([(c>>j)&1 for j in range(k+1)]) for c in range(2**(k+1))]
    S=Series(f,tuple(nodes))
    mode=tuple((-1)**c.bit_count()%p for c in range(len(nodes)))
    H=k+1
    x=[1]*H
    mass=[tuple(int(i==j) for j in range(len(nodes))) for i in range(len(nodes))]
    for last in range(len(nodes)):
        raw=[mass[0]]*k+[mass[last]]
        poly=S.right(x,raw,mode)
        if poly[k]:break
    assert poly[k]
    shifts=[]
    for j,node in enumerate(nodes):
        y=[tuple((v+int(h==j))%p for h,v in enumerate(r)) for r in raw]
        l=S.left(j,y,mode)
        r=S.eval(poly,node)
        assert f.add(mode[j],r)==l
        shifts.append((l,r))
    # On raw alpha=0 every alternative character-expansion word
    # has a label with center zero and all pads zero, and hence
    # disappears on both sides. Unmarked modes have no error.
    marked={1+sum(1<<v for v in A):(0,)+A for A in combinations(range(1,m),k)}
    def extract(i,where):return sum(((i>>b)&1)<<j for j,b in enumerate(where))
    L=[]; R=[]; targets=[]
    for i in range(N):
        e=[(-1)**((i&T).bit_count())%p for T in range(N)]
        l=e[:]; r=[0]*N
        for T,A in marked.items():
            l[T],r[T]=shifts[extract(i,A)]
        assert [f.add(a,f.neg(b)) for a,b in zip(l,r)]==e
        L.append(l);R.append(r);targets.append(e)
    D=len(marked)
    I=[]
    for i in range(N):
        if rank(f,[R[j] for j in I+[i]])>len(I):I.append(i)
    assert len(I)==D
    left=[L[j] for j in I]
    want=[targets[j] for j in I]
    dims=(rank(f,left),rank(f,left+want))
    assert dims==(D,2*D)
    print("logical F27 p m k, last mass ordinal / correction polynomial",p,m,k,last,poly)
    print("honest fixed raw targets, Walsh columns, independent indices, ranks L and L+units",
          N,N,I,dims)


if __name__=='__main__':
    assert __debug__
    main()
