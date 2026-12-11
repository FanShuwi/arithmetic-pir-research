"""Exact sign-bank certificates on the raw binary matrix graph; standard library."""
from collections import deque
from itertools import combinations, product
from math import comb, factorial, prod


def monomials(n):
    return [0]+[1<<i for i in range(n)]+[(1<<i)|(1<<j)
                        for i,j in combinations(range(n),2)]


def evaluations(n):
    labels=monomials(n)
    return [sum(1<<i for i,m in enumerate(labels) if x&m==m)
            for x in range(1<<n)]


def reduce_with(v, steps):
    coeff=0
    while v:
        j=v.bit_length()-1
        if j not in steps: break
        pivot, bits=steps[j]
        v ^= pivot
        coeff ^= bits
    return v,coeff


def pivots(values):
    steps={}
    for i,a in enumerate(values):
        v,bits=reduce_with(a,steps)
        assert v, "dependent input"
        steps[v.bit_length()-1]=(v,bits^(1<<i))
    return steps


def partition(n):
    """Augment independent blocks by a shortest path of exchanges."""
    e=evaluations(n)
    k=(len(e)+len(monomials(n))-1)//len(monomials(n))
    blocks=[[] for _ in range(k)]
    augmentations=0
    for root in range(len(e)):
        charts=[pivots([e[i] for i in block]) for block in blocks]
        pred={root:None}
        todo=deque([root])
        end=None
        while todo and end is None:
            u=todo.popleft()
            for j,block in enumerate(blocks):
                if u in block: continue
                v,bits=reduce_with(e[u],charts[j])
                if v:
                    end=(u,j)
                    break
                for pos,old in enumerate(block):
                    if bits>>pos&1 and old not in pred:
                        pred[old]=(u,j)
                        todo.append(old)
        assert end is not None
        u,j=end
        blocks[j].append(u)
        while pred[u] is not None:
            prev,j=pred[u]
            blocks[j][blocks[j].index(u)]=prev
            u=prev
            augmentations+=1
    assert sorted(sum(blocks,[]))==list(range(len(e)))
    for block in blocks:
        pivots([e[i] for i in block])
    return blocks,augmentations


def sign_quadratics(n,blocks):
    """Coefficients in constant, linear, lexicographic quadratic feature order."""
    evaluations_x=evaluations(n)
    out={}
    for block in blocks:
        q=len(block)
        # Solve the simultaneous interpolation systems using row operations.
        mat=[(evaluations_x[x],(1<<i)) for i,x in enumerate(block)]
        row=0
        cols=[]
        for c in range(len(monomials(n))):
            chosen=next((i for i in range(row,q) if (mat[i][0]>>c)&1),None)
            if chosen is None: continue
            mat[row],mat[chosen]=mat[chosen],mat[row]
            for i in range(q):
                if i!=row and mat[i][0]>>c&1:
                    mat[i]=(mat[i][0]^mat[row][0], mat[i][1]^mat[row][1])
            cols.append(c)
            row+=1
        assert row==q
        for pos,z in enumerate(block):
            col=sum(1<<c for i,c in enumerate(cols) if mat[i][1]>>pos&1)
            out[z]=1^col   # flip the constant so the hit has sign +1
            for x in block:
                assert ((out[z]&evaluations_x[x]).bit_count()&1)==int(x!=z)
    return out


def rank_mod(M,p):
    basis={}
    for vv in M:
        v=[a%p for a in vv]
        for j in range(len(v)):
            if not v[j]: continue
            if j not in basis:
                t=pow(v[j],-1,p)
                basis[j]=[(x*t)%p for x in v]
                break
            c=v[j]
            v=[(x-c*y)%p for x,y in zip(v,basis[j])]
    return len(basis)


def exact_32():
    n=5; N=1<<n
    lo=[x for x in range(N) if x.bit_count()<=2]
    blocks=(lo,[x^31 for x in lo])
    assert list(map(len,blocks))==[16,16]
    q=sign_quadratics(n,blocks)
    classes={x:j for j,block in enumerate(blocks) for x in block}
    A=[[int(classes[x]==classes[z]) for z in range(N)] for x in range(N)]
    vals=evaluations(n)
    assert all(A[x][z]*(1+(-1)**((q[z]&vals[x]).bit_count()&1))==2*(x==z)
               for x in range(N) for z in range(N))
    for p in (2,3,5,7):
        assert rank_mod(A,p)==2
    # On the honest full matrices B,Y, the only dependence on B in the z
    # sign functions is the linear bit <coeff(q_z), B+B^t> restricted to
    # off-diagonal entries. Enumerate all attained projected bits.
    labels=monomials(n)
    quad_mask=((1<<len(labels))-1)^((1<<(1+n))-1)
    edges=0
    for alpha,u,z in product(range(N),repeat=3):
        x=alpha^u
        P=q[z]
        base_r=(P & (vals[alpha]^1)).bit_count()&1
        base_l=(P & vals[u]).bit_count()&1
        for idx,m in enumerate(labels[1+n:],1+n):
            if not P>>idx&1: continue
            lo=m&-m;hi=m^lo
            base_l^=int(bool(alpha&lo) and bool(u&hi))^int(bool(alpha&hi) and bool(u&lo))
        for b in (range(2) if P&quad_mask else range(1)):
            sr=(-1)**(base_r^b);sl=(-1)**(base_l^b)
            # Flip the constant added at the left for delta interpolation.
            # This bit difference is an integer unit, also valid in characteristic two.
            right_bit=base_r^b
            left_delta_bit=(base_l^b)^1
            assert A[x][z]*(left_delta_bit-right_bit)==((1-2*right_bit) if x==z else 0)
            coeff=A[x][z]*(sr+sl)
            assert coeff==(2*sr if x==z else 0)
            edges+=1
    print(f"n=5 exact rank 2+2, two 16-point classes, 1024 matrix entries; {edges} attainable projected root cases")
    return q


def newton_family(n):
    m=n//4
    mfac=factorial(m)
    v=2*m+((mfac&-mfac).bit_length()-1)
    scale=1<<v
    def polynomial(t):
        top=scale*prod(4*j-t for j in range(1,m+1))
        bottom=(4**m)*mfac
        out,rem=divmod(top,bottom)
        assert not rem
        return out
    values=[polynomial(t) for t in range(n+1)]
    # Values on integer points and Newton basis by forward differences.
    coeffs=[]
    layer=values.copy()
    while layer:
        coeffs.append(layer[0])
        layer=[y-x for x,y in zip(layer,layer[1:])]
    assert all(x==0 for x in coeffs[m+1:])
    assert all(sum(c*comb(t,j) for j,c in enumerate(coeffs[:m+1]) if j<=t)==values[t] for t in range(n+1))
    assert all(values[t]*2*int(t%4==0)==(2*scale if t==0 else 0) for t in range(n+1))
    if n<=8:
        high=(1<<n)-1
        for z in range(1<<n):
            data=[int((x^z).bit_count()%4==0)^int(x.bit_count()%4==0) for x in range(1<<n)]
            for i in range(n):
                for x in range(1<<n):
                    if x>>i&1: data[x]^=data[x^(1<<i)]
            assert all(data[i]==0 for i in range(high+1) if i.bit_count()>2)
    return v, sum(comb(n,j) for j in range(m+1))


if __name__=="__main__":
    exact_32()
    for n in (4,5,6,7,8,9):
        blocks,changes=partition(n)
        sign_quadratics(n,blocks)
        print(f"n={n}: {len(blocks)} independent classes, max size {max(map(len,blocks))}, exchanges {changes}")
    for n in (5,8,12,16,24,32,64,128):
        v,r=newton_family(n)
        print(f"distance mod four, n={n}: scale 2^{v+1}, rank at most {r}")
