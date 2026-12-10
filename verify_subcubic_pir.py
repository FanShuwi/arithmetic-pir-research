"""Exact finite checks for the grouped local translation table for arithmetic PIR.

Python 3.10+ and SymPy 1.14. The finite tests do not prove any asymptotic bound.
"""
from itertools import product
from math import gcd

from sympy import Matrix, ZZ, eye, zeros
from sympy.matrices.normalforms import smith_normal_decomp


def roots(ell):
    return ((1,), (-1,)) if ell == 2 else ((1, 0), (0, 1), (-1, -1))


def root_action(ell, exponent):
    """Multiplication by a group character in the integral power basis."""
    if ell == 2:
        return Matrix([[(-1) ** (exponent % 2)]])
    return Matrix([[0, -1], [1, -1]]) ** (exponent % 3)


def finite_table(ell, k, H, d, offsets):
    group = list(product(range(ell), repeat=k))
    eta = [e for e in group if sum(x != 0 for x in e) < d]
    constraints = list(product(range(H + 1), eta, offsets))
    # Eta=0 allows integer-valued tables even on the ternary branch.
    degree = (ell - 1) if len(eta) > 1 else 1
    values = roots(ell)
    def lookup(s, B, q):
        lift = sum((values[x] for x in q), ())
        return q, tuple(b+s*v for b, v in zip(B,lift))

    keys = sorted({lookup(s,B,q) for s,_,B in constraints for q in group})
    locations = {y:i for i,y in enumerate(keys)}
    A = zeros(len(constraints)*degree, len(keys)*degree)
    b = zeros(A.rows,1)
    for row,(s,e,B) in enumerate(constraints):
        for q in group:
            col = locations[lookup(s,B,q)]
            block = (root_action(ell, -sum(t*x for t,x in zip(e,q)))
                     if degree > 1 or ell==2 else eye(1))
            A[row*degree:(row+1)*degree, col*degree:(col+1)*degree] = block
        if s==0 and not any(e):
            b[row*degree] = ell**k
    D,M,N = smith_normal_decomp(A, domain=ZZ)
    assert D == M*A*N
    diag=[abs(int(D[i,i])) for i in range(A.rows)]
    assert all(diag), 'deficient'
    for entry in diag:
        x=entry
        while x % ell == 0:
            x//=ell
        assert x==1, (ell,entry)
    rhs=M*b
    scale=1
    for i,entry in enumerate(diag):
        scale=max(scale, entry//gcd(abs(int(rhs[i])),entry))
    free=zeros(A.cols,1)
    for i in range(A.rows):
        free[i]=scale*rhs[i]/D[i,i]
        assert free[i].is_Integer
    table=N*free
    assert A*table==scale*b
    # Recompute every equation from its translated lookup addresses.
    # Do not call the matrix-construction code for multiplication here.
    for s,e,B in constraints:
        totals=[0]*degree
        for q in group:
            where=locations[lookup(s,B,q)]*degree
            re=int(table[where])
            phase=(-sum(t*x for t,x in zip(e,q))) % ell
            if degree==2:
                im=int(table[where+1])
                rx,ry=values[phase]
                totals[0]+=re*rx-im*ry
                totals[1]+=re*ry+im*rx-im*ry
            else:
                totals[0]+=re*(values[phase][0] if ell==2 else 1)
        expected=ell**k*scale*int(s==0 and not any(e))
        assert totals==[expected]+[0]*(degree-1)
    # Lift the local phase to physical coordinates. For ell=3 each phase is
    # u[2j]-u[2j+1]; nonzero Fourier motion then erases exactly one physical
    # position. Compute every group coefficient and its physical descendant.
    # The ternary ring products are again explicit integer pairs.
    if d==2:
        high_count = 0
        for S in range(H+1):
            for B in offsets:
                for e in group:
                    re, im = 0, 0
                    for q in group:
                        base_index=degree*locations[lookup(S,B,q)]
                        vr=int(table[base_index])-scale*int(S==0)
                        vi=int(table[base_index+1]) if degree==2 else 0
                        phase=(-sum(v*x for v,x in zip(e,q)))%ell
                        if ell==2:
                            re+=values[phase][0]*vr
                        else:
                            x,y=values[phase]
                            re+=vr*x-vi*y
                            im+=vr*y+vi*x-vi*y
                    if (re,im)==(0,0):
                        continue
                    if ell==2:
                        descendant=[(1+v)%ell for v in e]
                    else:
                        descendant=[a for v in e for a in ((1+v)%ell,(1-v)%ell)]
                    assert len(descendant)-sum(x!=0 for x in descendant)>=d
                    high_count+=1
        assert high_count > 0
        print('nonzero residual Fourier coefficients meeting physical erasure',ell,high_count,
              flush=True)
    return (A.rows,A.cols), {x:diag.count(x) for x in sorted(set(diag))}, scale


def factors(n):
    out=[]
    d=2
    while d*d<=n:
        if n%d==0:
            out.append(d)
            while n%d==0:
                n//=d
        d+=1
    if n>1:
        out.append(n)
    return out


class FiniteField:
    """Small explicit finite fields, including characteristic two."""
    def __init__(self,p,poly):
        self.p=p
        self.m=len(poly)-1
        self.order=p**self.m
        vectors=list(product(range(p), repeat=self.m))
        self.digits=[tuple(reversed(x)) for x in vectors]
        self.encode=lambda x:sum(v*p**i for i,v in enumerate(x))
        def rawmul(a,b):
            t=[0]*(2*self.m-1)
            for i,x in enumerate(self.digits[a]):
                for j,y in enumerate(self.digits[b]):
                    t[i+j]+=x*y
            for i in range(len(t)-1,self.m-1,-1):
                for j,c in enumerate(poly[:-1]):
                    t[i-self.m+j]-=t[i]*c
            return self.encode(v%p for v in t[:self.m])
        def rawpow(x,k):
            out=1
            while k:
                if k&1:
                    out=rawmul(out,x)
                x=rawmul(x,x)
                k//=2
            return out
        M=self.order-1
        g=next(x for x in range(2,self.order) if rawpow(x,M)==1 and
               all(rawpow(x,M//r)!=1 for r in factors(M)))
        self.exp=[1]
        for _ in range(1,M):
            self.exp.append(rawmul(self.exp[-1],g))
        assert len(set(self.exp))==M
        self.log={x:i for i,x in enumerate(self.exp)}

    def sub(self,a,b):
        if self.p==2: return a^b
        if self.m==1: return (a-b)%self.p
        return self.encode((x-y)%self.p for x,y in zip(self.digits[a],self.digits[b]))

    def mul(self,a,b):
        return 0 if not a or not b else self.exp[(self.log[a]+self.log[b])%(self.order-1)]

    def inv(self,a):
        return self.exp[-self.log[a]]


def guard_rank(ell, field, primes, H, d, whole_groups=False, group_width=None):
    """Specialize the Laurent variables compatibly with the root representations."""
    exps=[]
    period=field.order-1
    assert period % ell==0
    ranges=[]
    for p in primes:
        width=group_width if group_width is not None else (p-1).bit_length()
        assert width >= (p-1).bit_length()
        ranges.append(range(len(exps),len(exps)+width))
        for bit in range(width):
            # T^{v(g)} is a constant times a primitive p-th root to g * ell^bit.
            assert period%(2*p if ell==2 else p)==0
            e=(period//p)*(ell**bit)
            exps.append((-e//2,e//2) if ell==2 else (-e,0,e))
    k=len(exps)
    assert min(sum((s-t)%p!=0 for p in primes) for s in range(H+1) for t in range(s))>=2*d-1
    # Enumerate just sparse mode data. d=2 in the nontrivial checks below.
    assert d==2
    if whole_groups:
        eta=[()]
        for block in ranges:
            for frequencies in product(range(ell),repeat=len(block)):
                if any(frequencies):
                    eta.append(tuple((i,x) for i,x in zip(block,frequencies) if x))
    else:
        eta=[()] + [((j,v),) for j in range(k) for v in range(1,ell)]
    columns=(H+1)*len(eta)
    pivots={}
    stride=10007
    order=ell**k
    assert gcd(order,stride)==1
    for a in range(order):
        idx=(a*stride)%order
        q=[]
        for _ in range(k):
            q.append(idx%ell)
            idx//=ell
        exp=sum(exps[j][q[j]] for j in range(k))
        row=[field.exp[(s*exp-(period//ell)*sum(q[j]*v for j,v in e))%period]
             for s in range(H+1) for e in eta]
        for col in range(columns):
            if row[col]==0: continue
            if col not in pivots:
                inv=field.inv(row[col])
                pivots[col]=[field.mul(inv,v) for v in row]
                break
            coeff=row[col]
            base=pivots[col]
            for j in range(col,columns):
                row[j]=field.sub(row[j],field.mul(coeff,base[j]))
        if len(pivots)==columns:
            return k,columns,a+1
    raise AssertionError((k,columns,len(pivots)))


def microcode(ell):
    """Rank-two simplex embedding. Exhaust every frequency and nonzero pattern."""
    columns=[c for c in product(range(ell),repeat=2) if any(c)]
    patterns=list(product(range(1,ell),repeat=len(columns)))
    ntests=0
    for eta in product(range(ell),repeat=2):
        if not any(eta):
            continue
        shift=[sum(v*c for v,c in zip(eta,h))%ell for h in columns]
        for t in patterns:
            child=[v*(1+h)%ell for v,h in zip(t,shift)]
            assert child.count(0)==ell
            ntests+=1
    return len(columns),ell,ntests


if __name__=='__main__':
    boxes=[
        (2,1,1,1,list(product(range(-2,3),repeat=1))),
        (3,1,2,1,list(product(range(-1,2),repeat=2))),
        (2,3,1,2,[(z,)*3 for z in (-1,0,1)]),
        (3,3,1,2,[(z,)*6 for z in (-1,0,1)]),
    ]
    for ell,k,H,d,B in boxes:
        print('table',ell,k,H,d,'shape / Smith counts / scale:',
              finite_table(ell,k,H,d,B),flush=True)
    # Phi_13 over F2 is irreducible because ord_13(2)=12.
    f2=FiniteField(2,[1]*13)
    f3=FiniteField(3,[1,0,0,0,1,1,1])
    large=FiniteField(2311,[0,1])
    print('jet ell=3, F_{2^12}:',guard_rank(3,f2,(3,5,7,13),3,2),flush=True)
    print('jet ell=3, F_2311:',guard_rank(3,large,(3,5,7,11),3,2),flush=True)
    print('jet ell=2, F_{3^6}, H=1 (omitted guard prime 3):',
          guard_rank(2,f3,(2,7,13),1,2),flush=True)
    print('jet ell=2, F_2311:',guard_rank(2,large,(3,5,7,11),3,2),flush=True)
    for ell in (2,3):
        print('microcode ell / width / erased / cases:',ell,microcode(ell),flush=True)
    print('whole-microgroup jet ell=2, F_2311:', 
          guard_rank(2,large,(3,5,7),2,2,whole_groups=True,group_width=3),flush=True)
    print('whole-microgroup jet ell=3, F_{2^12}:', 
          guard_rank(3,f2,(3,5,7),2,2,whole_groups=True,group_width=3),flush=True)
