"""Private. Exact integer and F3 checks of full-offset chirp dictionaries."""
from itertools import combinations, product
from math import prod
from fractions import Fraction
def dot(x,y): return (x&y).bit_count()&1
def sg(x): return -1 if x&1 else 1
def Q(a,x): return sum(dot(v,x) for j,v in enumerate(a) if (x>>j)&1)&1
def pol(a): return tuple(sum((((a[i]>>j)^(a[j]>>i))&1)<<j for j in range(len(a))) for i in range(len(a)))
def brank(a):
    bs={}
    for row in a:
        while row:
            j=row.bit_length()-1
            if j not in bs:
                bs[j]=row
                break
            row^=bs[j]
    return len(bs)
def frank(mat,p=3):
    bs={}
    for row in mat:
        y=[x%p for x in row]
        for j in sorted(bs):
            if y[j]: y=[(b-y[j]*v)%p for b,v in zip(y,bs[j])]
        if any(y):
            j=next(i for i,v in enumerate(y) if v)
            bs[j]=[(v*pow(y[j],-1,p))%p for v in y]
    return len(bs)
def walsh(f):
    h=list(f); s=1
    while s<len(h):
        for i in range(0,len(h),2*s):
            for j in range(i,i+s):h[j],h[j+s]=h[j]+h[j+s],h[j]-h[j+s]
        s*=2
    return h
def alternating_examples():
    stats=0
    for m in (2,4,6):
        cells=list(combinations(range(m),2))
        total=1<<len(cells); full=0
        for a in range(total):
            C=[0]*m
            for j,(i,k) in enumerate(cells): C[i]|=((a>>j)&1)<<k
            r=brank(pol(C));full+=r==m
            if m<=4 or a%499==0:
                spec=walsh([sg(Q(C,x)) for x in range(1<<m)])
                assert sum(bool(f%3) for f in spec)==1<<r
                if r==m:
                    H=[[v*spec[i^k]%3 for k in range(1<<m)] for i,v in enumerate([1]*(1<<m))]
                    assert frank(H)==1<<m
                    sb=[(v*pow(spec[0],-1,3))%3 for v in spec]
                    for t in range(1<<m):
                        ch=[(sb[t^k]*sb[k]*sb[t])%3 for k in range(1<<m)]
                        mask=sum(int(ch[1<<j]==2)<<j for j in range(m))
                        assert ch==[sg(dot(mask,k))%3 for k in range(1<<m)]
                stats+=1
        theory=prod(Fraction((1<<(2*i-1))-1,1<<(2*i-1)) for i in range(1,m//2+1))
        assert theory==Fraction(full,total)
        print("tail bits, nondegenerate forms / all",m,full,total,str(theory))
    print("quadratic Fourier checks over F3",stats)
def projection():
    n,h=6,1; m=n-2*h; size=1<<m
    # Arbitrary M=16 real beta and all tested initial addresses. Work in both Fourier bases.
    cases=0
    for alpha,u,seed in product((0,3,15,33),(2,17,52),(0,1,2)):
        C=tuple((((seed+2)*59 + j*13+j*j*7)^(1<<((j+1)%n)))&63 for j in range(n))
        D=[];b=[]
        for j in range(n):
            drow=0
            for k in range(n):
                a=(alpha>>j)&1; c=(C[j]>>k)&1
                beta=(2*c+((j+k)&1)-a)%16; y=(beta+a*sg(u>>k))%16
                drow|=((y>>1)&1)<<k
                assert ((c^((y>>1)&1)) == (a&((u>>k)&1)))
            D.append(drow)
        for v in (1,2,5):
            # g is coefficient of fhat(T), with each pair planted by 01−10.
            row=[]
            for t in range(size):
                value=0
                for aa in (1,2):
                    a=(t<<2)|aa
                    localhat=sg(aa>>1)-sg(aa&1)
                    value+=localhat*sg(Q(D,a)^dot(a,v))
                row.append(value)
            tail=tuple(z>>2 for z in C[2:])
            hvec=[a*sg(Q(tail,t)) for t,a in enumerate(row)]
            allowed=(1<<h)*4
            assert sum(int(x%3!=0) for x in walsh(hvec))<=allowed
            cases+=1
    print("honest M=16 matrix update and anchor contraction",cases)
def actual_minrank():
    # n=2, full symmetric tail form. Honest alpha=0, fixed right query, all four targets.
    n=2; size=1<<n
    C=(2,0)
    # L returns ONE named native chirp read on its own u as translation.
    # g_u(v)=Walsh((-1)^{Q_C+u.t})(v) represents its measurements on raw x(v).
    H=tuple(tuple(z%3 for z in walsh([sg(Q(C,t)^dot(u,t)) for t in range(size)])) for u in range(size))
    I=tuple(tuple(int(i==j) for j in range(size)) for i in range(size))
    ranks={}
    for w in product(range(3),repeat=size):
        z=frank([[a-k*b for a,b in zip(i,j)] for i,j,k in zip(I,H,w)])
        ranks.setdefault(z,w)
    kr=min(ranks)
    assert kr==1
    print("native F3 full honest singleton alpha=0, polar rank=2; bare/optimal-linear-right rank",size,kr,"coefficients",ranks[kr])
def sparse_box():
    # Four physical groups of 4 labelled slots each. Choose one slot per group.
    b=2; B=1<<b; blocks=2; gdim=b*blocks; size=1<<gdim; n=2*blocks*B
    modes=lambda x,side:sum(1<<((side*blocks+i)*B+((x>>(b*i))&(B-1))) for i in range(blocks))
    C=[0]*n
    for j in range(blocks):
        for vx,vy in product(range(B),repeat=2):
            if dot(vx,vy): C[j*B+vx]|=1<<((blocks+j)*B+vy)
    H=[]
    for x in range(size):
        row=[]
        for y in range(size):
            t=modes(x,0)|modes(y,1)
            assert t.bit_count()==4 and Q(C,t)==dot(x,y)
            row.append(sg(Q(C,t)))
        H.append(row)
    assert frank(H)==size
    # For arbitrary nonzero linear combinations of up to three readout rows,
    # the residual-rank certificate applies on this box.
    checks=0
    for k in range(1,4):
        for ks in combinations(range(size),k):
            for w in product((1,2),repeat=k):
                f=[sum(e*sg(dot(v,t)) for v,e in zip(ks,w))%3 for t in range(size)]
                assert k*sum(bool(v) for v in f)>=size
                checks+=1
    print("low-weight physical monomials, full pair bilinear Fourier submatrix",size,"nonzero row combinations",checks)

def partial_rank():
    h=[[sg(dot(a,b)) for b in range(8)] for a in range(8)]
    checks=0
    for a in range(1,256):
        A=[i for i in range(8) if (a>>i)&1]
        for b in range(1,256):
            B=[j for j in range(8) if (b>>j)&1]
            r=frank([[h[i][j] for j in B] for i in A])
            assert 8*r>=len(A)*len(B)
            checks+=1
    print("all nonempty paired subsets of 8x8 Walsh over F3, rank mass",checks)
if __name__=="__main__":
    alternating_examples();projection();actual_minrank();sparse_box();partial_rank()
