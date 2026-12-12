"""Two integer layers of STRICT. SymPy 1.14, Python 3.10+, no modular inverses
on record values. Tiny instances, not the asymptotic local table parameters."""
from itertools import product
from math import comb,prod,gcd
from functools import reduce
import sympy as sp
from sympy.polys.matrices.normalforms import smith_normal_decomp
from sympy.ntheory.modular import crt


def words(q,R,H,d):
    allseq=list(product(range(R+1),repeat=H))
    W=[x for x in allseq if x.count(0)<=(q-1)*d]
    rows=[t for t in allseq if sum(t.count(j)%q!=0 for j in range(1,R+1))<=d]
    A=sp.Matrix([[int(all(i==0 or i==j for i,j in zip(r,w))) for w in W] for r in rows])
    D,U,V=[x.to_Matrix() for x in smith_normal_decomp(A.to_DM())]
    assert U*A*V==D
    b=U[:,0]
    sol=sp.zeros(A.cols,1)
    for i,c in enumerate(b):
        if c:
            assert i<A.cols and D[i,i]
            sol[i]=c/D[i,i]
    x=V*sol
    den=sp.ilcm(*[z.q for z in x])
    rem=den
    while rem%q==0:rem//=q
    assert rem==1
    e=sp.zeros(A.rows,1); e[0]=den
    assert A*(den*x)==e
    print("words q R H d, matrix, integral normalization, support",q,R,H,d,A.shape,den,
          sum(bool(z) for z in x))


def column(b,x):return sp.Matrix([x]+[0]*(b-1))


def nodes(M,primes,b):
    if b==1:return [sp.Matrix([[i]]) for i in range(M)]
    polys=[]
    X=sp.symbols('X')
    for p in primes:
        pr=next(f for f in product(range(p),repeat=b) if
                sp.Poly(X**b+sum(c*X**j for j,c in enumerate(f)),X,modulus=p).is_irreducible)
        polys.append(pr)
    def lift(v):return int(crt(primes,v)[0])
    coeff=sp.Matrix([lift(row) for row in zip(*polys)])
    T=sp.eye(b)[:,1:].row_join(-coeff)
    return [sum((lift([i//p**k%p for p in primes])*T**k
                   for k in range(b)),sp.zeros(b,b)) for i in range(M)]


def investigate(M=7,H=4):
    groups={1:[]}
    for p in sp.primerange(2,M):
        b=1
        while p**b<M:b*=2
        groups.setdefault(b,[]).append(p)
    data=[5,-12,97,8,99,-21,83]
    bits=[1]*H
    pads=[[((i*23+13*j+6)%31)-3 for i in range(M)] for j in range(H)]
    Ds=[]; ans=[]
    for b,P in sorted(groups.items()):
        E=sp.eye(b); zero=sp.zeros(b,b)
        Z=nodes(M,P,b)
        A=sp.Matrix.vstack(*(sp.Matrix.hstack(*(z**j for j in range(M))) for z in Z))
        det=int(A.to_DM().det())
        assert det and gcd(det,prod(P))==1
        Ds.append(det)
        f=sp.Matrix.vstack(*(column(b,v) for v in data))
        h,w=A.to_DM().inv_den()
        coeff=(h.to_Matrix()*f)*(det/sp.Integer(w))
        assert A*coeff==det*f and all(v.is_Integer for v in coeff)
        coeff=[coeff[j*b:(j+1)*b,:] for j in range(M)]
        def dot(poly):
            return sum((f0*c0 for f0,c0 in zip(poly,coeff)),sp.zeros(b,1))
        def mul(x,y):
            return [sum((x[j]*y[k-j] for j in range(k+1)),zero) for k in range(M)]
        one=[E]+[zero]*(M-1)
        def share(pad):
            return [sum((x*t**k for t,x in zip(Z,pad)),zero) for k in range(M)]
        # Build right coefficients without access to the target node.
        B=[share(row) for row in pads]
        R=[sp.zeros(b,1) for _ in range(H)]
        for mask in range(1,1<<H):
            z=one
            for i,t in enumerate(B):
                if mask>>i&1:z=mul(z,t)
                else:z=[v*bits[i] for v in z]
            for j in range(mask.bit_count()):
                R[j]+=(-1)**j*comb(mask.bit_count()-1,j)*dot([zero]*j+z[:M-j])
        rows=[]
        for i,T in enumerate(Z):
            L=one
            for j,row in enumerate(pads):
                y=[x+bits[j]*(k==i) for k,x in enumerate(row)]
                L=mul(L,share(y))
                if j:L=mul(L,[E,-T]+[zero]*(M-2))
            rec=dot(L)-sum((T**j*v for j,v in enumerate(R)),sp.zeros(b,1))
            assert rec==column(b,det*data[i])
            rows.append(int(rec[0]))
        ans.append(rows)
        print("terminal rank, assigned primes, determinant bits, determinant mod 2,3,5",
              b,P,abs(det).bit_length(),[det%p for p in (2,3,5)])
    co=[1];g=Ds[0]
    for v in Ds[1:]:
        a,b,g=map(int,sp.gcdex(g,v))
        co=[u*a for u in co]+[b]
    assert g==1 and sum(a*b for a,b in zip(co,Ds))==1
    out=[sum(a*b for a,b in zip(co,row)) for row in zip(*ans)]
    assert out==data
    print("terminal scalar fails mod 2,3,5; joint gcd / recovered integers",g,out)
    assert all(Ds[0]%p==0 for p in (2,3,5))


if __name__=='__main__':
    assert __debug__
    words(2,3,3,1)
    words(3,3,3,1)
    investigate()
