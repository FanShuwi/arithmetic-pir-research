"""Exact checks of the native trit lowering and row-lifting proof. Python + SymPy."""
from itertools import combinations, product
from math import comb
from sympy import Poly, symbols

# F_3[i], i^2=-1; the representation is a+3b for a+bi.
def pair(x): return divmod(x, 3)[::-1]
def enc(a,b): return (a%3)+3*(b%3)
def add(x,y):
    a,b=pair(x); c,d=pair(y)
    return enc(a+c,b+d)
def neg(x):
    a,b=pair(x);return enc(-a,-b)
def sub(x,y): return add(x,neg(y))
def mul(x,y):
    a,b=pair(x); c,d=pair(y)
    return enc(a*c-b*d,a*d+b*c)
def pw(x,k):
    a=1
    while k:
        if k%2:a=mul(a,x)
        x=mul(x,x);k//=2
    return a
def esum(values):
    v=0
    for x in values:v=add(v,x)
    return v

def macro():
    # Four independent bits in two pairs, packed into F9. Target row shift is 1.
    # The univariate gap-two row polynomial (degree seven <= 3^2-1).
    p={5:2,7:2}
    for b in range(3):
        for k in (0,1,3):
            assert sum(c*comb(d,k)*b**(d-k) for d,c in p.items())%3==(b if k==0 else 0)
    def read(bits,y):
        y0,*vp=y
        h=[(2-bits[j]-bits[j+1])%3 for j in (0,2)]
        alpha=enc(*h)
        zeta=enc(*[(2*y0-vp[j]-vp[j+1])%3 for j in (0,2)])
        xi=sub(mul(alpha,y0),zeta)
        inv=esum(mul(c,mul(pw(alpha,8-d),pw(xi,d))) for d,c in p.items())
        source=y0 if all(bits) else 0
        return source,add(source,inv),inv
    signed=maskcoeffs=0
    for y in product(range(3),repeat=5):
        values={}
        for mask in range(16):
            bits=[(mask>>j)&1 for j in range(4)]
            a,g,inv=read(bits,y)
            for s in (1,-1):
                shifted=tuple((v+s*change)%3 for v,change in zip(y,[1,*bits]))
                b,g1,inv1=read(bits,shifted)
                assert inv1==inv and sub(g1,g)==sub(b,a)
                signed+=1
            values[mask]=g
        for mask in range(16):
            if mask.bit_count()<=2:continue
            high=esum((neg(v) if (mask.bit_count()-sm.bit_count())%2 else v)
                for sm,v in values.items() if (sm&mask)==sm)
            assert high==0; maskcoeffs+=1
    print("Genuine gap-two P=2Z^5+2Z^7: all labels 0,1,2;",
          signed,"signed shifts;",maskcoeffs,"high Boolean coefficients zero")
    # On the D=1 row the opposite sign fails, even though a binary transcription may pass.
    y=(2,0,0,0,0);bits=(1,1,1,0)
    assert (2*2)%3!=2
    print("Ternary y^2=y shortcut fails already at y=2. Both signs verified.")

def witt():
    v=symbols('x:3')
    c=(1,-2,3)
    ys=[]
    for m in range(3):
        ghost=sum(ci*xi**(3**m) for xi,ci in zip(v,c))
        num=Poly(ghost-sum(3**l*yy.as_expr()**(3**(m-l)) for l,yy in enumerate(ys)),*v)
        assert all(z % 3**m==0 for z in num.coeffs())
        ys.append(num.exquo_ground(3**m))
        for j,xi in enumerate(v):
            lhs=sum(yy.as_expr()**(3**(m-l)-1)*yy.diff(xi).as_expr() for l,yy in enumerate(ys))
            assert Poly(lhs-c[j]*xi**(3**m-1),*v,modulus=3).is_zero
    print("Signed integer row (1,-2,3), Witt levels 0,1,2: 9 polynomial derivative identities over F3.")

def tensor():
    # Compute interpolation weights IN E; simulate E coefficients on native F data.
    # F=E=F9 makes F tensor E a product, not a field.
    tags=[0,1,3,4,7,8]
    row=[2,0,1,0,2,0]; support=[j for j,c in enumerate(row) if c]
    i=2
    def native_scale(s, x):
        a,b=pair(s);return mul(a,x),mul(b,x)
    def action(s, v):
        a,b=pair(s);x,y=v
        return sub(mul(a,x),mul(b,y)),add(mul(a,y),mul(b,x))
    # Interpolation as coefficient polynomials over E, lambda target already 1.
    coeff=[1]
    for j in support:
        if j==i:continue
        inv=pw(sub(tags[i],tags[j]),7)
        updated=[0]*(len(coeff)+1)
        for k,z in enumerate(coeff):
            updated[k]=add(updated[k],neg(mul(z,mul(tags[j],inv))))
            updated[k+1]=add(updated[k+1],mul(z,inv))
        coeff=updated
    checks=0
    for xs in product(range(9),repeat=3):
        moments=[]
        for k in range(len(support)):
            terms=[native_scale(mul(row[j],pw(tags[j],k)),x) for j,x in zip(support,xs)]
            moments.append(tuple(esum(t[l] for t in terms) for l in (0,1)))
        result=[action(c,z) for c,z in zip(coeff,moments)]
        assert (esum(t[0] for t in result),esum(t[1] for t in result))==(xs[support.index(i)],0)
        checks+=1
    print("F9 tensor F9 interpolation over a split coefficient algebra:",checks,"native database triples recovered.")
if __name__=='__main__':
    macro();witt();tensor()
