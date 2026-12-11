"""An independent exact lowering and quotient check, no archive code imported."""
from itertools import product, combinations
from math import comb

def add(x,y):
    return (x%3+y%3)%3 + 3*((x//3+y//3)%3)
def neg(x):
    return -x%3 + 3*(-(x//3)%3)
def mul(x,y):
    # x=a+b*i, i^2=-1 in F_9.
    a,b=x%3,x//3; c,d=y%3,y//3
    return (a*c-b*d)%3+3*((a*d+b*c)%3)
def power(x,h):
    y=1
    for _ in range(h): y=mul(y,x)
    return y
def convert(vals):
    return add((vals[0]+vals[1])%3,3*((vals[2]+vals[3])%3))
coeff={5:2,7:2}
for b in range(3):
    k=[sum(c*comb(j,d)*b**(j-d) for j,c in coeff.items() if j>=d)%3
       for d in range(8)]
    assert k[0]==b and k[1]==k[3]==0
def value(mask,y):
    bits=[(mask>>p)&1 for p in range(4)]
    zeta=convert([(y[0]-y[p+1])%3 for p in range(4)])
    alpha=convert([1-x for x in bits])
    invariant=add(mul(alpha,y[0]),neg(zeta))
    out=y[0] if mask==15 else 0
    for e,c in coeff.items():
        out=add(out,mul(c,mul(power(alpha,8-e),power(invariant,e))))
    return out
def shifted(mask, y, sign):
    return [(y[0]+sign)%3]+[(y[p+1]+sign*((mask>>p)&1))%3 for p in range(4)]
def check_lower():
    calls=0
    for y in product(range(3),repeat=5):
        row=[value(mask,y) for mask in range(16)]
        for mask in range(16):
            for sign in [-1,1]:
                new=value(mask, shifted(mask,y,sign))
                assert add(new,neg(row[mask])) == ((sign if mask==15 else 0)%3)
                calls+=1
        # Ternary-signed Boolean Möbius inversion with coefficients in F9.
        for p in range(4):
            for mask in range(16):
                if mask>>p&1:
                    row[mask]=add(row[mask],neg(row[mask^(1<<p)]))
        assert all(row[m]==0 for m in range(16) if m.bit_count()>2)
    print("P=2Z^5+2Z^7, gap 2 on all ternary shifts; two repeated basis pairs, F9")
    print(calls,"signed lowering identities;",3**5,"full mask-Mobius degree checks")
def check_quotient():
    checks=0
    # A genuinely non-invariant directional difference f(t+w)-f(t).
    lifts=lambda a: ((a+1)**2-a**2)%3
    assert [lifts(a) for a in range(3)] == [1,0,2]
    # V=F3^2, section through x, direction w=(0,1).
    for x,y,b in product(range(3),repeat=3):
        for i,j in product(range(3),repeat=2):
            if not i+j: continue
            def difference(t):
                z=(y+b*(t-x))%3
                return t**i*((z+1)**j-z**j)%3
            f=[difference(t) for t in range(3)]
            assert f[x]==(x**i*((y+1)**j-y**j))%3
            # degree <=i+j-1 after substitution
            if i+j<=2: assert (f[2]-2*f[1]+f[0])%3==0
            if i+j==1: assert len(set(f))==1
            checks+=1
    print("three lifts of the naive quotient first difference:",[lifts(a) for a in range(3)])
    print(checks,"affine-section monomial checks")
check_lower()
check_quotient()
