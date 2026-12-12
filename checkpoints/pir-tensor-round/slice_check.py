"""A single generic gradient fails at degree<characteristic, a slice works.
All computations here are exact on the named finite fields.
"""
from itertools import product

p = 11
T = (1,0,0,0,0)


def rank(rows):
    basis = {}
    for row in rows:
        e = list(row)
        for i in range(len(e)):
            y = e[i]
            if not y % p:
                continue
            if i in basis:
                e = [(x-y*z)%p for x,z in zip(e,basis[i])]
            else:
                basis[i] = [x*pow(y,-1,p)%p for x in e]
                break
    return len(basis)


def data(t, x, y, u, v):
    q = (x*y+u*v)%p
    dq = (y,x,v,u)
    return (t**4*q%p, t*q**3%p,
            (4*t**3*q%p, *(t**4*c%p for c in dq)),
            (q**3%p, *(3*t*q**2*c%p for c in dq)))


def test_gradients():
    total, generic = 0, 0
    for x in product(range(p),repeat=5):
        t = x[0]
        f,g,df,dg = data(*x)
        assert (pow(f,3,p)-pow(t,p,p)*g)%p == 0
        assert all((3*f*f*a-t*b)%p==0 for a,b in zip(df,dg))
        if g:
            assert (pow(f,3,p)*pow(g,-1,p))%p == t
            # df has a nonzero nontarget coordinate.
            assert any(df[1:]) and rank([df,dg])==1 and rank([df,dg,T])==2
            generic += 1
        total += 1
    print("F11 all inputs",total,"nonzero g with rank 1 missing target",generic)
    gradients=[]
    coef = [0]*5
    for t,y in product(range(p),repeat=2):
        df = data(t,y,y,0,0)[2]
        gradients.append(df)
        # On F11, sum_{a != 0} a^m = -[10 divides m].
        for j,entry in enumerate(df):
            coef[j] += t**7*y**8*entry
    assert tuple(c%p for c in coef)==(4,0,0,0,0)
    assert rank(gradients)==rank(gradients+[T])==2
    print("two-variable slice, gradient span rank 2, u^3 v^2 coefficient",
          tuple(c%p for c in coef))


# Pair representation with w^2=-1, irreducible since p=3 mod 4.
def mul(x,y):
    a,b=x
    c,d=y
    return ((a*c-b*d)%p,(a*d+b*c)%p)


def power(x,n):
    a=(1,0)
    while n:
        if n&1:
            a=mul(a,x)
        x=mul(x,x)
        n//=2
    return a


def extension():
    n = 0
    for t,q in product(product(range(p),repeat=2),repeat=2):
        f=mul(power(t,4),q)
        g=mul(t,power(q,3))
        assert power(f,3)==mul(power(t,p),g)
        if g!=(0,0):
            obs=mul(power(f,3),power(g,p*p-2))
            assert obs==power(t,p)
            assert power(obs,p)==t
            n+=1
    print("F121 nonzero (t,Q), Frobenius inverse successes",n)


if __name__=="__main__":
    test_gradients()
    extension()
