"""Exact finite tests of PAIRING/KEYS/MIXED. Python 3.10+, standard library."""
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as Fr
from math import comb, prod

def rank(words):
    P={}
    for z in words:
        while z:
            c=z.bit_length()
            if c not in P:
                P[c]=z
                break
            z^=P[c]
    return len(P)

def b(x,i):
    return (x>>i)&1

def plane():
    # All coins, all binary databases. A nonlinear extra bit is included in H.
    U=range(4)
    D=range(16)
    profile=[[(x^r) for x in U] for r in U]
    assert all(sorted(row)==list(U) for row in profile)
    assert all(sorted(row)==list(U) for row in zip(*profile))
    def H(x,z):
        return b(z,x)^(b(z,1)&b(z,0))
    def Y(r,z):
        return sum((b(z,x)^H(profile[r][x],z))<<x for x in U)
    joint=[]
    widths=[]
    for r in U:
        B=[1<<x ^ (1<<(r^x)) for x in U]
        widths.append(rank(B))
        joint.extend(B)
        for z,x in product(D,U):
            assert b(Y(r,z),x)^H(r^x,z)==b(z,x)
    assert max(widths)==2 and rank(joint)==3
    print('linear part ranks at seeds / stacked',widths,rank(joint))
    print('nonlinear correction image sizes',[len(set(Y(r,z) for z in D)) for r in U])
    # A different one-bit instance. The decoder can ignore the left answer
    # selectively when the right names that bit of the stored data by itself.
    ignored=0
    def right(r,z):
        return (Y(r,z),b(z,r))
    for r in U:
        for x in U:
            assert len({right(r,z) for z in D})<=16
            for z in D:
                y,l=right(r,z)
                if r==x and l==1:
                    out=1
                    ignored+=1
                else:
                    out=b(y,x)^H(r^x,z)
                assert out==b(z,x)
    assert ignored==32
    print('one-bit arbitrary decoder, edges ignoring bit',ignored,'of',len(U)**2*len(D))
    # All 2^16 edge domains, including ones very far from Cartesian products.
    nv=0
    for mask in range(65536):
        sets=[sum(b(mask,(p^x)*4+x) for x in U) for p in U]
        count=sum(b(mask,(r^x)*4+y)*b(mask,(r^y)*4+x) for r,x,y in product(U,repeat=3))
        assert count==sum(k*k for k in sets)
        assert count*4>=mask.bit_count()**2
        nv+=1
    print('edge domains with exact density identity',nv)
    for z,x,y,r in product(D,U,U,U):
        c=b(z,x)^b(z,y)^H(r^x^y,z)
        assert c==b(z,y)^b(Y(r^y,z),x)
        assert c==b(z,x)^b(Y(r^x,z),y)
        d=x^y
        assert c==b(z,x)^b(z,x^d)^H(r^d,z)

def learning():
    # No independent observations assumption. Worst fixed rule with one bit
    # wrong on some rows. Exhaust all two-word column lists, truths, row
    # words, domains. Exact one-column error over all multinomial counts.
    m=3
    n=6
    from math import factorial
    seq=[(x,factorial(n)//prod(factorial(i) for i in x)) for x in product(range(n+1),repeat=m) if sum(x)==n]
    assert sum(z for _,z in seq)==m**n
    w=range(1<<m)
    maxloss=Fr(0)
    mismatch=dist=0
    for A,yhat in product(w,w):
        for v0,v1 in combinations(w,2):
            d=[(yhat^v)&A for v in (v0,v1)]
            u=[tuple(b(z,i) for i in range(m)) for z in d]
            wins=sum(mul for t,mul in seq if sum(t[i]*(u[0][i]-u[1][i]) for i in range(m))>0)
            for Y in w:
                z0,z1=[((Y^v)&A).bit_count() for v in (v0,v1)]
                zrow=((Y^yhat)&A).bit_count()
                Z=Fr((m**n-wins)*z0+wins*z1,m**(n+1))
                excess=Z-Fr(3*zrow+2*min(z0,z1),m)
                assert excess<=Fr(16,n)
                maxloss=max(excess,maxloss)
                dist+=1
    assert maxloss>0
    print('sampled row predictor tests',dist,'max error above 3 row + 2 column',maxloss)

def diff(vals,p,d,m):
    def plus(x,y):
        z=0
        place=1
        while x or y:
            z+=place*((x%p+y%p)%p)
            x//=p
            y//=p
            place*=p
        return z
    return tuple(sum(vals[plus(i,j)] for j in d)%m for i in range(len(vals)))

def powers():
    # Translation-invariant group box. Complete list of shift multisets at
    # each step (one shift can be fixed to 0 by translation). It suffices to
    # start with a point mass because translations commute and span all words.
    for p,k,h in [(2,2,2),(2,3,2),(3,1,2),(3,2,1),(5,1,1)]:
        q=p**k
        L=(p-1)*(k+h-1)
        masks=[(0,)+s for s in combinations_with_replacement(range(q),p-1)]
        layers=[{(1,)+(0,)*(q-1)}]
        for _ in range(L):
            layer={diff(W,p,D,p**h) for W in layers[-1] for D in masks}
            layers.append(layer)
        assert all(len(set(w))==1 for w in layers[-1])
        assert any(len(set(w))>1 for w in layers[-2])
        print('p k h and reachable point-mass outputs by depth',p,k,h,[len(s) for s in layers])
    # Wrong shortcut: binary pairing is not a ternary positive-sum test.
    assert len(set(diff((0,1,2),3,(0,1),3)))>1

def mixed():
    # Two stages on a trit then one on a bit. All shifts, cross-alphabet
    # injection and both actual residue components, including large carries.
    q=6
    trials=0
    for f in product(range(q),repeat=3):
        for a in combinations_with_replacement(range(3),2):
            g=diff(f,3,(0,)+a,q)
            for c in combinations_with_replacement(range(3),2):
                j=diff(g,3,(0,)+c,q)
                assert len(set(i%3 for i in j))==1
                for D in [(0,0),(0,1)]:
                    for e0,e1 in combinations(range(3),2):
                        ff=diff([j[e0],j[e1]],2,D,q)
                        assert ff[0]==ff[1]
                        trials+=1
    print('mod 6 full composed last shifts tested',trials)
    # A fixed test point, three arity stages, w=3. Exact pair collision
    # calculation without enumerating all histories: every earlier common
    # map is injective, the two first different translations are uniform.
    a=[3,3,2]
    w=3
    leaves=list(product(*(range(p) for p in a)))
    counts=Counter()
    for x,y in combinations(leaves,2):
        j=next(i for i in range(len(a)) if x[i]!=y[i])
        q=a[j]**w
        same=sum((v+2)%q==(u+3)%q for v,u in product(range(q),repeat=2))
        assert Fr(same,q*q)==Fr(1,q) and Fr(1,q)<=Fr(1,2**w)
        counts[j]+=1
    print('distinct leaf pairs by first separation',sorted(counts.items()))

def sharpness():
    # Conditional sampling can fail if done on the diagonal to begin with.
    m=8
    arr=[[1<<x if x==y else 0 for y in range(m)] for x in range(m)]
    assert max(rank(a) for a in arr+list(zip(*arr)))==1
    assert rank(arr[x][x] for x in range(m))==m
    # Check the induction numerically using rational upper roundings only.
    for L,b0,P in product((1,2,4,7), (0,1,30), (1,3,8)):
        u0=b0
        mu=Fr(1,2*P)
        for j in range(L):
            dt=Fr(1,256*16**(L-j))
            R=8*(u0+2)/(dt*mu*mu)
            t=-(-R.numerator//R.denominator)
            v=t*(u0+1)
            assert (v+1)*dt*mu*mu<=32*(u0+1)**2
            u0=v
            mu=mu**2/2
        assert mu==Fr(2,(4*P)**(1<<L))
        assert u0+1<=((b0+1)*2**(13+4*L)*(4*P)**L)**(1<<L)
    print('diagonal-only counterexample ranks 1 8; 36 rounding checks OK')

if __name__=='__main__':
    plane()
    learning()
    powers()
    mixed()
    sharpness()
