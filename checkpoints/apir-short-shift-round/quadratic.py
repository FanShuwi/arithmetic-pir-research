"""Every monomial of the five-address-bit right-translation protocol."""
from itertools import product, combinations
from math import comb
from random import Random
from hashlib import sha256

n = 5
P = [(1,2,3,4), (0,2,3,4), (0,3,1,4), (0,1,2,4), (0,1,2,3)]
pairs = [{tuple(sorted(u)) for u in zip(p,p[1:])} for p in P]
keys = [(i,(j,)) for i,j in product(range(n),repeat=2) if i!=j]
keys += [(i,t) for i in range(n) for t in sorted(pairs[i])]
m = len(keys)
assert m == 35
idx = {k:j for j,k in enumerate(keys)}
def outward(v,u):
    return sum((((u>>i)&1) * all((v>>j)&1 for j in t)) << h
               for h,(i,t) in enumerate(keys))
def act(a,T):
    x = T
    for h,(i,t) in enumerate(keys):
        if len(t)==2:
            j,k=t
            x ^= (((a>>j)&(T>>idx[(i,(k,))])&1) ^
                  ((a>>k)&(T>>idx[(i,(j,))])&1)) << h
    return x
def mul(g,h):
    T,a=g
    S,b=h
    return T^act(a,S)^outward(a,b),a^b
def inv(g):
    T,a=g
    return act(a,T^outward(a,a)),a

# Boolean algebra. Variable positions 0..4 are u, 5..9 are v, 10..44 the mask.
class Poly(frozenset):
    def __add__(a,b):
        return Poly(a.symmetric_difference(b))
    def __mul__(a,b):
        c=set()
        for u,v in product(a,b):
            e=u|v
            if e in c: c.remove(e)
            else: c.add(e)
        return Poly(c)
one,zero=Poly([0]),Poly()
def prod(seq):
    out=one
    for z in seq:out=out*z
    return out
def var(j):return Poly([1<<j])
U,V = [var(i) for i in range(n)],[var(i+n) for i in range(n)]
def build(mask_right):
    def M(i,*t):
        if not t:return U[i] if mask_right else zero
        return var(2*n+idx[(i,tuple(sorted(t)))])
    def term(S,T):
        # Return ONE local polynomial. Omitting the branch for the other end
        # uses only the scalar at v or the affine coefficients at u.
        if not S:return zero if mask_right else prod(V[j] for j in T)
        if len(T)<=1:
            return prod(U[i] for i in S)*prod(V[j] for j in T) if mask_right else zero
        if len(S)==1:
            i=S[0]
            if len(T)==2:
                return V[T[1]]*M(i,T[0])
            if len(T)==3:
                return sum((V[T[j]]*M(i,T[(j+1)%3])*M(i,T[(j+2)%3]) for j in range(3)),zero)
            a,b,c,d=P[i]
            assert set(T)==set(P[i])
            z=[V[a],V[b],V[c],V[d],one]
            Y=[M(i,a,b),M(i,b,c),M(i,c,d),M(i,d),M(i,a)]
            return sum((z[(j+4)%5]*Y[j]*Y[(j+2)%5] for j in range(5)),zero)
        if len(S)==2:
            i,j=S
            if len(T)==2:
                a,b=T
                return V[b]*M(i,a)*M(j)+(V[a]*M(i)+M(i,a))*M(j,b)
            a,b,c=next((a,b,c) for a,b,c in product(T,repeat=3)
                       if len({a,b,c})==3 and tuple(sorted((a,b))) in pairs[i]
                       and tuple(sorted((b,c))) in pairs[j])
            return (V[c]*M(i,a,b)*M(j)+(V[b]*M(i,a)+M(i,a,b))*M(j,c)+
                    (V[a]*M(i)+M(i,a))*M(j,b,c))
        assert len(S)==3 and len(T)==2
        a,b=T
        z0,z1=one,zero
        for i in S:
            t0,t1=M(i,a)+M(i)*V[a],M(i,b)+M(i)*V[b]
            z0,z1=z0*t0+z1*t1,z0*t1+z1*t0+z1*t1
        if mask_right:z0=z0+prod(U[i] for i in S)*V[a]*V[b]
        return z0
    return term
def bits(x):return [i for i in range(x.bit_length()) if x>>i&1]
def expand(q,subs):
    return sum((prod(subs[i] for i in bits(e)) for e in q),zero)
def compile_tables():
    left,right=build(False),build(True)
    subs=U+V+[var(2*n+h)+U[i]*prod(V[j] for j in t) for h,(i,t) in enumerate(keys)]
    L=[zero]*32
    R=[zero]*32
    for labels in product(range(3),repeat=5):
        S=[j for j,x in enumerate(labels) if x==1]
        T=[j for j,x in enumerate(labels) if x==2]
        f,g=left(S,T),right(S,T)
        assert all(not e&31 for e in f)
        assert all((e>>n&31).bit_count()<=1 for e in g)
        assert f+expand(g,subs)==prod(U[i] for i in S)*prod(V[j] for j in T)
        ix=sum(1<<j for j,x in enumerate(labels) if x)
        L[ix],R[ix]=L[ix]+f,R[ix]+g
    # all unit databases at once, XOR addition
    A,B={},[{} for _ in range(n+1)]
    for ix in range(32):
        w=sum(1<<y for y in range(32) if y&ix==y)
        for e in L[ix]:A[e]=A.get(e,0)^w
        for e in R[ix]:
            t=e>>n&31
            b=B[t.bit_length()]
            e^=t<<n
            b[e]=b.get(e,0)^w
    print('identities, left/right terms',3**n,len(A),sum(map(len,B)))
    return A,B

def eval_terms(P,z):
    out=0
    for t,x in P.items():
        if z&t==t:out^=x
    return out
def send_left(A,y):
    return eval_terms(A,y<<n)
def send_right(B,d):
    return [eval_terms(p,(d&31)^((d>>n)<<(2*n))) for p in B]
def combine(v,b):
    r=b[0]
    for i in bits(v):r^=b[i+1]
    return r
def main():
    rng=Random(619066)
    def randg():return rng.getrandbits(m),rng.randrange(32)
    for _ in range(4096):
        g,h,k=randg(),randg(),randg()
        assert mul(mul(g,h),k)==mul(g,mul(h,k))
        assert mul(g,inv(g))==mul(inv(g),g)==(0,0)
        a,b=rng.randrange(32),rng.randrange(32)
        assert mul((0,a^b),inv((0,b)))==(outward(a,b),a)
    assert any(mul((0,a),(0,b))!=mul((0,b),(0,a)) for a in range(32) for b in range(32))
    print('group: 4096 multiplication, inverse and first-difference checks, noncommuting')
    A,B=compile_tables()
    rec=[sha256(str(i).encode()).digest()[0]&7 for i in range(32)]
    def dense(w):
        c=0
        for i in bits(w): c^=rec[i]
        return c
    cnt=0
    for v in range(32):
        for T in (0,(1<<m)-1,rng.getrandbits(m),rng.getrandbits(m)):
            Y=T^outward(v,v)
            yl=v|(Y<<n)
            l=send_left(A,yl)
            for x in range(32):
                D,u=mul((T,v),(0,x))
                assert u==v^x and D==Y^outward(v,u)
                assert mul((D,u),inv((0,x)))==(T,v)
                dr=u|(D<<n)
                r=send_right(B,dr)
                assert l^combine(v,r)==1<<x
                cnt+=32
                if cnt==32*(4*(7*32)+3*32+14):
                    w=list(map(dense,r))
                    print('example x L R l r answer',x,f'{yl:010x}',f'{dr:010x}',dense(l),w,dense(l)^combine(v,w))
    print('network unit checks',cnt)
    for e in (1,3):
        words=2*((n+m+e-1)//e)+1+6
        print('width raw padded-words padded-bits',e,2*(n+m)+7*e,words,e*words)
    # rank threshold for interpolation, including the first dependent size
    for q,r in ((3,1),(4,1),(4,2)):
        vec=[sum(1<<j for j in range(1<<q) if j.bit_count()<=r and j&v==j) for v in range(1<<q)]
        bad=0
        for i in range(1,2**(r+1)+1):
            bad=0
            for S in combinations(vec,i):
                c=0
                for w in S:c^=w
                bad+=not c
            assert bool(bad)==(i==2**(r+1))
        print('q r first dependent size and zero sums',q,r,i,bad)
if __name__=='__main__':main()
