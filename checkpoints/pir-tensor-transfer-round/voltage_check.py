"""All-small-input calibration of VOLTAGE. No floating point or probabilistic search."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product

k=2
q=m=1<<k
D=tuple(range(q))
mu=tuple(product(D,repeat=m))

# F4=F2[h]/(h^2+h+1)
def mul(x,y):
    z=(x if y&1 else 0)^(x<<1 if y&2 else 0)
    return z^(7 if z&4 else 0)
def alpha(x): return x or 1

def query():
    V=1<<(k*(m-1))
    # Parity PIR on the three remaining two-bit records. Addresses b=a+d,
    # t=z+b*alpha(X_a), v=pi_i(u). Every path must work, not just a mean score.
    bits=(0,1)
    pos={0:0,1:0,2:k,3:2*k}
    masks=tuple(range(V))
    requests=frozenset(product(D,D,masks))
    paths=0
    sym=Counter()
    target_seen=set()
    for X in mu:
        Y=sum((X[d]^mul(d,X[1]))<<pos[d] for d in [0,2,3])
        for d,j in product(D,bits):
            step=1<<(pos[d]+j)
            Bs=set()
            for a in D:
                b=d^a
                f=alpha(X[a])
                for z in D:
                    t=z^mul(b,f)
                    A=mul(z^mul(a,f),X[1])^X[0]
                    B=mul(t,X[1])^X[0]
                    mask=mul(mul(f,f),A^B) # f^(-1)=f^2
                    assert mask==mul(d,X[1])
                    # From fixed public predictions, row S=(a,z,u,X_a)
                    # has one T and T has q possible S; all are reached.
                    for value in D:
                        preimage_z=t^mul(b,alpha(value))
                        assert t==preimage_z^mul(b,alpha(value))
                    sym[d,j,b,t,X[a]]+=1
                    for u in masks:
                        v=u^step
                        Bs.add((b,t,v))
                        ya=(u&Y).bit_count()&1
                        yb=(v&Y).bit_count()&1
                        out=(0 if d==1 else ya^yb)^((mask>>j)&1)
                        target_seen.add((d,j,out))
                        assert out==(X[d]>>j)&1
                        paths+=1
            assert Bs==requests
    assert len(set(sym.values()))==1 and len(sym)==m*k*m*q*q
    assert len(target_seen)==2*m*k
    print('F4, m=4 (toy). raw paths',paths,'uniform A/B streams',len(requests),
          'posterior reverse options',q,'Z squared',q)

def gram():
    # Test the squaring and independent-block substitution with adaptive G.
    # Suppress a constant base slot for this traffic-only experiment.
    # W_d is a nonnegative permutation, the site label of (b,t) is
    # (b,t+X_(b+1)). F label of (a,z) is (a,z+X_a).
    # W maps that right letter to (b+d,t+X_(b+1)+d^2).
    original=squared=decor=diag=Q()
    uniform_replacement=Q()
    for X in mu:
        for a,z in product(D,D):
            lhs=z^X[a]
            def row(b,w):
                return z^mul(b,w)^X[b^1]^mul(a^b,a^b)
            r=[row(b,alpha(X[a])) for b in D]
            original+=Q(r.count(lhs),m)
            squared+=sum(Q(r[b]==r[c],m*m) for b,c in product(D,D))
            for b,c in product(D,D):
                # z is the original left mask. The same difference can be tested
                # in the right basis after t=z+b*alpha(X_a).
                t=z^mul(b,alpha(X[a]))
                assert (r[b]==r[c])==(
                    t^X[b^1]^mul(a^b,a^b)
                    == t^mul(b^c,alpha(X[a]))^X[c^1]^mul(a^c,a^c))
                if b==c:
                    diag+=Q(1,m*m)
                    continue
                count=sum(row(b,alpha(y))==row(c,alpha(y)) for y in D)
                assert count<=2
                decor+=Q(count,q*m*m)
                uniform_replacement+=Q(1,q*m*m)
    scale=len(mu)*m*q
    x,y,d,g,h=(s/scale for s in (original,squared,diag,decor,uniform_replacement))
    assert x*x<=y and d==Q(1,q) and g<=2*h
    print('relabelled experiment: mean',x,'second moment',y,
          'same anchor',d,'off-diagonal after redraw',g,'uniform shifts',h)

def augmented():
    # Random tag shared by the two ends. Same area under all (d,h), support
    # of tag y=d or d+1 makes replacing compatibility by the product strict.
    # Both sides forget the tag and use their respective original row names.
    # W_d, on a fixed base slot, averages all q possible shifts with weight 1/q.
    # The tag given one local old transcript is uniform by averaging over d.
    R=m*q
    p=Q(1,R*q)
    for d in D:
        real=Q(1,R*2)
        zinv=p*p*Q(1,q)/(real*Q(1,R))
        original=Q(1,q)
        assert zinv<original and zinv==Q(2,q*q*q)
    print('stochastic shared tag: reciprocal',zinv,'untagged upper bound',original)

if __name__=='__main__':
    query()
    gram()
    augmented()
