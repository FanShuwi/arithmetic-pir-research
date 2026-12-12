"""Two correction passes, F3. Bit-word system -> slot polynomial -> Walsh interpolation.
Standard library, run with -B and assertions enabled. This exercises one term, not a
whole PIR or an enumeration of all masks.
"""
from itertools import product
from math import prod
from collections import Counter
from words import words
from check import K


def bit(j, k):
    return (j >> k) & 1


def char(v, j):
    return 1 - 2 * ((v & j).bit_count() & 1)


def signs(n, j):
    return [1 - 2 * bit(j, k) for k in range(n)]


def first(wts):
    # Five old bits, seven signs x five raw masks in two-bit little-endian form.
    # Formally expand the low Walsh errors, even on variables not Boolean.
    # A mask here uses one prime variable; split to bits below after choosing
    # the child. The sign-independent center is always the old bit.
    terms = Counter()
    for w, c in wts.items():
        choices = []
        for i, t in enumerate(w):
            if t:
                choices.append([(t-1,)])
            else:
                # Multi-affine majority of three on a common Boolean center.
                choices.append([(4,5), (5,6), (4,6), (4,5,6)])
        for choice in product(*choices):
            # -2=1 mod 3
            occurrences=[(j,i) for i,t in enumerate(choice) for j in t]
            for pattern in range(1 << len(occurrences)):
                v=127
                mon=[]
                for r,(j,i) in enumerate(occurrences):
                    if bit(pattern,r):
                        v ^= 1 << j
                        mon.append(5+5*j+i)
                    else:
                        mon.append(i)
                terms[v,tuple(sorted(mon))]+=c
    terms={k:t%3 for k,t in terms.items() if t%3}

    def real_left(u, y):
        v=signs(7,u)
        total=0
        for w,c in wts.items():
            for i,t in enumerate(w):
                if t:
                    c*=v[t-1]*y[5*(t-1)+i]
                else:
                    x,z,r=(v[j]*y[5*j+i] for j in range(4,7))
                    c*=x*z+z*r+r*x-2*x*z*r
            total+=c
        return total*char(127,u)%3

    def formal(hidden):
        polys=Counter()
        for (j,mon),a in terms.items():
            polys[j]+=a*prod(hidden[i] for i in mon)
        return [polys[j]%3 for j in range(128)]

    # Independently check both evaluations and all 128 Walsh coefficients.
    n=0
    for old in product(range(2),repeat=5):
        for seed in range(3):
            b=[(seed+q*q+q//7)%3 for q in range(35)]
            vals=[]
            for u in range(128):
                v=signs(7,u)
                y=[(z+v[q//5]*old[q%5])%3 for q,z in enumerate(b)]
                vals.append(real_left(u,y))
            actual=[2*sum(char(u,j)*z for u,z in enumerate(vals))%3 for j in range(128)]
            assert actual==formal(list(old)+b)
            assert actual[127]==prod(old)
            assert all(not actual[j] for j in range(128) if j.bit_count()==6)
            n+=128
    # Deliberately go off the Boolean cube. The rule discards the high
    # coefficients on real centers only.
    bad=0
    for old in product(range(3),repeat=5):
        x=formal(list(old)+[1]*35)
        if x[127]!=prod(old)%3 or any(x[j] for j in range(128) if j.bit_count()==6):
            bad+=1
    assert bad>0
    # Pick a genuinely retained top-degree child and split the mask symbols
    # into bits. Preserve all multiplicities. Sign is negative in the recurrence.
    j,mon=next(k for k in sorted(terms) if 3<=k[0].bit_count()<=5 and len(k[1])==7)
    assert len(mon)==7
    m=tuple(i if i<5 else 5+2*(i-5) for i in mon)
    c=-terms[j,mon]%3
    print('first pass formal terms / checked evaluations / bad off-cube centers / selected child',
          len(terms),n,bad,(j,m,c))
    return j,m,c


def second(j, mon, c):
    # Choose the selected child's first three active blocks. F27 auxiliary.
    f=K(3,[1,2,0])
    f.verify()
    idx=[i for i in range(7) if bit(j,i)][:3]
    z=[f.pack(signs(3,u)) for u in range(8)]
    A=[[f.power(t,h) for t in z] for h in range(8)]
    mu=f.matvec(f.inverse(A),[0]*7+[1])
    assert f.matvec(A,mu)==[0]*7+[1]
    def left(u,y):
        value=0
        for tau in range(8):
            v=signs(3,tau)
            r=mu[u^tau]
            for i in mon:
                r=f.mul(r,f.pack(v[k]*y[k,i] for k in range(3)))
            value+=r%3
        return c*char(7,u)*value%3

    checked=0
    # Includes all reachable assignments to the selected old and pad bits
    # when these raw trit low bits are independent. Shared names stay shared.
    names=sorted(set(mon))
    assert len(names)<len(mon) or all(i<5 or i%2==1 for i in names)
    for bits in product((0,1),repeat=len(names)):
        X=dict(zip(names,bits))
        for seed in range(3):
            b={(k,i):(k*i+seed+i*i+k)%3 for k in range(3) for i in names}
            def eval_on(v):
                vv=signs(3,v)
                return left(v,{(k,i):(b[k,i]+vv[k]*X[i])%3 for k,i in b})
            vals=[eval_on(v) for v in range(8)]
            # The right endpoint need not know the real public sign tuple.
            coeff=[2*sum(char(v,h)*a for v,a in enumerate(vals))%3 for h in range(8)]
            assert coeff[7]==c*prod(X[i] for i in mon)%3
            for u in range(128):
                v=sum(bit(u,i)<<k for k,i in enumerate(idx))
                tail=char(u,j^sum(1<<i for i in idx))
                got=tail*(vals[v]-sum(coeff[h]*char(v,h) for h in range(7)))
                assert (got-c*char(u,j)*prod(X[i] for i in mon))%3==0
                checked+=1
    print('next pass H=7, auxiliary F27, checked actual selected-child evaluations',checked)


if __name__=='__main__':
    assert __debug__
    second(*first(words(4,5,1)))
