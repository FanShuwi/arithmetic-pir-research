"""Toy two-stage audit, independently built from the flat product at d=1.
No external packages. Variables 0..4 in stage one are the hidden bit and
four lifted mask words. They are replaced in stage two by linear forms in
the actual hidden bits, not treated as fresh Boolean words.
"""
from collections import defaultdict
from functools import lru_cache
from math import factorial
from itertools import product

P = 257

def chi(j, x):
    return 1 - 2 * ((j & x).bit_count() % 2)

def quadrature(size, m, q):
    # Tiny supports with size >= D. Character orthogonality kills all
    # test polynomials of degree <= D-1; leading z**D Fourier coeff is D!.
    d = m + 2
    return chi((1 << d) - 1, q) * pow((1 << size) * factorial(d), -1, P) % P

def z(size, q):
    return size - 2 * q.bit_count()

def cut(pads,mod):
    forbidden = {v for b in pads for v in (b, (b+1)%mod)}
    return next(k for k in range(2*len(pads)+1) if k not in forbidden)

def lift(v,c,mod):
    return v + mod*int(v<c)

def words(size, masks, bits, u, mod, c):
    return [[lift((masks[i][j]+chi(1<<i,u)*v)%mod,c,mod)
             for j,v in enumerate(bits)] for i in range(size)]

def linear_powers(lin, k):
    zero = (0,)*len(lin)
    poly = {zero: 1}
    for _ in range(k):
        out = defaultdict(int)
        for ex,v in poly.items():
            for i,b in enumerate(lin):
                nx=ex[:i]+(ex[i]+1,)+ex[i+1:]
                out[nx]+=b*v
        poly=out
    return poly

def first_polys():
    # C = x^2, repeated hidden label. In the formal evaluation it must
    # stay x^2, even though on authentic seeds it agrees with x.
    out = [defaultdict(int) for _ in range(16)]
    for u, shift in product(range(16),repeat=2):
        q=u^shift
        zz=z(4,q)
        lin=[zz]+[chi(1<<i,shift) for i in range(4)]
        for k,coeff in ((2,-zz**2),(3,6*zz),(4,-4)):
            for exp,val in linear_powers(lin,k).items():
                v=coeff*val*quadrature(4,2,q)*chi(15,u)*pow(16,-1,P)
                for j in range(16):
                    out[j][exp] += chi(j,u)*v
    return [{e:v%P for e,v in row.items() if v%P} for row in out]

def evaluate(poly, xs):
    return sum(c*monomial(e,xs) for e,c in poly.items())%P

def monomial(e,x):
    val=1
    for a,b in zip(e,x):
        val*=b**a
    return val%P

def compress(bits,w):
    return [bits[0]]+[sum((1<<b)*bits[1+i*(w+1)+b] for b in range(w+1))
                     for i in range(4)]

def first_message(u,hidden,pads,c):
    masked=words(4,[[b] for b in pads],[hidden],u,16,c)
    val=0
    for sh in range(16):
        q=u^sh
        y=sum(chi(1<<i,sh)*m[0] for i,m in enumerate(masked))
        zz=z(4,q)
        val+=quadrature(4,2,q)*(-zz**2*y**2+6*zz*y**3-4*y**4)
    return chi(15,u)*val%P

def audit():
    first=first_polys()
    first_width=4
    pads=[15,0,1,4]
    c1=cut(pads,16)
    assert c1==3
    hidden=1
    first_bits=[hidden]
    for b in pads:
        first_bits.extend((b>>k)&1 for k in range(first_width))
        first_bits.append(int(b<c1))
    actual=compress(first_bits,first_width)
    honest=[evaluate(row,actual) for row in first]
    assert honest[15]==hidden**2
    assert all(honest[j]==0 for j in range(16) if j.bit_count()==3)
    # The virtual top coefficient is generally a different polynomial.
    virtual=[a+7 for a in actual]
    formal_top=evaluate(first[15],virtual)
    assert formal_top!=virtual[0]**2%P

    live=[j for j in range(16) if j.bit_count()<=2 and first[j]]
    assert len(live)>=2
    second_size=6
    nl=len(first_bits); mod=512
    masks=[[((31+67*i)*j+113*i)%mod for j in range(nl)] for i in range(second_size)]
    masks[0][0]=0; masks[1][1]=mod-1
    c2=cut([b for row in masks for b in row],mod)
    exps=set().union(*(first[j] for j in live))
    pub2={j:[] for j in live}
    for u in range(1<<second_size):
        lifted=words(second_size,masks,first_bits,u,mod,c2)
        batch=dict.fromkeys(live,0)
        for sh in range(1<<second_size):
            q=u^sh; zz=z(second_size,q)
            ys=[sum(chi(1<<k,sh)*lifted[k][l] for k in range(second_size))%P
                for l in range(nl)]
            # Compute the scalar homogenized flat product via its directional
            # derivative on a true polynomial, at actual full word values.
            ds=[(zz-2*y)*(y*y-zz*y)%P for y in ys]
            y=compress(ys,first_width)
            dy=compress(ds,first_width)
            vals={}
            for e in exps:
                mv=zz*zz*monomial(e,y)
                for i,k in enumerate(e):
                    if k:
                        de=e[:i]+(k-1,)+e[i+1:]
                        mv+=k*dy[i]*monomial(de,y)
                vals[e]=mv*quadrature(second_size,sum(e),q)%P
            for j in live:
                # Residual is minus the Fourier coefficient of Pub.
                batch[j]-=sum(vals[e]*c for e,c in first[j].items())
        for j in live:
            pub2[j].append(chi(63,u)*batch[j]%P)
    lower={}
    for j in live:
        hat=[sum(chi(k,u)*b for u,b in enumerate(pub2[j]))*pow(64,-1,P)%P
             for k in range(64)]
        assert hat[63]==(-honest[j])%P
        assert all(hat[k]==0 for k in range(64) if k.bit_count()==5)
        lower[j]=[sum(chi(k,u)*(-hat[k]) for k in range(64) if k.bit_count()<=4)%P
                  for u in range(64)]
    for u1,u2 in product(range(16),range(64)):
        recovered=first_message(u1,hidden,pads,c1)*chi(63,u2)
        for j in live:
            recovered+=chi(j,u1)*(pub2[j][u2]+lower[j][u2])
        assert recovered%P == chi(15,u1)*chi(63,u2)*hidden**2%P
    print(f'F_{P}: two flat-product layers; {len(live)} formal low branches; 1024/1024 complete public addresses')
    print(f'cuts={c1},{c2}; repeated label x^2; non-Boolean top={formal_top}, x^2={virtual[0]**2%P}')
    for w in (3,4):
        mod=1<<w
        checks=0
        for b0,b1 in product(range(mod),repeat=2):
            cs=cut([b0,b1],mod)
            for b,q,x in product((b0,b1),(-1,1),(0,1)):
                assert lift((b+q*x)%mod,cs,mod)==lift(b,cs,mod)+q*x
                checks+=1
        print(f'mod {mod}: {checks} lifted wrap identities')

if __name__=='__main__':
    audit()
