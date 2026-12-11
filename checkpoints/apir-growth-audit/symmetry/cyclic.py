"""Native lowering at the genuine first-stage algebra; test cyclic equivariance on true counts."""
from itertools import product
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
from functools import cache

for base in Path(__file__).resolve().parents:
    path=base/'apir-char3-round'/'codes'/'check.py'
    if path.is_file():
        break
else:
    raise RuntimeError('Expected archived native code sibling')
spec=spec_from_file_location('native_gap_two',path)
native=module_from_spec(spec)
spec.loader.exec_module(native)
_, deriv=native.small_polynomial()

# F81 in a fixed polynomial basis. X^4+X+2=0, and below all nonzeros pass X^80=1.
pows=(1,3,9,27)
def digits(x): return tuple(x//p%3 for p in pows)
def pack(cs): return sum(p*(c%3) for p,c in zip(pows,cs))
@cache
def add(x,y): return pack([a+b for a,b in zip(digits(x),digits(y))])
@cache
def mul(x,y):
    c=[0]*7
    for i,a in enumerate(digits(x)):
        for j,b in enumerate(digits(y)): c[i+j]+=a*b
    for k in (6,5,4):
        c[k-4]-=2*c[k]; c[k-3]-=c[k]
    return pack(c[:4])
@cache
def power(x,d):
    return 1 if d==0 else mul(x,power(x,d-1))
assert all(power(x,80)==1 for x in range(1,81))
def combine(bs,cs):
    v=0
    for b,c in zip(bs,cs):v=add(v,mul(b,c%3))
    return v
def normal_basis():
    for e in range(1,81):
        bs=[power(e,p) for p in pows]
        if len({combine(bs,cs) for cs in product(range(3),repeat=4)})==81:return bs
    raise AssertionError
bs=normal_basis()
@cache
def project(x):
    # The trace already fixes 1 because the extension degree is 4=1 mod 3.
    s=combine([power(x,p) for p in pows],(1,1,1,1))
    assert s<3
    return s
def rotate(z):return (z<<1)%256+(z>>7)
assert project(1)==1
def vector(seed,z):
    return (len(seed)%3,)+tuple(sum(((x^z)>>j&1)==0 for x in seed)%3 for j in range(8))
@cache
def coefficients(y):
    # Pairs are j and j+4, so cyclic permutation of indices is Frobenius on e_j.
    b=y[0]
    zet=combine(bs, [2*b-y[1+j]-y[1+j+4] for j in range(4)])
    vals=[]
    for mu in range(256):
        al=combine(bs,[2-(mu>>j&1)-(mu>>(j+4)&1) for j in range(4)])
        f=b
        for j,c in enumerate(deriv[b]):
            if j and c:
                term=mul(power(al,80-j),power(zet,j))
                f=add(f,mul(term,c*(-1)**j%3))
        vals.append(project(f))
    for bit in range(8):
        for a in range(256):
            if a>>bit&1:vals[a]=(vals[a]-vals[a^(1<<bit)])%3
    assert max((a.bit_count() for a,v in enumerate(vals) if v),default=0)<=6
    return vals
def hist(v,i,z):
    agr=255^(i^z)
    m=[v[a] for a in range(256) if a&agr==a]
    return (m.count(1),m.count(2))
def main():
    checks=0
    for s in ((),(0,),(255,),(0,255)):
        for i,z in product((0,255),repeat=2):
            q=coefficients(vector(s,z))
            y=coefficients(vector(set(s)^{i},z))
            for h in (q,y):
                assert all(h[rotate(a)]==h[a] for a in range(256))
                m=hist(h,i,z)
                assert tuple(v%2 for v in m)==(int(h[0]==1),int(h[0]==2))
            assert (sum((1,2)[j]*(v-u) for j,(u,v) in enumerate(zip(hist(q,i,z),hist(y,i,z))))%3
                    == ((1-2*(i in s))*int(i==z))%3)
            checks+=1
    seed={7,15,41,58,69}
    for z in (0,3,128):
        h=coefficients(vector(seed,z))
        hh=coefficients(vector({rotate(u) for u in seed},rotate(z)))
        assert all(hh[rotate(a)]==h[a] for a in range(256))
    print('F81 normal basis',bs,'project(1)=1; 3 nonconstant genuine lookup vectors tested on all 256 final names under rotation.')
    print('All',checks,'subset-seed, target and column triples on the invariant-record cube verified on both endpoints; nonempty-name counts vanish mod 2.')
    print('This archived-algebra one-step example has only two invariant records and supplies no rate lower bound by itself.')
if __name__=='__main__':
    main()
