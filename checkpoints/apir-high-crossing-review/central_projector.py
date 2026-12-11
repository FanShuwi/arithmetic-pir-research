"""Exact integer projector on arbitrary input and both central-band kernels."""
from itertools import product
from math import prod


def at(z, j):
    return z >> j & 1


def pair_sign(z, h):
    return prod(at(z, 2*j+1)-at(z, 2*j) for j in range(h))


def submasks(s):
    t = s
    while True:
        yield t
        if not t:
            return
        t = (t-1) & s


def projector(x, n, h, d):
    base = sum(1 << (2*j+1) for j in range(h))
    tail = n-2*h
    f = [x[base | (j << (2*h))] for j in range(1 << tail)]
    a = [sum((-1)**(s.bit_count()-t.bit_count())*f[t] for t in submasks(s))
         if s.bit_count() <= d else 0 for s in range(1 << tail)]
    return [pair_sign(z,h)*sum(a[s] for s in submasks(z >> (2*h)))
            for z in range(1 << n)]


def columns(n, ell):
    out = []
    for s in range(1 << n):
        out.append([prod((1-2*at(z,j)) if at(s,j) else
                         (ell-1 if at(z,j) else 1) for j in range(n))
                    for z in range(1 << n)])
    return out


def contracted(x, cols):
    return [sum(a*b for a,b in zip(x,row)) for row in cols]


def middle(n, r, ell, coeff, i):
    return sum(c*prod(ell*(1-at(i,j))-1 for j in range(n) if at(s,j))
               for s,c in enumerate(coeff) if r<s.bit_count()<n-r)


def main():
    n,h,r,d=7,2,1,1
    x=[(z*z*17+z*9+13)%31-15 for z in range(1 << n)]
    px=projector(x,n,h,d)
    rem=[a-b for a,b in zip(x,px)]
    assert any(px) and any(rem)
    assert projector(px,n,h,d)==px and not any(projector(rem,n,h,d))
    count=0
    for ell in (2,3):
        cols=columns(n,ell)
        a,b,c=[contracted(data,cols) for data in (x,px,rem)]
        for s,v in enumerate(b):
            if any(((s >> (2*j)) & 3) not in (1,2) for j in range(h)):
                assert v == 0
        for i in range(1<<n):
            assert middle(n,r,ell,b,i) == ell**n * px[i]
            assert middle(n,r,ell,a,i) == middle(n,r,ell,c,i) + ell**n*px[i]
            count += 1
    print("integer middle projection on unrestricted database: 2 branches,",count,
          "target identities; idempotence and complement annihilation; nonzero terms on both sides")
if __name__=="__main__":main()
