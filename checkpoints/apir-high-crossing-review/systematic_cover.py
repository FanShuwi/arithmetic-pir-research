"""Integer unit-triangular middle encoding, small-ball fallback and exact costs."""
from math import comb


def submasks(mask):
    sub=mask
    while True:
        yield sub
        if not sub:
            return
        sub=(sub-1)&mask


def matched(word,n):
    available=[]
    pairs=[]
    for j in reversed(range(n)):
        if (word >> j) & 1:
            if available:
                pairs.append((available.pop(),j))
        else:
            available.append(j)
    return pairs


def ring_eval(a,t):
    return sum(a[s] for s in submasks(t))


def run(n,r):
    size=1<<n
    d=r
    pairs={z:matched(z,n) for z in range(size)}
    good=[z for z in range(size) if len(pairs[z])>r]
    good_set=set(good)
    x=[((9*z+3*z*z+11) % 29)-14 for z in range(size)]
    mid=[0]*size
    for z in good:
        coeff=x[z]-mid[z]
        swaps=[(1<<i)|(1<<j) for i,j in pairs[z][:r+1]]
        for choice in range(1<<len(swaps)):
            addr=z
            for j,sw in enumerate(swaps):
                if choice>>j & 1:
                    addr ^= sw
            assert addr>=z
            mid[addr]+=coeff*(-1)**choice.bit_count()
    assert all(mid[z]==x[z] for z in good)
    bad=[z for z in range(size) if z not in good_set]
    assert len(bad)==2*sum(comb(n,j) for j in range(r+1))+(n-2*r-1)*comb(n,r)
    residual=[a-b for a,b in zip(x,mid)]
    centers=[size-(1<<j) for j in range(n+1)]
    assert all(min((z^c).bit_count() for c in centers)==len(pairs[z]) for z in range(size))
    spectra={}
    for c in centers:
        spectra[c]={s:sum((-1)**(s.bit_count()-t.bit_count())*residual[t^c]
                          for t in submasks(s)) for s in range(size) if s.bit_count()<=d}
    checks=0
    for z in range(size):
        if z in good_set:
            assert not residual[z]
            continue
        cs=[c for c in centers if (z^c).bit_count()<=d]
        assert cs
        for c in cs:
            assert ring_eval(spectra[c],z^c)+mid[z]==x[z]
            checks+=1
    print("n,R =",n,r,"systematic/boundary",len(good),len(bad),
          "integer fallback evaluations at all valid cuts",checks)
if __name__=='__main__':
    for n,r in [(4,0),(6,1),(7,1),(8,2),(9,2)]:
        run(n,r)
