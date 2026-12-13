"""Independent edge-space ranks, and an exact check on the balanced layers."""
from itertools import product
from math import comb


def expand(word, k):
    # A form is a k-bit subset of the dual coordinate vectors.
    x, step = 1, 1
    for mask in reversed(word):
        y = 0
        for i in range(k):
            if (mask >> i) & 1:
                y ^= x << (i*step)
        x = y
        step *= k
    return x


def ranks(k, n, L, first_order):
    size = k**n
    pivots = {}
    def add(x):
        while x:
            i = x.bit_length()-1
            if i not in pivots:
                pivots[i] = x
                return
            x ^= pivots[i]
    for v in range(1,1<<k):
        a = (v & -v).bit_length()-1
        forms = [(1<<a) if i==a else (1<<i) ^ (((v>>i)&1)<<a) for i in range(k)]
        for w in product(range(k),repeat=n):
            if w.count(a)>L:
                continue
            r = expand([forms[i] for i in w],k)
            if first_order:
                add(sum(r << (j*size) for j in range(k) if (v>>j)&1))
            else:
                for x in range(1<<k):
                    y = x ^ v
                    if x<y:
                        add((r << ((y-1)*size)) ^ ((r << ((x-1)*size)) if x else 0))
    return (k if first_order else (1<<k)-1)*size-len(pivots)


def residual(k, n, L):
    # Use only the L+1 active and balanced layers of the annihilator.
    # Pairwise swaps of the active letter imply equal values on that layer.
    b = L//2
    assert L == 2*b and n == (k+1)*b+1 and k>=3
    return [comb(b+j,j) % 2 for j in range(1,b+1)]


def substitution(b):
    a = 2*b+1
    assert (b & (b+1))==0
    for p,q in ((b,b),(b,a),(a,b)):
        alive = [j for j in range(p+1) if comb(q+j,j)%2]
        assert alive == ([0,a-b] if p==a else [0])


if __name__=='__main__':
    for k,n,L in ((2,7,4),(3,4,1),(3,5,2),(3,5,3),(3,6,2),(3,6,3),(4,6,2)):
        a = ranks(k,n,L,True)
        b = ranks(k,n,L,False)
        assert (a==0) == (b==0)
        if (k,n,L) in ((2,7,4),(3,5,2),(4,6,2)):
            assert a==b==1
        print("k n bound",k,n,L,"linear and full codimensions",a,b)
    for b in range(1,128):
        v = residual(3,4*b+1,2*b)
        assert (not any(v)) == ((b & (b+1))==0)
        if not any(v):
            substitution(b)
        if b<9:
            print("two donors", b, "balanced coefficient parities", ''.join(map(str,v)))
    print("balanced parities through b=127 PASS")
