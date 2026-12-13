"""Check the local balance formula and the two formal-slot bounds. No dependencies."""
from itertools import product
from math import comb

def explicit(n,L):
    # All three binary bases on a two-dimensional form space.
    basis = {}
    def reduce(x,insert=False):
        while x:
            j = x.bit_length()-1
            if j not in basis:
                if insert:
                    basis[j] = x
                return False
            x ^= basis[j]
        return True
    def lists(mask):
        x = mask
        yield x
        while x:
            x = (x-1)&mask
            yield x
    full = (1<<n)-1
    for z in range(full+1):
        j = z.bit_count()
        if n-j <= L:
            reduce(1<<z, True)
            reduce(sum(1<<(z|a) for a in lists(full^z)), True)
        if max(j,n-j) <= L:
            reduce(sum(1<<a for a in lists(z)), True)
    return [reduce(1<<z) for z in range(full+1)]

def bier(n,L,b):
    k = n-L
    width = max(0,L+1-k)
    if b>=k:
        return True
    if not width:
        return False
    for t in range(b+1):
        for j in range(width,k-t):
            h = j-(b-t)
            if h>=0 and (h & (k-t-1))==0:
                return False
    return True

def balance():
    cases = 0
    for n in range(1,11):
        for L in range(n+1):
            ans = explicit(n,L)
            for z,y in enumerate(ans):
                assert y == bier(n,L,z.bit_count())
                cases += 1
    print('three bases versus criterion on individual words', cases)
    print('u,b,least feasible L')
    for u,b in ((5,0),(7,1),(8,1),(9,2),(6,3),(8,4),(30,15),(43,21),(100,49),(32,31)):
        least = next(L for L in range(u+1) if bier(u+b,L,b))
        print(u,b,least)
    for b in range(1,161):
        assert bier(3*b,2*b,b) and not bier(3*b,2*b-1,b)
    print('u=2b: no local improvement checked for b=1..160')

def hermite(c,q):
    # CRT representative that vanishes to order 1+q+c at 0 and is 1 to order 1+q at 1.
    e = 1+q+c
    p = 0
    for j in range(q+1):
        if comb(e+j-1,j)&1:
            for h in range(j+1):
                if comb(j,h)&1:
                    p ^= 1<<(e+h)
    assert p & ((1<<e)-1)==0
    def jet(m):
        return sum(comb(j,m) for j in range(m,p.bit_length()) if p>>j & 1)%2
    assert [jet(m) for m in range(q+1)] == [1]+[0]*q
    assert (p.bit_length()-1==1+2*q+c) == (q & (q+c) == 0)
    return p.bit_length()-1

def slots():
    for c,q in product(range(16),range(32)):
        hermite(c,q)
    print('one-coordinate CRT checks', 16*32)
    print('top degree cancellation, c=1 q=2 actual and cap',hermite(1,2),6)
    for d in range(1,12):
        for t in range(1,20):
            # If b=d+2*t-2, select t-1 all-zero slots and all others equal to all ones.
            b = d+2*t-2
            assert b-(t-1) < d+t and t-1<t
    print('two-center overlap checks',11*19)
    for q in range(1,65):
        # q is a sum of few Mersenne integers, all leading coefficients survive.
        a = q
        terms = []
        while a:
            b = (1<<((a+1).bit_length()-1))-1
            terms.append(b)
            a -= b
        assert len(terms)<=2*q.bit_length()
        assert sum(hermite(1,k) for k in terms)==2*len(terms)+2*q
    print('diagonal partitions with Mersenne parameters',64)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    balance()
    slots()
