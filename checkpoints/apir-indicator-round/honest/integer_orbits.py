"""Check the punctured-coset sign with exact integer queries, n=8 and T=3."""
def gf16(a,b):
    c=0
    while b:
        if b&1: c ^= a
        a <<= 1
        if a&16: a ^= 19
        b >>= 1
    return c
def delta(i): return (1,int(i%2==0),int(i%2==1))
def sign(i): return 1-2*(i.bit_count()%2)
V=[{x+16*gf16(x,j) for x in range(16)} for j in range(16)]
assert all(a&b=={0} for j,a in enumerate(V) for b in V[:j])
good=[a for a in V if all(any(((255^char)&v).bit_count()%2 for v in a) for char in (0,1))]
assert len(good)>=12
def query(bits): return tuple(sum(delta(x)[u] for x in bits) for u in range(3))
base={x for x in range(256) if sign(x)==-1}
qs=query(base)
steps=0
for i in range(256):
    db=base.copy()
    for j in range(len(good)+1):
        h=sign(i); di=delta(i)
        assert query(db)==tuple(x-j*h*d for x,d in zip(qs,di))
        assert query(db^{i})==tuple(x+(1-j)*h*d for x,d in zip(qs,di))
        steps+=1
        if j<len(good): db.symmetric_difference_update(i^v for v in good[j] if v)
print('n=8, t=4, T=3, graph planes=',len(V),'good=',len(good),'distinct target/step signed edge pairs=',steps)
