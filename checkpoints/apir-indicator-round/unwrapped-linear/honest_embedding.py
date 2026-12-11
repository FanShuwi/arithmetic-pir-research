"""Embed the eight-offset dual certificate in genuine fair-bit query pairs."""
from itertools import product
import json
from pathlib import Path

def mul(a,b):
    c=0
    while b:
        if b&1: c^=a
        a <<= 1
        if a & 16: a ^= 19
        b >>= 1
    return c

# The full empty and eleven singleton tables distinguish all 2048 physical targets.
# Store empty and singleton "one" counts; their complements follow by subtraction.
def direction(z):
    return (1,)+tuple((z>>j)&1 for j in range(11))
def sign(z):
    return 1-2*(z.bit_count()%2)
def query(seed):
    return (len(seed),)+tuple(sum((z>>j)&1 for z in seed) for j in range(11))

def main():
    n=11
    planes=[{x+16*mul(x,j) for x in range(16)} for j in range(16)]
    good=[v for v in planes if all(any(((255^lab)&x).bit_count()%2 for x in v)
                                  for lab in [0]+[1<<k for k in range(8)])]
    assert all(u&v=={0} for j,u in enumerate(good) for v in good[:j])
    cap=3
    assert len(good)>=2*cap
    def gadget(i,g):
        return {i+(x<<3) for x in good[g] if x}
    s0={z for z in range(1<<n) if sign(z)==-1}
    for i in range(8):
        for g in range(cap): s0 ^= gadget(i,g)
    center=query(s0)
    def witness(point):
        t,a,b,c=point
        beta={0:t-a-b-c,1:a,2:b,4:c}
        seed=s0.copy()
        for i,count in beta.items():
            flips=-count*sign(i)
            assert abs(flips)<=cap
            for h in range(abs(flips)):
                seed ^= gadget(i,cap+h if flips>0 else h)
        assert query(seed)==tuple(a+b for a,b in zip(center,tuple(point)+(0,)*8))
        assert all((i in seed)==(sign(i)<0) for i in range(8))
        return seed
    docs=json.loads(Path(__file__).with_name('certificate.json').read_text())
    addresses=set()
    for term in docs:
        i=sum(b<<j for j,b in enumerate(term['i']))
        lo,hi=tuple(term['q']),tuple(term['end'])
        seed=witness(lo if sign(i)>0 else hi)
        left,right=query(seed),query(seed^{i})
        pair=(lo,hi) if sign(i)>0 else (hi,lo)
        for actual,offset in zip((left,right),pair):
            assert actual==tuple(a+b for a,b in zip(center,tuple(offset)+(0,)*8))
            addresses.add(actual)
        assert query((seed^{i})^{i})==left
    assert len(addresses)==8
    dlist={direction(z):z for z in range(1<<n)}
    induced={(lo,hi,dlist[dd]) for lo in addresses for hi in addresses
             if (dd:=tuple(b-a for a,b in zip(lo,hi))) in dlist}
    assert len(induced)==16 and {i for _,_,i in induced}==set(range(8))
    print('n=11, 2048 genuine seed bits, 23 actual table cells encoded by 12 counts')
    print('induced actual edges across all 2048 directions:',len(induced))
    print('balanced true center:',center,'disjoint reservoir planes per target:',len(good))
    print('verified',len(docs),'signed certificate edges and their reverse at',len(addresses),'genuine addresses')
if __name__=='__main__': main()
