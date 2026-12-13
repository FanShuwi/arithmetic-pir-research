"""Exact finite alignment and dense-probe tests. Python 3 standard library."""
from collections import Counter
from itertools import combinations
from math import comb

def rank(words):
    piv={}
    for x in words:
        while x:
            i=x.bit_length()-1
            if i in piv:
                x ^= piv[i]
            else:
                piv[i]=x
                break
    return len(piv)

# A real one-round scheme on 128 bits. Target has a six-bit hidden field and a tag bit.
# Send the 7-bit shares with 6-bit pad words, one bit on the left, a padded 128-bit
# spanning-basis answer on the right. These expensive answers only check the lower test.
def seen(u,v,B):
    return B ^ ((v&63) & (7 if (u>>6) else 56))

def left_row(u,Y):
    if u>>6:
        return 1<<(Y&7)
    return (1<<(Y&56)) if Y&56 else 0

def z(u,v,B):
    # Let the left-use decision vary with the partner.
    on=(int((u&63)==0) | ((v^B)&1))
    L=left_row(u,seen(u,v,B))
    return (1<<(u^v)) ^ (L*on)

def full_queries():
    domain=range(128)
    for x in domain:
        image=set()
        for v in domain:
            for B in range(64):
                u=x^v
                Y=seen(u,v,B)
                image.add((u,Y))
                used=int((u&63)==0) | ((v^B)&1)
                assert (z(u,v,B) ^ (used*left_row(u,Y)))==(1<<x)
        assert len(image)==8192
    print('both full TVs zero, binary unit rows on',128*8192,'edges')

def align_two():
    # For tag t the word u on the chosen slice is (t xor vtag,0).
    # Match the first half of v against t=0 and the other half against t=1.
    hist=Counter()
    for vtag in [0,1]:
        for B0 in range(64):
            probes=[[],[]]
            addresses=[set(),set()]
            for y in range(64):
                v=(vtag<<6)+y
                B=B0 ^ (y if vtag else 0)
                for t in (0,1):
                    u=(t^vtag)<<6
                    addresses[t].add((u,seen(u,v,B)))
                    probes[t].append(z(u,v,B)&((1<<64)-1))
            assert list(map(len,addresses))==[8,8]
            lost=sum(z0==0 or z0==z1 for z0,z1 in zip(*probes))
            assert lost<=16
            if B0==vtag==0:
                assert lost==15
                assert rank(probes[1]+[r^(1<<i) for i,r in enumerate(probes[0])])==15
            hist[lost]+=1
    print('one-other-probe failures out of 64 on each alignment, cap 16:',sorted(hist.items()))

def contrasts():
    # Larger l to hold one free bit for each of three four-corner tests.
    # The database on the tested tags is accessed symbolically as pairs (table,hidden).
    Js=list(combinations(range(3),2))
    l=12; D=1<<l
    words=[]
    for j,J in enumerate(Js):
        for t in range(4):
            W=sum(((t>>r)&1)<<i for r,i in enumerate(J))
            words.append((j,W))
    controls=[sum((((j+1)*13+3*w+5)>>((i+j)%5)&1)<<i
                  for i in range(l)) for j,w in words]
    switches=sum(controls[i]&(1<<i) for i in range(l))
    for tv in [0,2,3]:
        for vz in range(8):
            # Use a translated visible pattern so exactly one corner survives for each J.
            start=157*tv+vz
            for y in range(D):
                B=start ^ (switches&y)
                hits=[0]*len(Js)
                for m,(j,w) in enumerate(words):
                    uvis=w
                    tag=(tv^j)^tv
                    Y=B^(controls[m]&y)
                    u=(tv^j,uvis)
                    y1=y^(1<<m)
                    assert Y==(start^(switches&y1)^(controls[m]&y1))
                    if all(not ((uvis^vz)>>i&1) for i in Js[j]):
                        assert tag==j
                        hits[j]+=1
                assert hits==[1]*len(Js)
    assert len(words)==comb(3,2)*4
    print('three simultaneous contrasts: one survivor each, left images agree on',
          3*8*D*l,'paired trials')

def dense():
    # All columns of a binary simplex, as functionals on one shared XOR of blocks.
    U=list(range(1,16))
    assert rank(U)==4
    assert all(rank([x,y])==2 for x,y in combinations(U,2))
    for x in U:
        y=1 if x!=1 else 2
        assert x^y in U and len({x,y,x^y})==3
    # Affine example. Many nonzero off-diagonal entries, a private column at each block.
    D=9
    matrix=[(1<<(2*i)) ^ sum(1<<(2*j+1) for j in range(D)) for i in range(D)]
    for i in range(D):
        proj=[(z>>(2*i))&3 for z in matrix]
        assert rank(proj)==2 and rank([x for j,x in enumerate(proj) if i!=j])==1
    assert rank(matrix)==D
    print('dense simplex rank 4 on 15 tags, all pairs independent, triples can fail')
    print('dense private-column example rank 9, all off-diagonal blocks nonzero')

if __name__=='__main__':
    full_queries()
    align_two()
    contrasts()
    dense()
