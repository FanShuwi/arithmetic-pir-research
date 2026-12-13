"""Check the two counting arguments on exact finite sets, without random sampling."""
from itertools import combinations, product, permutations
from math import prod, comb
from collections import Counter
from fractions import Fraction as Q


def powers(k):
    return list(range(1 << k))


def tables(d):
    return [sum(((h & x).bit_count() & 1) << x for x in powers(d)) for h in powers(d)]


def score(table, signals, labels):
    return max(sum(1-2*((table[x]>>y & 1) ^ b) for y, b in zip(signals,labels)) for x in range(len(table)))


def decoder_gap():
    n,t,m=4,3,3
    words=powers(n)
    ars=[[(z>>(x%m)&1) ^ (z>>((x+1)%n)&z>>((x+2)%n)&1) for z in words]
         for x in range(m)]
    brs=[[((z*x+z*z+29*x)>>(x+2))&1 for z in words] for x in range(m)]
    laws=[]
    for i,a,b in product(range(n),range(m),range(m)):
        y=[x+2*y for x,y in zip(ars[a],brs[b])]
        D=tables(2) + [u^15 for u in tables(2)]
        if (a+b+i)%3==0:D=D[:1]
        elif (a*b+i)%3==1:D+= [8,7]
        target=[x>>i&1 for x in words]
        opt=Q(score(D,y,target),len(y))
        avg=Q(sum(score(D,[y[j] for j in js],[target[j] for j in js])
                    for js in product(words,repeat=t)),t*len(words)**t)
        assert opt<=avg
        if len(D)==1:assert avg==opt
        laws.append(avg-opt)
    print('triples',len(laws),'word samples each',len(words)**t,
          'mean gain',sum(laws)/len(laws),'maximum gain',max(laws))


def multiplicities():
    # Four possible sites. Each triple is marked by a different deterministic bit.
    m=4
    ps=list(permutations(range(m)))
    counts=0
    for bits in range(1<<(2*m)):
        mark=lambda a,b: (bits>>(2*a+(b-a)%2))&1
        support=[sum(mark(a,b) for b in range(m)) for a in range(m)]
        hits=[sum(mark(a,p[a]) for a in range(m)) for p in ps]
        for s in range(1,m+1):
            # Number of injections selected at s specified successful rows.
            lhs=Q(sum(comb(h,s) for h in hits),len(ps))
            rhs=Q(sum(prod(support[j] for j in J)
                      for J in combinations(range(m),s)),prod(range(m-s+1,m+1)))
            assert lhs<=rhs
            if s==1:assert lhs==rhs
            counts+=1
    print('falling factorial checks',counts)


def plant():
    # t=8 sampled words, N=2^8 labels constructed to have all possible columns.
    # Vary the typed pair of reply strings over every assignment on this sample.
    n=256
    t=8
    mask=(1<<t)-1
    hist=Counter()
    for f,g in product(range(n),repeat=2):
        h={0,mask,f,f^mask,g,g^mask,f^g,f^g^mask}
        hist[len(h)]+=1
        assert len(h) in (2,4,8)
    print('parity menus: exact label counts for all indexed endpoint tuples',
          sorted(hist.items()))
    # A third answer bit can distinguish the eight rows, making a general
    # lookup fit every label in the same sample. Both roles have been used.
    selected=(170,204,240)
    z=[sum((w>>i&1)<<b for b,w in enumerate(selected)) for i in range(t)]
    assert len(set(z))==t
    allfit=linfit=0
    for w in range(n):
        labels=[w>>j&1 for j in range(t)]
        allfit+=score(powers(t),z,labels)==t
        linfit+=score(tables(3)+[v^mask for v in tables(3)],z,labels)==t
    assert (allfit,linfit)==(256,16)
    print('unrestricted versus affine lookup with same 3 answer bits',allfit,linfit)


def finite_scale():
    # Exact, sufficient arithmetic for (3). No floating point exponents.
    # e<3, ln(2)<1. g=1, d=2^20, s=d+1 advice bits, N=2^64.
    d,N=1<<20,1<<64
    t=32*(d+1+70)
    R=32*(d+1)
    assert d+1+2+64+4<=t//16
    assert (2*9*R*4)<<32 <= N
    assert d*t<N
    print('parameters d=2^20, N=2^64: integer check, log2 tail <= 3 - 7 NM')


if __name__=='__main__':
    decoder_gap()
    multiplicities()
    plant()
    finite_scale()
