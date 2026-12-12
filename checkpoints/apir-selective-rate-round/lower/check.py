"""A real adaptive one-round toy and exact counts for the weighted argument."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb

# Four target bits. A two-bit prefix with unequal fiber sizes 8,4,2,2
# followed by three bits identifying each database within the fiber.
n,S=4,5
sizes=(8,4,2,2)
X=range(1<<n)
stored={}
for z,size in enumerate(sizes):
    for index in range(size):
        stored[sum(sizes[:z])+index]=(z<<3)|index
inv={v:x for x,v in stored.items()}
assert len(inv)==16
# For a right query q and prefix z, first probe the two prefix bits,
# then stop if q < L[z]. Otherwise read the rest and report the database.
L=(1,2,3,3)

def right(q,x):
    probes=[]
    def read(j):
        probes.append(j)
        return (stored[x]>>j)&1
    z=2*read(4)+read(3)
    if q<L[z]:
        return (z,None),probes
    w=4*read(2)+2*read(1)+read(0)
    return (z,inv[8*z+w]),probes

def left(q,x):
    z=stored[x]>>3
    return tuple((x>>(q^i))&1 for i in range(L[z]))+(0,)*(3-L[z])

def decode(i,q,a,b):
    z,ans=b
    return a[q^i] if ans is None else (ans>>i)&1

paths=[]
for i in range(4):
    assert Counter(q^i for q in range(4))==Counter(range(4))
    for q in range(4):
        for x in X:
            b,path=right(q^i,x)
            if i==0:
                paths.append(path)
            assert decode(i,q,left(q,x),b)==(x>>i)&1
            assert len(left(q,x))==3 and len(path)==len(set(path))

# Simulatability until first erasure, checked for EVERY three-bit erasure.
J0={0,1,2}
for m in range(S+1):
    total=0
    for J in combinations(range(S),m):
        seen={}
        for x in X:
            z=tuple((stored[x]>>j)&1 for j in range(S) if j not in J)
            for q in range(4):
                ans,path=right(q,x)
                miss=set(path).isdisjoint(J)
                witness=(miss,ans if miss else None)
                assert seen.setdefault((z,q),witness)==witness
                total+=int(miss)
    expected=sum(comb(S-len(path),m) for path in paths)
    assert total==expected
    K=Fraction(sum(map(len,paths)),len(paths))
    assert Fraction(total,len(paths)*comb(S,m))>=1-m*K/S
print("all 256 honest decodings, 32 erasures and all reference miss averages, E probes",K)

# Use J0 which hides the entire low three-bit suffix. On the shared
# left mask q each availability probability is L[z]/4. No q makes
# all four targets available. Give Z. Compute all entropies exactly:
# the fibers of X, and of X given A,z,q, have power-of-two sizes.
H=weighted=accept=mutual=Fraction(0)
for z,size in enumerate(sizes):
    xs=[x for x in X if stored[x]>>3==z]
    bits=size.bit_length()-1
    assert len(xs)==1<<bits
    p=Fraction(size,16)
    g=Fraction(L[z],4)
    H+=p*bits
    weighted+=p*g*bits
    accept+=p*g
    for q in range(4):
        misses=[]
        for i in range(4):
            miss={set(right(q^i,x)[1]).isdisjoint(J0) for x in xs}
            assert miss=={(q^i)<L[z]}
            misses.append(miss.pop())
        assert sum(misses)==L[z]<4
        counts=Counter(left(q,x) for x in xs)
        assert all(k&(k-1)==0 for k in counts.values())
        rem=Fraction(sum(k*(k.bit_length()-1) for k in counts.values()),size)
        mutual+=p*(bits-rem)/4
assert 3>=mutual>=weighted
assert weighted<accept*H # naive replacement loses the dependence
# Check weighted >= accept*(m-r+log2(accept)) without logarithm rounding.
rhs=weighted/accept-(3-(S-n))
assert (Fraction(2)**rhs.numerator)>=accept**rhs.denominator
print("J={0,1,2}: no simultaneous miss, min availability averaged",accept)
print("I(X;A|Z,q)",mutual,"weighted entropy",weighted,"invalid product",accept*H)
