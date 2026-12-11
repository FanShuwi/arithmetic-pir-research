"""Optimization of the standalone virtual-lift game on finite small instances."""
from collections import Counter
from itertools import product
from math import cos, pi


def maximum(B,G):
    raw=list(product(range(B), repeat=G))
    bits=list(product((0,1), repeat=G))
    vals=list(product(range(3), repeat=G))
    index={y:i for i,y in enumerate(raw)}
    predictions=[[(index[tuple((a-b)%B for a,b in zip(y,c))],c) for c in bits] for y in raw]
    best=0
    for right in product(vals, repeat=len(raw)):
        score=0
        for moves in predictions:
            rn=Counter(tuple((v+2*b)%3 for v,b in zip(right[i],c)) for i,c in moves)
            score+=max(rn.values())
        best=max(best,score)
    denominator=len(raw)*len(bits)
    assert best/denominator <= ((1+2*cos(pi/(3*B)))/3)**G
    if G==1: assert best==denominator-1
    print(f'B={B}, G={G}: optimum {best}/{denominator} over all local vector readouts modulo 3.')


if __name__=='__main__':
    for args in ((2,1),(4,1),(8,1),(2,2)): maximum(*args)
