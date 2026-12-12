"""Exact local sweep equalities, occupancy and schedule calibrations."""
from fractions import Fraction as Fr
from itertools import combinations,product
from collections import Counter

def bits(z):
    while z:
        v=z & -z
        yield v.bit_length()-1
        z^=v


def pair(U,B):
    # All tuples represented in the ordered tensor basis with letters
    # alpha=1, beta=2, alpha+beta=3. Four point evaluations are independent.
    M = 1<<(U-1).bit_length()
    d=M//2 if 4*U>=3*M else M//4
    assert d>=1
    use=min(U,2*d-1)
    n=U+B
    delta=0
    bounds=[]
    channels=Counter()
    def term(x,y,fs):
        nonlocal delta
        out=1
        for j,f in enumerate(fs):
            out=sum(out<<(k<<j) for k in bits(f))
        delta^=(out<<(x<<n))^(out<<(y<<n))
    def child(x,y,fs,A,S):
        assert set(fs)<={A,S} and A!=S
        assert ((A&(x^y)).bit_count()&1) and not ((S&(x^y)).bit_count()&1)
        a=fs.count(A)
        assert max(a,n-a)<=max(d,U-d)+B
        bounds.append((a,n-a))
        term(x,y,fs)
    term(0,1,[1]*U+[2]*B)
    # Coefficient of degree d in the list on 2d-1 slots. No higher term.
    for inds in combinations(range(use),d):
        child(0,1,[2 if j in inds else 1 for j in range(U)]+[2]*B,1,2)
        channels['w']+=1
    for inds in combinations(range(2*d-1),d):
        main=[3 if j in inds else 1 for j in range(U)]
        for extra in product((1,3),repeat=B):
            fs=main+list(extra)
            child(0,2,fs,3,1)
            child(2,1,fs,1,3)
            channels['v']+=1
            channels['w+v']+=1
    assert delta==0
    return bounds,channels


def check_constants():
    # Exact rational witnesses to the inequalities used in the schedule
    # and the independent auxiliary row bound.
    x=Fr(1415,1000)
    assert x*x>2 and ((5+4*x)/3)**6<2**11
    assert Fr(4,3)**12<2**5
    print('row constant and communication comparison checked')

def main():
    checks=full=0
    for U in range(2,9):
        for B in range(5):
            bounds,counts=pair(U,B)
            full+=sum(counts.values())
            checks+=1
    print('dyadic two-group identities',checks,'expanded differences',full)
    check_constants()


if __name__=='__main__':
    main()
