"""Signed arithmetic and binary uniqueness in the forced-profile family."""
from itertools import combinations, product
from math import comb


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def binary_rank(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length() - 1
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
    return len(basis)


def build(r, k, repeats):
    def unit(a):
        return tuple(int(h==a) for h in range(r))
    types = [(unit(a), unit(a)) for a in range(r)]
    types += [(tuple(x-y for x,y in zip(unit(a),unit(b))),unit(a))
              for a,b in combinations(range(r),2)]
    main = [(unit(min(S)),tuple(int(h in S) for h in range(r)))
            for S in combinations(range(r),k)]
    return main + [pair for pair in types for _ in range(repeats)], len(main)


def check():
    # Three ambient rows give enough overlap to exercise the signed differences.
    records, primary = build(3,2,3)
    n = len(records)
    units = [1<<i for i in range(n)]
    masks = [sum(1<<z for z,(b,_) in enumerate(records)
                 if z==i or dot(c,b)==0) for i,(_,c) in enumerate(records)]
    assert binary_rank(masks)>=n-4
    assert binary_rank(mask ^ masks[0] for mask in masks)>=n-5
    def endpoint(q):
        return [sum(1<<z for z,(b,_) in enumerate(records)
                    if (b[h]&1) and q>>z&1) for h in range(3)]
    def good(q):
        return all(((q>>i)&7).bit_count()>=2
                   for i in range(primary,n,3))
    all_ones=(1<<n)-1
    pattern_good=((1<<primary)-1) | sum(3<<i for i in range(primary,n,3))
    assert good(all_ones) and good(pattern_good)
    count=0
    for i,(_,c) in enumerate(records):
        for mask_site in (all_ones,pattern_good,0):
            for right_first in (False,True):
                left,right=(mask_site,mask_site^masks[i])
                if right_first: left,right=right,left
                correction=1 if left>>i&1 else -1
                diff=[(int(left>>z&1)-int(right>>z&1))*dot(b,c)*correction
                      for z,(b,_) in enumerate(records)]
                assert diff==[int(z==i) for z in range(n)]
                if good(mask_site):
                    bank=endpoint(left)+endpoint(right)
                    assert binary_rank(bank)==6
                    answers=[]
                    for coeffs in product(range(2),repeat=6):
                        val=0
                        for bit,row in zip(coeffs,bank):
                            if bit: val^=row
                        if val==units[i]: answers.append(coeffs)
                    assert answers==[c+c]
                    count+=1
    subsets=list(combinations(range(3),2))
    profiles=[sum(1<<j for j,S in enumerate(subsets)
                  if all(c[h] for h in S)) for _,c in records[:primary]]
    assert binary_rank(profiles)==comb(3,2)
    print('records',n,'primary',primary,'integer column coefficients checked',6*n*n)
    print('honest oriented good-site cases with unique coefficients on both roles',count)
    print('degree-two primary minor rank',binary_rank(profiles))
    print('mask rank',binary_rank(masks),'translation-difference rank',
          binary_rank(mask^masks[0] for mask in masks))


if __name__=='__main__':
    check()
