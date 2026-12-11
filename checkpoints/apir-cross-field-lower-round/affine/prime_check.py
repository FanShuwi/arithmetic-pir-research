"""Exact calibration of a positive-codimension affine query and repeated sampling."""
from collections import Counter
from fractions import Fraction
from itertools import combinations,product
from sympy import Matrix,eye,zeros


def rank_mod(rows, p):
    a=[[int(x)%p for x in row] for row in rows]
    pivot=0
    for col in range(len(a[0])):
        found=next((j for j in range(pivot,len(a)) if a[j][col]), None)
        if found is None:
            continue
        a[found],a[pivot]=a[pivot],a[found]
        inv=pow(a[pivot][col],-1,p)
        v=[x*inv%p for x in a[pivot]]
        for row in range(pivot+1,len(a)):
            t=a[row][col]
            a[row]=[(x-t*y)%p for x,y in zip(a[row],v)]
        pivot+=1
    return pivot


def main():
    # Seven seed wires in the order z,r0,r1,r2,s0,s1,s2.
    left=eye(4).row_join(zeros(4,3))
    right=left.copy()
    for j in range(3):
        right[j+1,4+j]=2
    comb=left.col_join(right)
    assert (left.rank(),right.rank(),comb.rank())==(4,4,7)
    witness=comb[[0,1,2,3,5,6,7],:]
    assert witness.det()==8
    # Saturated lattice of the illustrative slope direction (2,4) reduces to
    # a line in every characteristic. Its unsaturated columns can lose that rank.
    for p in (2,3,5):
        ranks=tuple(rank_mod(m.tolist(),p) for m in (left,right,comb))
        defect=ranks[0]+ranks[1]-ranks[2]
        assert defect==(4 if p==2 else 1)
        print(f"F_{p}: actual ranks {ranks}, honest product fraction {Fraction(1,p**defect)}, joint minor 8")
        assert rank_mod([[1,2]],p)==1
        assert rank_mod([[2,4]],p)==int(p!=2)
        if p==2:
            for i in range(3):
                for r in product(range(2), repeat=3):
                    shifted=[(a+int(j==i))%2 for j,a in enumerate(r)]
                    assert [(a-b)%2 for a,b in zip(shifted,r)]==[int(j==i) for j in range(3)]
        else:
            for i in range(3):
                s=[(-pow(2,-1,p)*int(j==i))%p for j in range(3)]
                assert all((int(i==j)+2*s[j])%p==0 for j in range(3))
    p=3
    actual=set()
    for vals in product(range(p), repeat=7):
        z=vals[0]; r=vals[1:4]; s=vals[4:]
        physical_left=(z,)+r
        physical_right=((z+1)%p,)+tuple((a+int(j==1)+2*b)%p for j,(a,b) in enumerate(zip(r,s)))
        actual.add((physical_left,physical_right))
    assert len(actual)==3**7 and Fraction(len(actual),3**8)==Fraction(1,3)
    # The only genuine equation at this good prime is zR−zL=i; compute exactly
    # the dependence of two table draws on each side, without scanning other wires.
    marg=Counter(); pair=Counter(); pop=Counter()
    for a,b,c,d in product(range(p),repeat=4):
        hits=[(y-x-1)%p==0 for x in (a,b) for y in (c,d)]
        pop[sum(hits)]+=1
        for j,h in enumerate(hits):
            marg[j]+=int(h)
        for j,k in combinations(range(4),2):
            pair[j,k]+=int(hits[j] and hits[k])
    assert set(marg.values())=={3**3} and set(pair.values())=={3**2}
    print("F_3 distinct true pairs",len(actual),"of",3**8,
          "two-by-two grid overlap",Fraction(3**4-pop[0],3**4),
          "all six two-cell probabilities",Fraction(1,9))


if __name__=="__main__":
    main()
