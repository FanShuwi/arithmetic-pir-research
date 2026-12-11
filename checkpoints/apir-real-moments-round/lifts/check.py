"""Standard-library calibration of raw words, catalog moments and invariant generators."""
from itertools import combinations, product
from fractions import Fraction
from collections import Counter

s, w = 3, 3
Q, q = 2**w, 2**(w-1)
names = list(range(2**s))
raw = [A for A in names if A.bit_count()<w]
nonempty = [A for A in raw if A]

def sign(u,M):
    return (-1)**((u&M).bit_count()%2)

def reduced(M, constant, sing):
    # All higher raw pads are frozen at a deterministic multiple of their
    # actual coefficients. Pairwise independence holds given those pads.
    return (constant - 2*sum(b for k,b in enumerate(sing) if M & (1<<k))
            + 4*sum(1+ij for ij in raw if ij.bit_count()==2 and M&ij==ij)) % Q

def verify_catalog(family, fixed_empty=None):
    classes = [int((3*M+2*M.bit_count()+1)%Q) for M in family]
    pairs = {(i,j): Counter() for i,j in combinations(range(len(family)),2)}
    outcomes = []
    consts = [fixed_empty] if fixed_empty is not None else list(range(1,Q,2))
    for c in consts:
        for sing in product(range(q),repeat=s):
            rs=[reduced(M,c,sing) for M in family]
            outcomes.append(sum((v-cut)%Q in (0,Q-1) for v,cut in zip(rs,classes)))
            for (i,j), counts in pairs.items():
                counts[rs[i],rs[j]]+=1
    for counts in pairs.values():
        assert len(counts)==q*q and len(set(counts.values()))==1
    mean=Fraction(sum(outcomes),len(outcomes))
    var=sum((z-mean)**2 for z in outcomes)/len(outcomes)
    cap=Fraction(q-1, q-1+len(family))
    assert mean==Fraction(len(family),q) and var==Fraction(len(family)*(q-1),q*q)
    assert Fraction(outcomes.count(0),len(outcomes))<=cap
    print(f"L={len(family)} anchored={fixed_empty is not None} pair count={len(pairs)} E={mean} Var={var} calibrated success={Fraction(outcomes.count(0),len(outcomes))} universal cap={cap}")

verify_catalog(names)
verify_catalog([M for M in names if M&1],fixed_empty=3)

# Explicit Möbius inverse: signed integral combinations generate raw e_A, A≠∅.
for A in nonempty:
    combo=[sum((-1)**(A.bit_count()-B.bit_count())*int(C&B==C)
               for B in nonempty if B&A==B) for C in nonempty]
    assert combo==[int(C==A) for C in nonempty]

checks=0
for c in range(Q):
    for sing in product(range(2),repeat=s):
        for M,u,X in product(names,names,range(2)):
            beta=reduced(M,c,sing)
            # Direct physical raw Y_A, not an assumed virtual endpoint formula.
            Y=0
            for A in raw:
                if A&M!=A: continue
                pad=c if A==0 else (sing[A.bit_length()-1] if A.bit_count()==1 else 1+A)
                Y+=(-2)**A.bit_count()*((pad+X*int(A&u==A))%Q)
            assert Y%Q==(beta+sign(u,M)*X)%Q
            b=sum((bit%2)<<i for i,bit in enumerate(sing))
            # Division by I^{Y_empty} leaves the ordinary Walsh exponent 0 or 2.
            assert (Y-(c+X))%4==int(sign(b^(u if X else 0),M)==-1)*2
            checks+=1
print(f"Q={Q} s={s} raw monomials={len(raw)} nonempty Mobius generators={len(nonempty)} physical phase evaluations={checks}")
