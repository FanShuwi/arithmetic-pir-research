"""Independent finite checks for CUTS. No package dependencies."""
from fractions import Fraction
from itertools import combinations, product
from math import comb
from random import Random

def main():
    tests = averages = columns = 0
    for w in range(1, 65):
        for h in range(w + 1):
            a = [Fraction(comb(h,r),comb(w,r)) for r in range(w + 1)]
            assert all(v >= z for v,z in zip(a,a[1:]))
            assert all(v + y >= 2*z for v,z,y in zip(a,a[1:],a[2:]))
            tests += 1
    print("convex, nonincreasing:", tests)
    rng = Random(1235813)
    for w in range(1, 10):
        for _ in range(14):
            supp = [rng.randrange(1, 1 << w) for _ in range(15)]
            k = (sum(s.bit_count() for s in supp) + len(supp)-1) // len(supp)
            for h in range(w+1):
                total = sum(sum(not (s & ~sum(1<<a for a in t)) for s in supp)
                            for t in combinations(range(w),h))
                predicted = sum(Fraction(comb(h,s.bit_count()),comb(w,s.bit_count())) for s in supp)
                assert Fraction(total,comb(w,h)) == predicted
                assert predicted >= len(supp)*Fraction(comb(h,k),comb(w,k))
                averages += 1
    print("restriction averages and Jensen:", averages)
    # Check the coupling and the scalar exception rule for all endpoint pairs.
    for h in range(1,4):
        m = (1<<h)-1
        for z in product(range(4),repeat=h):
            def row(coeff):
                val = 0
                for j,x in enumerate(z):
                    if coeff >> j & 1:
                        val ^= x
                return val
            for w in product(range(4),repeat=h):
                def other(coeff):
                    val = 0
                    for j,x in enumerate(w):
                        if coeff >> j & 1:
                            val ^= x
                    return val
                right = [other(a) for a in range(m+1)]
                left = [row(a) for a in range(m+1)]
                for a,b in product(range(m+1),repeat=2):
                    i = left[a]^right[b]
                    if i not in (1,2):
                        continue
                    assert any(left[a^r]^right[b^r] == i for r in range(m+1))
                    if h==1 and left[1]^right[1]!=i:
                        assert i in (left[1],right[1])
                    columns += 1
    print("valid binary masked row pairs (two input bits):", columns)

if __name__ == "__main__":
    main()
