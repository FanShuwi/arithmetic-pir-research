"""Exact irregular-coupling and true XOR query coverage checks (standard library)."""
from fractions import Fraction as Q
from itertools import product


def moment_check():
    tables = (((3, 1, 0), (0, 2, 1), (1, 0, 0)),
              ((1, 2, 1), (3, 0, 0), (0, 1, 0)))
    # Eight equally likely fair-bit seeds per target; the three physical address
    # names are distinct binary strings (00,01,10), independent of native field.
    mu = (Q(1, 2), Q(3, 8), Q(1, 8))
    for i, table in enumerate(tables):
        P = [[Q(k, 8) for k in row] for row in table]
        assert tuple(map(sum,P)) == mu == tuple(map(sum,zip(*P)))
        W = [[P[x][y]/(mu[x]*mu[y]) for y in range(3)] for x in range(3)]
        D = sum(mu[x]*mu[y]*W[x][y]**2 for x,y in product(range(3),repeat=2))
        moments = [Q(0)]*4
        hit = Q(0)
        for x0,x1,y0,y1 in product(range(3),repeat=4):
            mass=mu[x0]*mu[x1]*mu[y0]*mu[y1]
            score = sum(W[x][y] for x in (x0,x1) for y in (y0,y1))/4
            hit += mass*(score>0)
            moments[0] += mass*score
            moments[1] += mass*score**2
            moments[2] += mass*(W[x0][y0]>0)
            moments[3] += mass*((W[x0][y0]>0) and (W[x0][y1]>0))
        assert moments[0]==1 and moments[1]==1+(D-1)/4
        assert 1/moments[1]<=hit and D<=len(mu)
        assert moments[3]!=moments[2]**2  # unweighted cell indicators can be correlated
        print(f"target {i}: D={D}, exact two-by-two hit={hit}, bound={1/moments[1]}, "
              f"unweighted shared-index covariance={moments[3]-moments[2]**2}")


def xor_check():
    # One cyclic relation (xor of the first four directions is zero),
    # and one direction outside their affine span.
    directions=(0,1,2,3,4)
    g=list(range(8))
    # Characteristic-independent literal support, uniform mask on 8 addresses.
    for d in directions:
        assert sorted(x^d for x in g)==g
    best=Q(0)
    full=100
    for a in range(1,256):
        for b in range(1,256):
            n=a.bit_count()+b.bit_count()
            hits=sum(any((a>>x)&1 and (b>>(x^d))&1 for x in g) for d in directions)
            best=max(best,Q(hits,n))
            if hits==len(directions): full=min(full,n)
    assert best==1 and full==5
    print(f"XOR fixture: all 65025 nonempty table pairs, maximum distinct-target density={best}, "
          f"minimum endpoints covering all five={full}")


if __name__=="__main__":
    moment_check()
    xor_check()
