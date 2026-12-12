"""Tests of the distinction between generic marginals and a generic pair."""
from collections import Counter
from itertools import product, combinations
from math import comb
import sympy as s


def basis(q, sets):
    # The row of squarefree cubics and the first partials.
    return s.Matrix([[s.prod(q[i] for i in A if i != j) if j < 0 or j in A else 0
                      for A in sets] for j in range(-1, len(q))])


def shift(P, v):
    return tuple(x + y for x, y in zip(P, v))


def test_cubic():
    # Independent coefficient identity over Z without inverting a slope.
    a, b, t = s.symbols("a b t")
    u, v = a, a*b-1
    c = b**3*((a*b)**2 - 5*(a*b)*v + 10*v**2)
    d = -10*(a*b)**2 + 5*(a*b)*v - v**2
    for h in range(4):
        val = 0
        for scale, mult in ((u, c), (v, d)):
            poly = (scale*t)**h
            deriv = s.diff(poly,t)
            val += mult*(deriv.subs(t,0)+deriv.subs(t,1)-2*(poly.subs(t,1)-poly.subs(t,0)))
        assert s.expand(val) == int(h==3)
    print("cubic and unimodular recombination over Z: 4 coefficient tests")

    # Nonempty case where even the combined first jets at the diagonal miss a unit.
    m = 9
    sets = list(combinations(range(m), 3))
    idx = 0
    e = s.eye(len(sets))[idx, :]
    X = [tuple(range(1,m+1)), tuple(2**j for j in range(m))]
    data = s.Matrix.vstack(*(basis(x, sets) for x in X))
    J1 = data.col_join(s.Matrix([[x[next(iter(set(A)-{i,j}))] if i in A and j in A else 0
                          for A in sets] for x in X for i,j in combinations(range(m),2)]))
    J2 = J1.col_join(s.Matrix([[int(A == B) for A in sets] for B in sets]))
    # Every Hasse coefficient through order 2 of gradient is accounted for.
    def ranks(M):
        return M.to_DM().rank(), M.col_join(e).to_DM().rank()
    Y = [shift(x,[scale*int(j in sets[idx]) for j in range(m)]) for x,scale in zip(X,[2,5])]
    actual = data.col_join(s.Matrix.vstack(*(basis(y,sets) for y in Y)))
    diagonal = data.col_join(data)
    r = list(map(ranks,(actual,diagonal,J1,J2)))
    print("two cubic blocks at m=9, N=84, ranks without/with target, actual, diagonal, J1, J2:", r)
    assert r[0][0] == r[0][1] and r[1][0] < r[1][1] and r[2][0] < r[2][1]
    assert r[3][0] == comb(m,3)
    # For generic x and m>=9 the bound m(m-1) < C(m,3) holds. A symbolic permutation argument is given in the note.


def test_real():
    # Smallest nontrivial two-block inner-product sampler, all seeds and targets.
    for p in (2, 3, 5):
        n = 2
        base = list(product(range(p), repeat=2*n))
        counts = 0
        for i in range(n):
            left, right = Counter(), Counter()
            for a,b in product(range(p), repeat=2):
                vec = [a*int(j==i) for j in range(n)]+[(a*b-1)*int(j==i) for j in range(n)]
                for x in base:
                    y = tuple((v+j)%p for v,j in zip(x,vec))
                    assert y != x
                    left[x]+=1
                    right[y]+=1
                    for j in range(n):
                        c = b*(y[j]-x[j])-(y[n+j]-x[n+j])
                        assert c % p == int(j==i)
                    counts+=1
            assert left == right == Counter({x:p*p for x in base})
        print("prime",p,"complete-query exact counts and all target rows",counts)


def test_algebraic_fiber():
    # A derivative span with genuinely algebraic, nonconstant constants:
    # K=Q(s^2), L=Q(s,t), D=d/dt. The two base constants for the
    # columns with coefficients in (1,s) are visible already after reduction.
    t,r=s.symbols("t r")
    x = r**2
    W=s.Matrix([[1+t**7,r*(1+t**7),t**7,r**2*t**7]])
    basis=W.col_join(W.diff(t)).rref()[0]
    assert basis == s.Matrix([[1,r,0,0],[0,0,1,x]])
    assert W.col_join(W.diff(t).subs(t,0)).subs(t,0).rank()==1
    print("stable fiber basis over Q(s) above Q(s^2): rank 2 generically, rank 1 at t=0")


if __name__ == "__main__":
    test_real()
    test_cubic()
    test_algebraic_fiber()
