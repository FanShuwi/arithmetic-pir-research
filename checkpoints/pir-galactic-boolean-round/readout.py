"""Exact checks for READOUT.md. Standard library, Python >=3.10, no floats."""
from fractions import Fraction as F
from itertools import product
from math import comb

def walsh(s, x):
    return (-1) ** ((s & x).bit_count() & 1)

def selector(a, b):
    return 1 & (a >> (1 + (b & 1)))

def check(game):
    X = range(8)
    # No advance choice of two physical bits on either side suffices.
    for t in range(3):
        assert any(game(a,b) != game(a ^ (1<<t), b) for a,b in product(X,repeat=2))
        assert any(game(a,b) != game(a, b ^ (1<<t)) for a,b in product(X,repeat=2))
    H = {(s,t): F(sum(game(a,b)*walsh(s,a)*walsh(t,b)
                         for a,b in product(X,repeat=2)),64)
         for s,t in product(X,repeat=2)}
    H = {k:v for k,v in H.items() if v}
    A,B = map(lambda j: sorted({k[j] for k in H}),[0,1])
    assert A == B == [2,3,4,5]
    moments = set()
    for a,b in product(X,repeat=2):
        assert sum(z*walsh(s,a)*walsh(t,b) for (s,t),z in H.items()) == game(a,b)
        # Square the two off-diagonal images, with state normalization.
        left = [sum(H.get((s,t),0)*walsh(t,b) for t in B) for s in A]
        right = [sum(H.get((s,t),0)*walsh(s,a) for s in A) for t in B]
        EL = sum(z*z for z in left)
        ER = sum(z*z for z in right)
        assert EL == F(sum(game(u,b)**2 for u in X),8)
        assert ER == F(sum(game(a,v)**2 for v in X),8)
        moments.add((len(A)*EL + len(B)*ER)/2)
    print("dictionaries", A, B, "nonzeros", len(H), "second moments", *sorted(moments))
    return moments

def check_sparse():
    # Signed erasure scores of degree two in each row/column of the acceptance graph.
    for m in (3, 5, 17):
        score = lambda a,b: int((b-a)%m==0)-int((b-a)%m==1)
        counts = set()
        for a,b in product(range(m),repeat=2):
            counts.add(F(sum(score(a,v)**2+score(v,b)**2 for v in range(m)),2))
        assert counts == {2}
        print("cyclic alphabet",m,"max row/column square sum",*counts)

def cost(n, upload, answer, signal_bits):
    # Explicit constant from the symmetric-subspace and Nayak bounds.
    # Find d making 50(upload+3) B(answer,d) > 2^(n-2*signal_bits).
    s = 0
    for d in range(answer+1):
        s += comb(answer,d)
        if 50*(upload+3)*s > 1 << (n-2*signal_bits):
            print("necessary", n, upload, answer, signal_bits, "first degree", d)
            return

if __name__ == "__main__":
    assert 3**75 < 2**119
    sign = lambda a,b: (-1)**(selector(a,b)^selector(b,a))
    assert check(sign) == {4}
    assert check(lambda a,b: sign(a,b)*int((a^b)&1 == 0)) == {2}
    check_sparse()
    for n in [64,256,1024,4096]:
        cost(n, n**3, n**2, n.bit_length()-1)
