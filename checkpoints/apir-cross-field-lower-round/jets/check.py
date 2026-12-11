"""Exact small diagnostics for characteristic-zero jet descent. Python standard library."""
from collections import Counter
from fractions import Fraction
from itertools import product


def rank(rows, prime=None):
    mat = [[Fraction(x) if prime is None else x % prime for x in row] for row in rows]
    k = 0
    for j in range(len(mat[0])):
        pivot = next((i for i in range(k, len(mat)) if mat[i][j]), None)
        if pivot is None:
            continue
        mat[k], mat[pivot] = mat[pivot], mat[k]
        d = mat[k][j]
        for i in range(k + 1, len(mat)):
            if not mat[i][j]:
                continue
            c = mat[i][j] / d if prime is None else mat[i][j] * pow(d, -1, prime) % prime
            vals = [v-c*w for v,w in zip(mat[i],mat[k])]
            mat[i] = vals if prime is None else [v % prime for v in vals]
        k += 1
        if k == len(mat):
            break
    return k


def rows(z, b):
    return [[val if k == c else 0 for val in z for k in range(b)] for c in range(b)]


def calibration():
    s = b = 3
    n = s*b
    jets = [r for j in range(s) for r in rows([int(k==j) for k in range(s)], b)]
    assert rank(jets)==n
    draws=0
    for p in (2,3,5):
        for j,k in product(range(s),range(b)):
            left=Counter()
            right=Counter()
            for z in product(range(p),repeat=s):
                old=list(z)
                nxt=old.copy()
                nxt[j]+=1
                target=[int(c==j*b+k) for c in range(n)]
                a=rows(old,b)[k]
                w=rows(nxt,b)[k]
                assert [c-d for c,d in zip(w,a)]==target
                addr=tuple(v%p for v in nxt)
                actual=rows(addr,b)[k]
                assert [(c-d)%p for c,d in zip(actual,a)]==target
                left[z]+=1
                right[addr]+=1
                draws+=1
            assert left==right and set(left.values())=={1} and len(left)==p**s
    print("9-record sharp native difference: direction-derivative rank 9; honest draws", draws,
          "native integer coefficients", draws*n, "two named uniform marginals at 2,3,5")


def collision_example():
    target=[0,0,0,0,1]
    def u(t):
        return [1,t,t*t,t**3,0]
    def v(t):
        return u(t-1)[:4]+[1]
    def prime_row(t):
        return [0,1,2*t,3*t*t,0]
    for t in (-2,0,5):
        bank=[u(t),v(t),prime_row(t),prime_row(t-1)]
        assert [a-b for a,b in zip(v(t+1),u(t))]==target
        for p in (None,2,3,5,7):
            assert rank(bank,p)==4 and rank(bank+[target],p)==5
            assert rank([u(t),v(t+1),target],p)==2
    print("different entering/exiting contractions: exact unit; common first-jet rank 4 -> 5 on adjoining it, Q and four primes")


def joint_bad_primes():
    target=[0,1,0]
    for z in (0,1,-5):
        joint=[[z,1,6],[z+1,1,6]]
        assert rank(joint)==2 and rank(joint+[target])==3
        for p in (2,3,5,7,11,13,17,19):
            assert rank(joint,p)==2
            assert (rank(joint+[target],p)==2)==(p in (2,3))
    # The augmented integer determinant has absolute value six, independent of z.
    print("aligned trial (z,1,6), shift 1: target e_2, unaugmented rank 2; augmented determinant ±6; only 2 and 3 repair")


if __name__=="__main__":
    calibration()
    collision_example()
    joint_bad_primes()
