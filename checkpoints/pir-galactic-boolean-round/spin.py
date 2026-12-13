"""Binary rank and principal-minor checks for SPIN. Python 3.10+, stdlib."""
from itertools import combinations
from math import comb, log2
from functools import lru_cache


@lru_cache(None)
def B(n, k):
    return sum(comb(n, i) for i in range(min(n, k)+1))


def support(x):
    while x:
        a = x & -x
        yield a.bit_length()-1
        x ^= a


def rank(rows):
    lead = {}
    for x in rows:
        while x:
            j = x.bit_length()
            if j not in lead:
                lead[j] = x
                break
            x ^= lead[j]
    return len(lead)


def tab(A):
    return sum(1 << S for S in range(1 << len(A))
               if rank(A[j] & S for j in support(S)) == S.bit_count())


def symmetric(n):
    pairs = [(i, j) for i in range(n) for j in range(i, n)]
    for h in range(1 << len(pairs)):
        a = [0]*n
        for b in support(h):
            i, j = pairs[b]
            a[i] |= 1 << j
            a[j] |= 1 << i
        yield a


def act(f, i, down):
    j = 1 << i
    return sum(1 << (z ^ j) for z in support(f)
               if bool(z & j) == bool(down))


def check_identity(a, f):
    for i, row in enumerate(a):
        right = f if (row >> i) & 1 else 0
        for j in support(row):  # diagonal included, its square is itself
            right ^= act(f, j, False)
        assert act(f, i, True) == right


def translate(f, z):
    return sum(1 << (x ^ z) for x in support(f))


def submasks(x):
    h = x
    while True:
        yield h
        if not h:
            return
        h = (h-1) & x


@lru_cache(None)
def operators(n, k, ell):
    masks = []
    for indices in combinations(range(n), k):
        t = sum(1 << j for j in indices)
        outside = ((1 << n)-1) ^ t
        for a in submasks(t):
            for j in submasks(outside):
                if j.bit_count() <= ell:
                    inputs = sum(1 << x for x in range(1 << n)
                                 if x & t == a and x & j == j)
                    masks.append((inputs, t))
    assert len(masks) == comb(n,k)*(1 << k)*B(n-k,ell)
    return masks


def columns(f, n, k, ell):
    return [translate(f & keep, t) for keep, t in operators(n, k, ell)]


def check_balanced(n, k, ell):
    # Exact enumeration of the two intersection inequalities for small tests.
    mats = [columns(1 << x, n, k, ell) for x in range(1 << n)]
    for side in (0, 1):
        spaces = mats if side == 0 else [
            [sum(1 << j for j, mask in enumerate(cols) if mask >> i & 1)
             for i in range(1 << n)] for cols in mats]
        dim = 1 << n if side == 0 else len(mats[0])
        h = comb(n, k)
        assert all(rank(t) == h for t in spaces)
        count = 0
        def subspaces(pivots, j, acc):
            nonlocal count
            if j < len(pivots):
                p = pivots[j]
                free = sum(1 << i for i in range(p) if i not in pivots)
                for z in submasks(free):
                    subspaces(pivots, j+1, acc+[(1 << p) | z])
            else:
                count += 1
                overlap = sum(h + len(acc) - rank(t + acc) for t in spaces)
                assert overlap*dim <= len(spaces)*h*len(acc)
        for j in range(1 << dim):
            subspaces(list(support(j)), 0, [])
        print("intersection n,k,l", (n,k,ell), "ambient", dim,
              "subspaces", count, "row" if side else "column")


def finite():
    for n in (1,2,3,4,5):
        total = checks = 0
        pairs = [(k,l) for k in range(n+1) for l in range(n-k+1)
                 if k + 2*l < n] if n <= 4 else [(1,0),(2,0),(1,1)]
        for a in symmetric(n):
            f = tab(a)
            check_identity(a, f)
            for k,l in pairs:
                # Some nonzero pivots are deliberately moved off the origin.
                assert rank(columns(translate(f,total%(1<<n)),n,k,l)) <= B(n,k+2*l)
                checks += 1
            total += 1
        print("symmetric n", n, "tables", total, "rank checks", checks)
    # No symmetry: even a directed 3-cycle requires extra directions.
    a = [2,4,1]
    f = tab(a)
    r = rank(columns(f,3,1,0))
    assert r > B(3,1)
    print("oriented 3-cycle profile", f, "rank", r, "symmetric bound", B(3,1))
    for c in [(2,1,0),(3,1,0),(3,0,1)]:
        check_balanced(*c)


def rates():
    def H(x):
        return -x*log2(x)-(1-x)*log2(1-x)
    a, b = 0., 0.5
    for _ in range(70):
        t = (a+b)/2
        if H(t) < .5:
            a = t
        else:
            b = t
    z = (a+b)/2
    print("z0, k/n, l/n, exponent",
          [round(x,10) for x in (z,2*z*(1-z),z*z,1-H(2*z))])
    for n in (20,50,100,500,2000):
        k,l = int(2*z*(1-z)*n), int(z*z*n)
        h = comb(n,k)
        d = B(n,k+2*l)
        m = h*(1 << k)*B(n-k,l)
        # In (3) with perfect guarantees and equal parameters on both sides.
        num,den = (1 << n)*m,d*((1 << n)+m)
        lb = (num+den-1)//den
        assert (lb-1)*den < num <= lb*den
        print("n,k,l", (n,k,l), "log2 necessary common b*r", round(log2(lb),5))


if __name__ == "__main__":
    finite()
    rates()
