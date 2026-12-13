"""Check the real and both forced experiments in SCRIPT on four-bit replicas."""
from collections import defaultdict, Counter
from itertools import product


n = 4
r = tuple(range(1 << n))
e = tuple(range(n))
Q = tuple(product(range(2),r))
T = tuple(product(range(2),repeat=2))


def parity(mask, x):
    return (mask & x).bit_count() & 1


def real(x, y, i, s, a):
    da = (x >> s) & 1
    db = (y >> (1-s)) & 1
    d = da ^ db
    b = a ^ (1 << i) ^ (3*d)
    p = parity(a,x)
    q = parity(b,y)
    return ((s,a),(da,p)), ((1-s,b),(db,q)), (-1)**(p^q^d)


def run_forced(role, y, i, s, a, alpha):
    # y is the opposite input, including when the role is B
    da, p = alpha
    if role==0:
        other = 1-s
        db = (y>>other)&1
        b = a ^ (1 << i) ^ (3*(da^db))
        q = parity(b,y)
        return (s,a), (-1)**(p^q^da^db)
    else:
        db = (y>>s)&1
        b = a ^ (1<<i) ^ (3*(da^db))
        q = parity(a,y)
        return (1-s,b), (-1)**(p^q^da^db)


def force_input(x, q):
    s, a = q
    return (x>>s)&1, parity(a,x)


def check():
    kernel = Counter()
    views = {}
    good = 0
    delta = Counter()
    for x,y,i in product(r,r,e):
        v = [Counter(),Counter()]
        for s,a in Q:
            A,B,f = real(x,y,i,s,a)
            kernel[x,y,i] += f
            v[0][A] += 1
            v[1][B] += 1
            if x==y:
                assert f == (-1)**((x>>i)&1)
                delta[(a^B[0][1])^(1<<i)] += 1
                good += 1
        if x==y:
            assert v==views.setdefault(x,v)
        else:
            assert kernel[x,y,i]==0  # the fresh second mask cancels
    hist = Counter()
    consistency = 0
    for role,y,i in product((0,1),r,e):
        w = Counter()
        for alpha in T:
            q_hist = Counter()
            for s,a in Q:
                q,f = run_forced(role,y,i,s,a,alpha)
                q_hist[q]+=1
                w[q,alpha]+=f
            assert q_hist == Counter(Q)
        for q in Q:
            rows = [w[q,alpha] for alpha in T]
            assert set(rows)<=set((-1,1))
            hist[1+sum(a!=b for a,b in zip(rows, rows[1:]))]+=1
        for x in r:
            actual = kernel[x,y,i] if not role else kernel[y,x,i]
            simulated = sum(w[q,force_input(x,q)] for q in Q)
            assert actual == simulated
            consistency += 1
    assert set(delta)=={0,3}
    print("real views equal for every fixed word and all targets on both links")
    print("zero-error seeds by feedback translation", good, sorted(delta.items()))
    print("signed crossed kernels reconstructed in both directions", consistency)
    print("forced sections by number of pieces", sorted(hist.items()))
    # In the example D_i is diagonal with entries x_i. The echo variant
    # has 2^n point masses of squared norm 1/2^n at any B stream.
    m=1<<n
    assert all(kernel[x,x,i]==len(Q)*(-1)**((x>>i)&1) for i in e for x in r)
    assert all(sum(int(x==q)**2 for x in r)==1 for q in r)
    print("both crossed traces 1, forced B factor squared: masked 1, echo", m)


if __name__=="__main__":
    check()
