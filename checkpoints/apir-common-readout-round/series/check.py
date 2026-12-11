"""Actual compressed multiplicative masks, coefficient packets and orbit ranks."""
from collections import Counter
from itertools import product

def mul(a, b):
    n = len(a)
    return tuple(sum(a[i] * b[j-i] for i in range(j+1)) for j in range(n))

def unit(n):
    return (1,) + (0,)*(n-1)

def factor(n, d):
    base = list(unit(n))
    if d < n:
        base[d] = 1
    return tuple(base)

def inv(a):
    assert a[0] == 1
    result = [1]
    for j in range(1,len(a)):
        result.append(-sum(a[i]*result[j-i] for i in range(1,j+1)))
    return tuple(result)

def rank(rows, p):
    basis = {}
    for row in rows:
        v = [x % p for x in row]
        for j in sorted(basis):
            c = v[j]
            if c:
                v = [(x-c*y) % p for x,y in zip(v,basis[j])]
        lead = next((i for i,x in enumerate(v) if x),None)
        if lead is not None:
            d = pow(v[lead],-1,p)
            basis[lead] = [(d*x)%p for x in v]
    return len(basis)

def recover(a, b, left, right):
    k = len(left)
    full = left + right
    x = []
    for j, value in enumerate(full):
        mask = a if j<k else b
        x.append(value-sum(mask[j-i]*v for i,v in enumerate(x)))
    return tuple(x)

def audit(n):
    h = (n-1).bit_length()
    directions = [(1,)+tuple((i>>j)&1 for j in range(h)) for i in range(n)]
    generators = [factor(n,1)] + [factor(n,j+2) for j in range(h)]
    masks, states = [], []
    for bits in range(1<<n):
        q = tuple(sum(v[j] for i,v in enumerate(directions) if (bits>>i)&1) for j in range(1+h))
        val = unit(n)
        for coefficient, g in zip(q,generators):
            for _ in range(coefficient):
                val = mul(val,g)
        masks.append(q)
        states.append(val)
    iid = Counter(masks)
    k = (n+1)//2
    words = []
    for j in range(n):
        words.append(tuple(int(i==j) for i in range(n)))
    words.append(tuple((i+3)*(-1)**i for i in range(n)))
    for i in range(n):
        assert Counter(masks[b^(1<<i)] for b in range(1<<n)) == iid
        for bits, left in enumerate(states):
            right = states[bits ^ (1<<i)]
            for x in words:
                A,B = mul(left,x)[:k],mul(right,x)[k:]
                assert recover(left,right,A,B)==x
    # Coefficients of inv(G) in reverse order equal the top covector pulled
    # back by inv(G). Only honest masks with top bit zero enter this span.
    top_rows = [inv(states[b])[::-1] for b in range(1<<(n-1))]
    assert all(rank(top_rows,p)==n for p in (2,3,5,7,101))
    delta = unit(n)
    for j in range(n):
        assert delta[:j] == (0,)*j and delta[j] == (-1)**j
        if j+1<n:
            u = list(inv(states[1<<j]))
            u[0] -= 1
            delta = mul(delta,u)
    print(f"N={n}: all {n*(1<<n)} honest target/seed edges, {len(iid)} distinct joint-exponent query values; all {n+1} integer databases recovered on each edge; top-orbit rank {n} over 2,3,5,7,101; triangular pivots are integer units")

if __name__ == '__main__':
    for n in (3,5,7):
        audit(n)
