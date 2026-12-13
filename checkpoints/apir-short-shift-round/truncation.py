"""Verify raw truncation, a sharp construction, and a higher-degree two-column test."""
from itertools import product, combinations
from math import comb
from random import Random
from half import bits, interp, anftable, lift, offset, xor
from matrices import hermite


def projections():
    # Odd prime, four width-two rows. B=[1,2,1,0].
    p = 5
    cap = [1, 2, 1, 0]
    rng = Random(11536)
    count = 0
    for _ in range(40):
        y = tuple((rng.randrange(p), rng.randrange(p)) for _ in cap)
        for deg in product(range(5), repeat=len(cap)):
            js = [j for j in range(4) if 0 < deg[j] <= cap[j]]
            if not js and any(deg):
                continue
            for J in range(16):
                if js and not any(J>>i & 1 for i in js):
                    continue
                v = 1
                for i,t in enumerate(deg):
                    r = rng.randint(0,t)
                    a,b = y[i]
                    if not (J>>i & 1):
                        v *= (3-a)**r * (4-b)**(t-r)
                    else:
                        v *= sum(comb(r,l)*(-a)**(r-l)*a**l *
                                 comb(t-r,j)*(-b)**(t-r-j)*b**j
                                 for l in range(r+1) for j in range(t-r+1)
                                 if l+j<=cap[i])
                assert v % p == int(not any(deg))
                count += 1
    print('F5, four rows, term/projection checks', count)


def compile_terms(n,r,b):
    N = 1<<n
    phis = [t for t in range(N) if t.bit_count()<=b]
    index = {z:i for i,z in enumerate(phis)}
    out = []
    for u in range(N):
        if u.bit_count()<=r:
            continue
        s = bits(u)
        for y in range(N):
            if u&y:
                continue
            z = bits(y)
            h = sum(1<<i for i in z[:b])
            rows = z[b:]
            pol = interp(len(rows),len(s)-r-1) if rows else {()}
            wire = []
            for term in pol:
                assert len(term) <= len(s)
                mask = sum(1<<(n*(rows[term[j]-1] if j<len(term) and term[j] else c)+c)
                           for j,c in enumerate(s))
                wire.append(mask)
            out.append((index[h],1<<(u|y),wire))
    return phis,out


def example(n,r,b,num):
    assert n == 2*r+2+b
    N = 1<<n
    rng = Random(n)
    masks = (range(1<<(n*n)) if num is None else
             [rng.randrange(1<<(n*n)) for _ in range(num)])
    expected = [sum(1<<i for i in range(N) if x&i==i) for x in range(N)]
    vl = [i for i in range(N) if i.bit_count()<=r]
    phi,terms = compile_terms(n,r,b)
    tests = 0
    for mask in masks:
        y = sum((mask>>(i*n+i)&1)<<i for i in range(n))
        beta = mask ^ lift(n,y)
        answers = []
        for u in range(N):
            query = beta ^ offset(n,y,u)
            # At the right, only 'query' and the compiled program are inputs.
            rr = [0]*len(phi)
            for i,db,wire in terms:
                for w in wire:
                    if query&w == w:
                        rr[i] ^= db
            answers.append(xor(v for j,v in zip(phi,rr) if j&y==j))
        ll = anftable([expected[u^y]^answers[u] for u in range(N)],n)
        assert not any(ll[i] for i in range(N) if i not in vl)
        for x in range(N):
            u = x^y
            assert expected[x] == answers[u]^xor(ll[i] for i in vl if i&u==i)
            tests += N
    U=n*n
    V=len(vl)+len(phi)
    print('n,r,b',n,r,b,'seeds',len(masks),'basis checks',tests,
          'U,VL,VR',U,len(vl),len(phi),'bits e1,e3',2*U+V,2*U+3*V,
          'GF8 full words',2*((U+2)//3)+V)


def columns():
    # Hermite rectangle: fix the decoder coordinate y_0, t=(1,0), D=0.
    # Rows of the rectangle are the first seven coordinates of y.
    G = hermite()
    table = []
    for y in range(128):
        w = sum(((y>>i)&1)<<(2*i) for i in range(7))
        table.append(xor(int(w&e==e) for e,a,b in G if a==1 and b==0))
    terms = [i for i,c in enumerate(anftable(table,7)) if c]
    assert terms == [126]
    print('7 x 2 Hermite; pullback of first decoder coordinate at t=01',
          'support',terms,'degree',max(t.bit_count() for t in terms))


if __name__ == '__main__':
    projections()
    example(3,0,1,None)
    example(5,1,1,48)
    example(8,2,2,8)
    columns()
