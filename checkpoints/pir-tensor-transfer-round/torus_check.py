"""Finite stress tests of TORUS.md with exact integers or fractions."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product


def bits(n):
    return product(range(2), repeat=n)


def dist(x):
    return min(x % 1, -x % 1)


def ceilfraclog(x):
    u, v = x.numerator, x.denominator
    L = max(0, u.bit_length() - v.bit_length())
    return L + ((v << L) < u)


def signed_adaptive():
    # X_i + sum(other bits) mod p first. In one group of outcomes, measure X_i mod 3.
    # Else stop. Nonconstant low-energy characters on stopping leaves have tiny
    # target separation. Use exact binomial counts modulo p, no floating trigonometry.
    p, m, g = 79, 50000, Q(7,8)
    h = (p-1).bit_length() + (3-1).bit_length()
    r = h + ceilfraclog(64/g)
    gamma = g/64
    assert r == 16
    counts = [1] + [0]*(p-1)
    for _ in range(m):
        counts = [z+w for z,w in zip(counts,counts[-1:]+counts[:-1])]
    assert sum(counts) == (1 << m)
    energy_ok = [a for a in range(p) if m*dist(Q(a,p))**2 <= r]
    assert energy_ok == [0,1,78]
    assert all(dist(Q(a,p)) < gamma for a in energy_ok)
    good = set(range(41))
    pp = []
    for u in range(3*p):
        row = Counter()
        for y,w in enumerate(counts):
            c = (u+y)%p
            row[c, u%3 if c in good else None] += w
        assert sum(row.values()) == 2**m
        pp.append(row)
    # First two inputs are real, others are virtual.
    leaves = set().union(*(set(row) for row in pp))
    valid = set()
    for c,t in leaves:
        if any(dist(Q(a,p)+Q(b,3)) >= gamma
               for a in energy_ok for b in (range(3) if t is not None else [0])):
            valid.add((c,t))
    assert valid == {z for z in leaves if z[0] in good}
    denom = 1 << (m+1)
    bias = sum(abs(pp[0][k]-pp[1][k]) for k in leaves)
    goodmass = sum(pp[0][k]+pp[1][k] for k in valid)
    assert 0 < bias-goodmass < g*denom/8
    assert 2*goodmass > denom
    print('adaptive tree m-1 =',m,'total leaves',len(leaves),'good',len(valid),
          'low-energy first weights',energy_ok)
    print('bad bias positive, binary order <=', (bias-goodmass).bit_length()-(m+1),
          'tested all',len(pp),'integer shifts')
    # The same test done on arbitrary binary partitions can cease to be a partition.
    def mass(t):
        return sum((y[0]+(1-2*y[0])*t
                    +sum(b+(1-2*b)*x for b,x in zip(y[1:],w)))%5 == 0
                   for y in bits(4) for w in bits(3))
    assert (mass(0),mass(1),mass(2)) == (8,8,32)
    print('p=5, aggregate binary-cell probabilities at 0,1,2', [mass(t)//8 for t in range(3)])


def pack(moduli, columns, gamma):
    n = len(columns)
    j = 1
    for m in moduli:
        j *= m
    j = (j-1).bit_length()
    T = ceilfraclog(256*j*n/gamma)
    w = j*(T+2)
    shift = []
    t = 0
    for m in moduli:
        d = (m-1).bit_length()+T
        shift.append((m,t,d))
        t += d
    assert w >= t
    z = [sum((((e<<d)//m)<<(w-s-d)) for e,(m,s,d) in zip(col,shift))
         for col in columns]
    def mult(c):
        return sum(e<<s for e,(_,s,_) in zip(c,shift))
    return z,mult,w,T,j


def multi():
    gamma = Q(1,64)
    moduli = [3,4,5,2]
    columns = [[(i*i+i+2*j+3*i*j+1)%m for j,m in enumerate(moduli)]
               for i in range(7)]
    z,mul,w,T,j = pack(moduli,columns,gamma)
    count = 0
    maxerr = Q(0)
    for c in product(*(range(m) for m in moduli)):
        phase = [sum(Q(u*d,m) for u,d,m in zip(c,col,moduli)) for col in columns]
        for x in bits(len(z)):
            raw = sum(d*f for d,f in zip(z,x))%(1<<w)
            err = dist(Q(raw*mul(c),1<<w)-sum(d*f for d,f in zip(phase,x)))
            assert err <= Q(3*j*len(z),1<<T)
            maxerr = max(maxerr,err)
            count += 1
    print('mixed factors',moduli,'checked',count,'selected sums, width',w,
          'max error positive and below gamma/64',0 < maxerr < gamma/64)
    assert 0 < maxerr < gamma/64


def protocol():
    # Exact toy PIR uses ordinary binary dot products and target-controlled probe
    # selection. Each endpoint has the same list, evaluated as one packed scalar.
    n = 6
    gamma = Q(1,64)
    moduli = [2,2,2]
    table = {}
    for u in bits(n):
        cols = [[u[i], (i % 3), int(i<3)] for i in range(n)]
        cols = [[a%2 for a in col] for col in cols]
        z,mul,w,_,_ = pack(moduli,cols,gamma)
        table[u] = z
    t = ceilfraclog(129*n/gamma)
    stride = (1<<(w+t))
    view = {}
    num = 0
    for i in range(n):
        c = mul([1,i%2,1])
        assert 0 <= c < 2**w
        for x in bits(n):
            pair = [Counter(), Counter()]
            for u,z in table.items():
                v = tuple(y ^ (k==i) for k,y in enumerate(u))
                rows = [[(z[j]<<t) + (j%3!=1) for j in range(n)],
                        [(table[v][j]<<t) + (j%3!=0) for j in range(n)]]
                for a,b in ((0,1),(1,0),(1,1)):
                    assert sum((a*x0+b*x1)%2 for x0,x1 in zip(*rows)) == 4
                left,right = [sum(d*f for d,f in zip(row,x))%stride for row in rows]
                pair[0][u,left] += 1
                pair[1][v,right] += 1
                theta = dist(Q(c*(left+right),stride))
                assert dist(theta-Q(x[i],2)) < gamma/16
                assert (theta > gamma/2) == x[i]
                num += 1
            assert pair == view.setdefault(x,pair)
    print('minimum nonzero initial weight 4, high-digit protocol',
          'width',w+t,'physical decodes',num,'both views checked on all',len(view),'databases')


if __name__ == '__main__':
    signed_adaptive()
    multi()
    protocol()
