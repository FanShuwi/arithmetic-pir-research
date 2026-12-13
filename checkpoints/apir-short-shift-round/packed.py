"""Frobenius interpolation on several block slots. CPython, no third-party modules."""
from itertools import product
from random import Random
from hashlib import sha256

# GF(2^5), low bit first, polynomial T^5+T^2+1.
def field_mul(a,b):
    v = 0
    while b:
        if b & 1:
            v ^= a
        b >>= 1
        a <<= 1
        if a & 32:
            a ^= 37
    return v


Q = 32
L = 5
mul = [[field_mul(i,j) for j in range(Q)] for i in range(Q)]
inverse = [0] + [a.index(1) for a in mul[1:]]
powers = []
for v in range(Q):
    p = [1]
    for _ in range(31):
        p.append(mul[v][p[-1]])
    powers.append(p)
    assert p[31] == int(v != 0)

# Each byte lane contains one field element. A unit-database vector has Q lanes.
tables = [bytes(row + [0]*(256-Q)) for row in mul]


def scale(x,y,n):
    return int.from_bytes(y.to_bytes(n,'little').translate(tables[x]),'little')


def vec(values):
    return int.from_bytes(bytes(values),'little')


def slots(mask):
    return [1 << i for i in range(5) if mask >> i & 1]


def encode_v(v, positions):
    return [[1]+[powers[y][p] for y in v] for p in positions]


def tensor(row):
    w = bytes([1])
    for line in row:
        w = b''.join(w.translate(tables[i]) for i in line)
    return w


def jets(mask, codebook):
    ps = slots(mask)
    t = len(ps)-2
    for alpha,word in enumerate(codebook):
        row = encode_v(word,ps)
        # Coefficient of U^mask in 1+(U+alpha+z)^31.
        c = vec(powers[alpha^z][31-mask] for z in range(Q))
        yield tensor(row), c
        if t == 2:
            for i,j in product(range(len(ps)),range(1,L+1)):
                w = row.copy()
                w[i] = [int(k==j) for k in range(L+1)]
                yield tensor(w), 0
        else:
            assert t == 1


def interpolate(mask, codebook):
    ps = slots(mask)
    cols = (1+L)**len(ps)
    rank = 0
    basis = {}
    for row,rhs in jets(mask,codebook):
        x = vec(row)
        while x:
            i = (x.bit_length()-1)//8
            k = x >> (8*i)
            if i not in basis:
                basis[i] = (scale(inverse[k],x,i+1),scale(inverse[k],rhs,Q))
                break
            h,g = basis[i]
            x ^= scale(k,h,i+1)
            rhs ^= scale(k,g,Q)
        assert x, ('jet dependence',mask,rank)
        rank += 1
    solution = {}
    for i in sorted(basis):
        x,y = basis[i]
        w = x.to_bytes(i+1,'little')
        assert w[i] == 1
        for j,z in solution.items():
            if w[j]:
                y ^= scale(w[j],z,Q)
        if y:
            solution[i] = y
    # Verify independently by direct evaluation on all rows.
    for row,rhs in jets(mask,codebook):
        v = 0
        for i,g in solution.items():
            if row[i]:
                v ^= scale(row[i],g,Q)
        assert v == rhs
    print('mask',mask,'rows=rank',rank,'cols',cols,'used',len(solution))
    return [(tuple(i//((L+1)**j)%(L+1) for j in range(len(ps))),v)
            for i,v in solution.items()]


ALL = vec([1]*Q)
LOW = [k for k in range(Q) if k.bit_count()<=2]


def right(u,v,forms):
    # Right receives only u and v. Keep the U^31 term directly.
    z = ALL if u else 0
    for mask,poly in forms.items():
        row = encode_v(v,slots(mask))
        for k,p in enumerate(slots(mask)):
            row[k][0] = powers[u][p]
        for sig,c in poly:
            w = 1
            for j,r in enumerate(sig):
                w = mul[w][row[j][r]]
                if not w:
                    break
            if w:
                z ^= scale(w,c,Q)
    # Project to the low coordinate (fixes 1), pack the unit bits together.
    return sum((x&1)<<i for i,x in enumerate(z.to_bytes(Q,'little')))


def translate(u,beta,c):
    return tuple(y^mul[u][a] for y,a in zip(beta,c))


def left(alpha,beta,forms,codebook):
    # The variable w here runs over ALL dummy public labels.
    # No actual u or v is supplied to this algorithm.
    row = [right(w,translate(w,beta,codebook[alpha]),forms) ^ (1<<(w^alpha))
           for w in range(Q)]
    for p in slots(31):
        for k in range(Q):
            if k & p:
                row[k] ^= row[k^p]
    assert not any(row[k] for k in range(Q) if k not in LOW)
    return [row[k] for k in LOW]


def contract(reply,u):
    w=0
    for k,x in zip(LOW,reply):
        if k & u == k:
            w ^= x
    return w


def word(bits,database):
    z=0
    for i,x in enumerate(database):
        if bits >> i & 1:
            z ^= x
    return z


if __name__ == '__main__':
    rng=Random(160401)
    codebook=[tuple(rng.randrange(Q) for j in range(L)) for _ in range(Q)]
    digest=sha256(bytes(x for w in codebook for x in w)).hexdigest()
    print('centers',digest)
    forms = {mask:interpolate(mask,codebook) for mask in range(31)
             if mask.bit_count()>=3}
    data = [(sha256(str(i).encode()).digest()[0]&7) for i in range(Q)]
    checks = 0
    for alpha in range(Q):
        beta = tuple(rng.randrange(Q) for _ in range(L))
        sent = left(alpha,beta,forms,codebook)
        for x in range(Q):
            u = x ^ alpha
            v = translate(u,beta,codebook[alpha])
            assert (x^u,translate(u,v,codebook[x^u])) == (alpha,beta)
            r = right(u,v,forms)
            l = contract(sent,u)
            assert r ^ l == 1 << x
            checks += Q
            if alpha == 12 and x in (3,5,18):
                words=[word(c,data) for c in sent]
                a,b=contract(words,u),word(r,data)
                assert a^b == data[x]
                print('sample x,L,R,replyL,replyR,decL,value',x,
                      (alpha,)+beta,(u,)+v,''.join(map(str,words)),b,a,data[x])
    print('unit identities',checks,'full alpha, one beta each')
    U=5*(1+L); V=len(LOW)
    print('U,V_L,V_R',U,V,1,'binary total bits',2*U+V+1,
          'GF8 words',2*((U+2)//3)+V+1,'GF8 bits',6*((U+2)//3)+3*(V+1))
