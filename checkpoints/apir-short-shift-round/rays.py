"""Check the nine published bases and compile actual binary replies."""
from itertools import combinations,product
from collections import Counter
# Original equations (1)-(9), replacing -1 by the digit 2.
data="""
0001 0010 1100 1200
0001 0100 1010 1020
1212 1221 1100 0011
1212 1111 1020 0102
0010 0100 1001 1002
1221 1111 1002 0120
1121 1112 1200 0011
1121 2111 1010 0102
1112 2111 1001 0120
"""
def line(v):
 a = next((i for i in v if i), 0)
 return tuple(i*a%3 for i in v)
B=[[line(list(map(int,w)))for w in row.split()] for row in data.strip().splitlines()]
def dot(x,y):
 return sum(a*b for a,b in zip(x,y))%3
def add(x,y,c):
 return tuple((a+c*b)%3 for a,b in zip(x,y))
def plane(a,b):
 return frozenset([a,b,line(add(a,b,1)),line(add(a,b,-1))])

def setup():
    R = Counter(t for r in B for t in r)
    P = Counter(plane(a,b) for r in B for a,b in combinations(r,2))
    L = set().union(*P)
    assert all(dot(u,u) for u in R)
    assert not any(dot(a,b) for r in B for a,b in combinations(r,2))
    assert len(B)==9 and len(R)==18 and set(R.values())=={2}
    assert len(P)==54 and set(P.values())=={1} and len(L)==39
    print('bases rays planes all lines in planes',len(B),len(R),len(P),len(L))
    # A ray, two occurrences with different partners.
    assert all(v==1 for v in Counter(frozenset((a,b)) for r in B
                                    for a,b in combinations(r,2)).values())


# All computations in F4 = F2[w]/(w^2+w+1) use (1,w) as low/high bits.
M = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]
C = [0,1,3,2]
W = [1,2,3]


def times(seq):
    x = 1
    for a in seq:
        x = M[x][a]
    return x


def fft(a,inv):
    # Ordered lexicographically on F_3^d. 3^d equals 1 in F4.
    a = list(a)
    step = 1
    u,v = (3,2) if inv else (2,3)
    while step<len(a):
        for start in range(0,len(a),3*step):
            for i in range(start,start+step):
                x,y,z = a[i],a[i+step],a[i+2*step]
                a[i] = x^y^z
                a[i+step] = x^M[u][y]^M[v][z]
                a[i+2*step] = x^M[v][y]^M[u][z]
        step *= 3
    return a


def neg(v):
    return tuple(-a%3 for a in v)


def proj(u,s,b):
    row = [dot(s[j::b],u)*dot(u,u)%3 for j in range(b)]
    return tuple(a*t%3 for a in u for t in row)


def pair(v,w):
    return tuple((a+b)%3 for a,b in zip(v,w))


def run(b):
    from random import Random
    from hashlib import sha256
    rng = Random(1107+b)
    A = list(product(range(3),repeat=4*b))
    Q = 3**b
    N = len(A)
    D = set()
    F = set()
    plans = []
    for s in A:
        labels = {u:proj(u,s,b) for r in B for u in r}
        D.update(labels.values())
        entries = []
        for r in B:
            terms = [labels[u] for u in r]
            assert pair(pair(*terms[:2]),pair(*terms[2:]))==s
            for i,j in combinations(range(4),2):
                F.add(pair(terms[i],terms[j]))
            entries.append(terms)
        assert not any(c%2 for c in Counter(x for l in entries for x in l).values())
        plans.append(entries)
    F.update(D)
    assert len(D)==1+18*(Q-1)
    assert len(F)==1+39*(Q-1)+54*(Q-1)*(Q-3)
    print('b N projected products',b,N,9*N,'uploads',len(D),len(D),
          'downloads',len(F),1,'bits',2*len(D)+len(F)+1)
    groups = [[t for t in sorted(V) if t<neg(t)] for V in (D,F)]
    def unpack(y,which):
        dic = {A[0]:y[0]}
        for j,t in enumerate(groups[which]):
            a = y[2*j+1]+2*y[2*j+2]
            dic[t],dic[neg(t)] = a,C[a]
        return dic
    def pack(vals,which):
        res = [vals[A[0]]]
        assert res[0] in (0,1)
        for t in groups[which]:
            z = vals[t]
            assert C[z]==vals[neg(t)]
            res.extend([z&1,z>>1])
        return res
    def shift(x):
        return pack({t:W[dot(t,x)] for t in D},0)

    db = [rng.randrange(2) for _ in A]
    spec = fft(db,True)
    assert fft(spec,False)==db
    # Compile the common Fourier-weighted list of local products once.
    terms = [(h,labels) for h,bases in zip(spec,plans) if h for labels in bases]
    def raw(y):
        vals = {t:0 for t in F}
        Y = unpack(y,0)
        for h,T in terms:
            for mask in range(16):
                if mask.bit_count()>2:
                    continue
                w = h
                freq = A[0]
                for i,t in enumerate(T):
                    if mask>>i&1:
                        freq = pair(freq,t)
                    else:
                        w = M[w][Y[t]]
                vals[freq] ^= w
        return pack(vals,1)
    def endpoint(z):
        Z = unpack(z,0)
        val = 0
        for h,T in terms:
            val ^= M[h][times(Z[t] for t in T)]
        assert val in (0,1)
        return val
    def contract(x,answers):
        a = unpack(answers,1)
        h = 0
        for t,v in a.items():
            h ^= M[v][W[dot(t,x)]]
        assert h in (0,1)
        return h
    u = [rng.randrange(2) for _ in D]
    ans = raw(u)
    targets = list(range(N)) if b==1 else [0,97,2354,5218,N-1]
    for i in targets:
        v = [a^b for a,b in zip(u,shift(A[i]))]
        z,k = endpoint(v),contract(A[i],ans)
        assert z^k == db[i]
    print('target trials',len(targets),'last',i,'contractions',k,z,'record',db[i])
    print('queries',''.join(map(str,u)),''.join(map(str,v)))
    print('bits of raw response',len(ans),'sha256 of bit bytes',sha256(bytes(ans)).hexdigest())


def tensor():
    # Pair of labels identifies each of the 18^2 rank-one tensor projections.
    marks = {t:i for i,t in enumerate(sorted({t for b in B for t in b}))}
    V = [[marks[t] for t in b] for b in B]
    # XOR all incidence lists through size 3, also count one 4-set.
    parity = [set() for _ in range(4)]
    hits = count = 0
    witness = {18*i+j for i in V[0][:2] for j in V[0][:2]}
    for outer in V:
        for inner in product(V,repeat=4):
            leaves = sorted(18*i+j for i,row in zip(outer,inner) for j in row)
            count += 1
            hits += witness.issubset(leaves)
            for k in range(1,4):
                parity[k].symmetric_difference_update(combinations(leaves,k))
    assert count==9**5 and hits==81 and not any(parity)
    print('doubled tree bases',count,'odd marginals 1,2,3',*[len(x) for x in parity[1:]],
          'fixed four-leaf occurrences',hits)


if __name__=='__main__':
    setup()
    run(1)
    run(2)
    tensor()
