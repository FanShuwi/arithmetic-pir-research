"""F_2 expansion of the rectangular identities and full split-query PIR."""
from collections import defaultdict
from itertools import product
from pathlib import Path
from random import Random
from hashlib import sha256

HERE = Path(__file__).resolve().parent


def bits(x):
    while x:
        r = x & -x
        yield r.bit_length()-1
        x ^= r


def toggle(T,x):
    if x in T:
        T.remove(x)
    else:
        T.add(x)


def orbit(p,q):
    if (p,q) == (5,4):
        for r,s in product(range(5),range(3)):
            yield [(i+r)%5 for i in range(5)], [(j+s)%3 for j in range(3)] + [3]
    else:
        assert (p,q) == (6,3)
        for r,s,t in product(range(3),repeat=3):
            yield [(i+r)%3 for i in range(3)] + [3+(i+s)%3 for i in range(3)], [(j+t)%3 for j in range(3)]


def load(p,q):
    # Polynomial term (E,A,B) = matrix^E a^A b^B. Row-major E, low index first.
    ans = set()
    rows = (HERE / f'matrix{p}{q}.txt').read_text().splitlines()
    for line in rows:
        e,a,b = map(int,line.split())
        assert 0 <= e < 1 << (p*q) and 0 <= a < 1 << p and 0 <= b < 1 << q
        for r,c in orbit(p,q):
            ee = sum(1 << (q*r[t//q]+c[t%q]) for t in bits(e))
            aa = sum(1 << r[i] for i in bits(a))
            bb = sum(1 << c[j] for j in bits(b))
            toggle(ans,(ee,aa,bb))
    print("orbit representatives",len(rows),"seed terms",len(ans))
    return ans


def translate(T,q):
    # Direct formal substitution, independently of the search reduction.
    out = set()
    for E,A,B in T:
        cur = {(0,A,B)}
        for t in bits(E):
            i,j = divmod(t,q)
            new = set()
            for e,a,b in cur:
                toggle(new,(e | 1<<t,a,b))
                toggle(new,(e,a | 1<<i,b | 1<<j))
            cur = new
        out.symmetric_difference_update(cur)
    return out


def hermite():
    # GF(4), root w of w^2+w+1, then project onto the constant coordinate.
    T = set()
    for i in range(7):
        for v in product(range(2),repeat=6):
            if sum(v)%3 != 1:    # w^0,w^2 project to one and w^1 to zero
                cols = iter(v)
                e = sum(1 << (2*j+next(cols)) for j in range(7) if j != i)
                toggle(T,(e,1<<i,0))
    return T


def check(p,q):
    goal = {(0,(1<<p)-1,(1<<q)-1)}
    if (p,q) == (7,2):
        G = hermite()
        F = translate(G,q) ^ goal
    else:
        M = load(p,q)
        F = {v for v in translate(M,q) if v[2].bit_count() <= 1}
        G = translate(F,q) ^ goal
    assert all(b.bit_count() <= 1 for e,a,b in F)
    assert all(a.bit_count() <= 1 for e,a,b in G)
    assert translate(G,q) ^ F == goal
    assert translate(F,q) ^ G == goal
    print("rectangle",p,q,"F,G ANF terms",len(F),len(G),
          "matrix degrees",max(e.bit_count() for e,a,b in F),max(e.bit_count() for e,a,b in G))
    return F,G


N = 1 << 9
KEYS = [(i,j) for i,j in product(range(9),repeat=2) if i != j]
ADDR = {ij:9+k for k,ij in enumerate(KEYS)}
U = 9+len(KEYS)
WORDS = 10
ONES = U             # a local address for a constant 1
ZERO = U+1           # a local address for a constant 0


def batch(p,q,table,left,swapped,pairs):
    # Many choices of (P,Q) run in parallel in the bits of one Python integer.
    # 'left' here refers to the row role of this *rectangle*.
    links = defaultdict(lambda:defaultdict(int))
    labels = []
    for pos,(aa,bb,mask) in enumerate(pairs):
        u,v = (aa,bb) if left else (bb,aa)
        labels.append([(mask,j+1) for j in v]+[(mask,0)]*(1+(q if left else p)-len(v)))
        for i in range(p if left else q):
            links[i][u[i] if i<len(u) else ONES] |= 1<<pos
        for i,j in product(range(p),range(q)):
            if i < len(aa) and j < len(bb):
                edge = (bb[j],aa[i]) if swapped else (aa[i],bb[j])
                key = ADDR[edge]
            elif left:
                key = aa[i] if i < len(aa) else ZERO
            else:
                key = bb[j] if i >= len(aa) and j < len(bb) else ONES if i >= len(aa) else ZERO
            links[(p if left else q)+q*i+j][key] |= 1<<pos
    reads = [[] for _ in range((q if left else p)+1)]
    for e,a,b in sorted(table):
        code,hidden = (a,b) if left else (b,a)
        assert hidden.bit_count() <= 1
        j = hidden.bit_length()-1
        reads[j].append(tuple(bits(code | (e << (p if left else q)))))
    return [(i,list(t.items())) for i,t in links.items()],reads,labels


def compile_programs(tables):
    groups = defaultdict(list)
    simple = [[],[]]
    for u in range(N):
        v = N-1-u
        while True:
            aa,bb = list(bits(u)),list(bits(v))
            swap = len(aa)<len(bb)
            if swap:
                aa,bb=bb,aa
            if len(bb)<=1:
                simple[swap].append((v if swap else u,(bb[0]+1) if bb else 0, u|v))
            else:
                p = max(5,len(aa))
                assert p <= 7 and len(bb) <= 9-p
                groups[p,swap].append((aa,bb,u|v))
            if v==0:
                break
            v = (v-1) & (N-1-u)
    assert sum(map(len,groups.values())) + sum(map(len,simple)) == 3**9
    progs = [[],[]]
    for (p,swap),pairs in groups.items():
        for j in range(2):
            progs[j^swap].append(batch(p,9-p,tables[p][j],j==0,swap,pairs))
    return [(simple[i],progs[i]) for i in range(2)]


def local(query,program):
    # Outputs for *every* unit database, one packed integer per word.
    simple,batches = program
    assert query.bit_length()<=U
    data = query | (1<<ONES)
    out = [0]*WORDS
    for m,j,d in simple:
        if query & m == m:
            out[j] ^= 1<<d
    for links,reads,labels in batches:
        cells = {}
        for i,ls in links:
            cells[i] = sum(t for c,t in ls if (data>>c)&1)
        full = (1<<len(labels))-1
        for j,prog in enumerate(reads):
            res = 0
            for entry in prog:
                t = full
                for i in entry:
                    t &= cells[i]
                    if t == 0:
                        break
                res ^= t
            bs = res.to_bytes((len(labels)+7)//8,'little')
            for i,byte in enumerate(bs):
                while byte:
                    bit = byte&-byte
                    d,c = labels[8*i+bit.bit_length()-1][j]
                    out[c] ^= 1<<d
                    byte ^= bit
    # From monomial coefficients to the N simultaneous unit columns.
    for j,mask in enumerate(out):
        v=mask
        for i in range(9):
            v ^= (v & HIGH[i])>>(1<<i)
        out[j]=v
    return out


HIGH = [sum(1<<j for j in range(N) if j>>i&1) for i in range(9)]


def recover(a,b,L,R):
    z = L[0]^R[0]
    for j in bits(b):
        z ^= L[j+1]
    for i in bits(a):
        z ^= R[i+1]
    return z


def send(x,l):
    a=l&(N-1)
    b=a^x
    tweak=sum(((((a>>i)&(b>>j))&1)<<ADDR[i,j]) for i,j in KEYS)
    return l ^ x ^ tweak


def testall(tables):
    pr = compile_programs(tables)
    rng = Random(9027923)
    diff = 0
    print("N",N,"U,V",U,WORDS,"bit total",2*(U+WORDS))
    for x in range(N):
        l = rng.getrandbits(U)
        r = send(x,l)
        # Inversion uses the orientation of the matrix, which is not symmetric.
        a,b = l&(N-1),r&(N-1)
        assert a^b == x
        assert r^x^sum((1<<k) for (i,j),k in ADDR.items() if a>>i&1 and b>>j&1) == l
        L,R = local(l,pr[0]),local(r,pr[1])
        assert recover(a,b,L,R) == 1<<x
        diff += int(recover(0,0,L,R) != 1<<x)
        if x==331:
            print("record",x,"left,right queries hex",format(l,'021x'),format(r,'021x'))
            data=[sha256(str(v).encode()).digest()[0] & 7 for v in range(N)]
            def to_wire(symbols):
                out=[]
                for ch in symbols:
                    w=0
                    for k in bits(ch):
                        w ^= data[k]
                    out.append(w)
                return out
            ll,rr = to_wire(L),to_wire(R)
            got=recover(a,b,ll,rr)
            assert got == data[x]
            print("GF(8) replies",''.join(map(str,ll)),''.join(map(str,rr)),
                  "decoded",got,"words",2*(U//3+WORDS),"bits",2*(U+3*WORDS))
    print("all targets",N,"sampled edges",N,"unit columns",N*N,"wrong if constants only",diff)
    assert diff>0


if __name__ == '__main__':
    testall({p:check(p,9-p) for p in range(5,8)})
    print('PASS')
