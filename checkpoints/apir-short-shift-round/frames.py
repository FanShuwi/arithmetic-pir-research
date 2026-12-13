"""Dense translated subspaces, a witness of size five and exact random hash counts."""
from itertools import product
from collections import Counter
from fractions import Fraction
from hashlib import sha256


def dot(coeff, rows):
    v = 0
    for j,x in enumerate(rows):
        if coeff >> j & 1:
            v ^= x
    return v


def move(mask, s, N):
    return sum((mask>>j & 1) << (s^j) for j in range(N))


def cases():
    n = 3
    N = 1<<n
    U, W = [121,144], [169,209,23]
    pi = [7,5,3,0,1,4,6,2]
    assert sorted(pi) == list(range(N))
    E = {}
    for s,t in product(range(N),repeat=2):
        for a,b in product(range(1<<len(U)), range(1<<len(W))):
            if dot(a,U)^move(dot(b,W),s^t,N) == 1<<s:
                E[s,t] = a,b
    assert all((s,t) in E for s,t in enumerate(pi))
    print("translated spaces",U,W,"edges",len(E),"selected",[(s,t,*E[s,t]) for s,t in enumerate(pi)])
    X = [sha256(str(x).encode()).digest()[0]&7 for x in range(N)]
    for x in range(N):
        left,right = [],[]
        for s,t in enumerate(pi):
            i,j = x^s,x^t
            left.append(i)
            right.append(j)
            a,b = E[s,t]
            R = [move(y,i,N) for y in U]
            S = [move(y,j,N) for y in W]
            assert dot(a,R)^dot(b,S) == 1<<x
            u = [dot(row,X) for row in R]
            v = [dot(row,X) for row in S]
            assert dot(a,u)^dot(b,v) == X[x]
            if x==5 and s==1:
                print("GF8",X,"target",x,"queries",i,j,"replies",u,v,"decoded",dot(a,u),dot(b,v),X[x])
        assert sorted(left)==sorted(right)==list(range(N))
    print("unit checks",N**3,"TV=0,0 error=0; bits binary=11 GF8=21")
    return U,W,pi


def hashes(U,W,pi):
    n = 3
    N = 1 << n
    d = len(U)+len(W)
    col = Counter(s^t for s,t in enumerate(pi))
    assert max(col.values())<=d
    same = sum(w*(w-1) for w in col.values())
    for k in range(1,5):
        H = 1 << k
        collisions = 0
        total = 0
        for bases in product(range(H), repeat=n):
            h = [dot(x,bases) for x in range(N)]
            def push(f):
                return dot(f,[1<<i for i in h])
            L = [push(y) for y in U]
            R = [push(y) for y in W]
            counts = Counter((h[s],h[t]) for s,t in enumerate(pi))
            delta = Counter()
            for (a,b),c in counts.items():
                delta[a^b]+=1
                # All projected certificates still hold, including zero hashes.
                assert any(1<<a == dot(u,L)^move(dot(v,R),a^b,H)
                           for u,v in product(range(1<<len(L)),range(1<<len(R))))
            assert max(delta.values()) <= d
            cc = sum(c*c for c in counts.values())
            assert N**2 <= d*H*cc
            collisions += cc
            total += 1
        mean = Fraction(collisions,total)
        assert mean == N + Fraction(same,H) + Fraction(N*(N-1)-same,H*H)
        print("hash size",H,"maps",total,"mean ordered collisions",mean)
    for d in range(1,10000):
        H = 1 << (2*d-1).bit_length()
        assert 2*d <= H < 4*d
        assert 3*(H**2 + (d-1)*H - d) <= 20*d*(H-d)


def change():
    # All invertible 3-bit affine transitions, all targets. Check the
    # disagreement kernel against a brute-force degree computation.
    n = 3
    N = 1<<n
    count = Counter()
    for cols in product(range(N), repeat=n):
        v = [dot(i,cols) for i in range(N)]
        if sorted(v)!=list(range(N)):
            continue
        err = [x^v[x] for x in range(N)]
        rank = len(set(err)).bit_length()-1
        for c in range(N):
            for x in range(N):
                h = [int(y^v[y]^c == x^v[x]^c) for y in range(N)]
                assert h[x]
                # Reduce a dense nontrivial representation to an ordinary shift.
                w = 0b10100101
                u = (1 << x) ^ sum((w >> (z^c) & 1)<<y for y,z in enumerate(v))
                mask = sum(h[z]<<z for z in range(N))
                d = x^v[x]^c
                assert ((u&mask)^move(w&move(mask,d,N),d,N)) == 1<<x
                for i in range(n):
                    for a in range(N):
                        if a>>i & 1:
                            h[a] ^= h[a^(1<<i)]
                assert max(i.bit_count() for i,j in enumerate(h) if j)==rank
                count[rank]+=1
    print("transition counts by rank",dict(sorted(count.items())))


def affine_lists():
    # n=8, m=4. Independent polynomial basis for GF256 (AES polynomial).
    n = 8
    N = 1<<n
    M = N-1
    def mul(x,y):
        out = 0
        while y:
            if y & 1:
                out ^= x
            x <<= 1
            if x >= N:
                x ^= 0x11b
            y >>= 1
        return out
    A = []
    for x in range(N):
        t = [1]
        for i in range(M):
            t.append(mul(t[-1],x))
        assert t[-1]==int(x!=0)
        A.append(t)
    w = next(i for i in range(2,N) if A[i][3]==1)
    from five import dist
    def masks(t):
        # The full binary-coordinate span. Extract actual independent rows.
        rows = {}
        klist = [k for k in range(N) if dist(k,n//2)<=t]
        for k in klist:
            for j in range(n):
                h = sum((A[x][k]>>j&1)<<x for x in range(N))
                while h:
                    i = h.bit_length()-1
                    if i in rows:
                        h ^= rows[i]
                    else:
                        rows[i] = h
                        break
        assert len(rows)==len(klist)
        return list(rows.values())
    u = masks(2)
    v = masks(1)
    def contains(rows,target):
        basis = {}
        for z in rows:
            while z:
                i = z.bit_length()
                if i not in basis:
                    basis[i] = z
                    break
                z ^= basis[i]
        while target:
            i = target.bit_length()
            if i not in basis:
                return False
            target ^= basis[i]
        return True
    p = [mul(s,w) for s in range(N)]
    assert sorted(p)==list(range(N))
    for s,t in enumerate(p):
        assert contains(u+[move(row,s^t,N) for row in v],1<<s)
    print("affine N",N,"omega",w,"V",len(u),len(v),"U",n,"binary",2*n+len(u)+len(v),
          "GF8 raw",2*n+3*(len(u)+len(v)),"whole words",2*((n+2)//3)+len(u)+len(v))


if __name__=="__main__":
    hashes(*cases())
    change()
    affine_lists()
