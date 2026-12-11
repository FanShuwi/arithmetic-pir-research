"""Global integer erasure syndrome for actual masked projective-line queries."""
from itertools import product, combinations
from math import gcd

def rank(vectors, p):
    base = {}
    for vec in vectors:
        v = list(vec)
        for j in range(len(v)):
            a = v[j] % p
            if a == 0:
                continue
            if j not in base:
                base[j] = [(b * pow(a, -1, p)) % p for b in v]
                break
            v = [(b - a*c) % p for b, c in zip(v, base[j])]
    return len(base)

def small_primes(n):
    return [p for p in range(2, n) if all(p%j for j in range(2, p) if j*j<=p)]

def universal_rows(n, supports):
    t = max(map(len, supports))
    r = t + (len(supports)-1).bit_length()
    # Plain integer points 0,...,n-1 give a Vandermonde minor in every large characteristic.
    plain = [[j**h for j in range(n)] for h in range(t)]
    rows = [[0]*n for _ in range(r)]
    modulus = 1
    primes = small_primes(n)
    for p in primes:
        cols = []
        for j in range(n):
            partial = [[cols[k] for k in sorted(S) if k<j] for S in supports if j in S]
            digit_vec = []
            for width in range(1,r+1):
                bad_counts = [0]*p
                for group in partial:
                    proj = [v[:width] for v in group]
                    dim = rank(proj,p)
                    for c in range(p):
                        if rank(proj+[digit_vec+[c]],p) == dim:
                            bad_counts[c] += p**(len(group)-dim)
                digit_vec.append(min(range(p),key=bad_counts.__getitem__))
            assert min(bad_counts)==0
            cols.append(digit_vec)
        assert all(rank([cols[j] for j in S],p) == len(S) for S in supports)
        for a in range(r):
            for j in range(n):
                y = rows[a][j]
                rows[a][j] = y + modulus*((cols[j][a]-y)*pow(modulus,-1,p)%p)
        modulus *= p
    return plain+rows,primes

def det(M):
    if len(M)==1:
        return M[0][0]
    A = [list(row) for row in M]
    sign, prev = 1, 1
    for k in range(len(M)-1):
        pivot = next((j for j in range(k,len(M)) if A[j][k]),None)
        if pivot is None: return 0
        if k!=pivot:
            A[k], A[pivot] = A[pivot], A[k]
            sign = -sign
        d = A[k][k]
        for i in range(k+1,len(M)):
            for j in range(k+1,len(M)):
                w = d*A[i][j] - A[i][k]*A[k][j]
                assert w % prev==0
                A[i][j]=w//prev
        prev = d
    return sign*A[-1][-1]

def bezout(a,b):
    if b==0: return (abs(a),1 if a>=0 else -1,0)
    g,x,y = bezout(b,a%b)
    return g,y,x-(a//b)*y

def decoder(C, S, target, primes):
    # Solve v C[:,S] = unit_target using concrete integral minors.
    rows = [[r[j] for j in S] for r in C]
    k = len(S)
    candidates = [list(range(k))]
    for p in primes:
        if det(rows[:k]) % p:
            continue
        ids = []
        for j in range(len(rows)):
            if rank([rows[i] for i in ids+[j]],p) > len(ids):
                ids.append(j)
            if len(ids)==k: break
        assert len(ids)==k
        candidates.append(ids)
    g, v = 0,[0]*len(C)
    for ids in candidates:
        M = [rows[i] for i in ids]
        D = det(M)
        gg,a,b=bezout(g,D)
        v = [a*x for x in v]
        for j,i in enumerate(ids):
            sub = [[M[h][t] for t in range(k) if t!=target] for h in range(k) if h!=j]
            v[i] += b*(-1)**(j+target)*det(sub)
        g = gg
        if g==1:break
    assert g==1 and [sum(v[j]*rows[j][t] for j in range(len(C))) for t in range(k)] == [int(t==target) for t in range(k)]
    return v

def multiply(a,b,q):
    irr={2:3,4:7}[q]
    c=0
    while b:
        if b&1:c ^= a
        b >>= 1
        a <<= 1
        if a>=q:a ^= irr
    return c

def monomials(v,q):
    h=q.bit_length()-1
    words=list(product(range(3),repeat=h))
    ans=[]
    for w in words:
        t=1
        for k,j in enumerate(w):
            a=v[j]
            for _ in range(k):a=multiply(a,a,q)
            t=multiply(t,a,q)
        ans.append(t)
    return ans

def scalar(qvec,zfeatures,q):
    v=qvec[0]
    for a,b in zip(qvec[1:],zfeatures):
        v ^= multiply(a,b,q)&1
    return v

def exact(q):
    h=q.bit_length()-1
    pts=[v for v in product(range(q),repeat=3) if next((x for x in v if x),0)==1]
    n=len(pts)
    feat=[monomials(v,q) for v in pts]
    def incident(a,z):
        return (multiply(a[0],z[0],q)^multiply(a[1],z[1],q)^multiply(a[2],z[2],q))==0
    lines=[[j for j,v in enumerate(pts) if incident(a,v)] for a in pts]
    assert len(pts)==q*q+q+1
    assert all(len(s)==q+1 for s in lines)
    assert all(sum(i in S and j in S for S in lines)==1 for i,j in combinations(range(n),2))
    match={}
    def augment(x,seen):
        for a,S in enumerate(lines):
            if x not in S or a in seen:continue
            seen.add(a)
            if a not in match or augment(match[a],seen):
                match[a]=x
                return True
        return False
    for x in range(n): assert augment(x,set())
    C,prs=universal_rows(n,lines)
    bits=1+h*len(feat[0])
    seeds=list(range(1<<bits)) if q==2 else [0,1,3,17,1387,2222,104733,(1<<bits)-1]
    diff_checks=0
    data=[((j*11)%17)-8 for j in range(n)]
    for a,S in enumerate(lines):
        x=match[a]
        dec=decoder(C,S,S.index(x),prs)
        shift=1+sum(v<<(1+h*i) for i,v in enumerate(feat[a]))
        if q==2:
            assert {u^shift for u in seeds}==set(seeds)
        for u in seeds:
            def weights(seed):
                qv=[seed&1]+[(seed>>(1+i*h))%(1<<h) for i in range(len(feat[0]))]
                return [scalar(qv,z,q) for z in feat]
            right,left=weights(u),weights(u^shift)
            assert [r^l for r,l in zip(right,left)]==[int(j in S) for j in range(n)]
            def panel(w):return [sum(c*wz*d for c,wz,d in zip(row,w,data)) for row in C]
            ans=sum(t*(l-r) for t,l,r in zip(dec,panel(left),panel(right)))
            assert (left[x]-right[x])*ans==data[x]
            diff_checks+=1
    print(f"q={q}, N={n}, complete incident target-line matching; lengths {bits},{bits},{len(C)},{len(C)}; {diff_checks} whole-query/target tests; integral inverse for every target")
if __name__=='__main__':
    exact(2)
    exact(4)
