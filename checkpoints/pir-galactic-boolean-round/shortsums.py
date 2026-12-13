"""Small finite checks of SHORT-SUMS and MISSING, with no algebra packages."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, log2

def entropy(vals):
    c = Counter(vals)
    return sum(n*log2(len(vals)/n) for n in c.values())/len(vals)

def hb(p):
    if not p or p == 1:
        return 0.0
    return -p*log2(p)-(1-p)*log2(1-p)

def average(vals, weights):
    return sum(a*b for a,b in zip(vals,weights))/sum(weights)

def bit(x,i):
    return (x>>i)&1

def data():
    n, N = 3, 8
    X = range(1<<N)
    tag = lambda x: bit(x,0)*bit(x,1)
    v = list(range(N))
    weights = [9,7]+[8]*6
    zeta = max(sum(abs(a-weights[i^d]) for i,a in enumerate(weights))
               for d in v)/(2*sum(weights))
    rows = {}
    for perturb in (False,True):
        def scalar(y,x):
            return bit(x,y)^tag(x)^(perturb and x == (1 << y))
        for y in v:
            code = {}
            correct = [0]*N
            # At y=0 send tag, X_0. Else send four pair sums plus tag (XOR).
            if y:
                keys = [i for i in v if i < (i^y)]
            for x in X:
                B = (tuple(bit(x,i)^bit(x,i^y)^tag(x) for i in keys)
                     if y else (tag(x),bit(x,0)))
                for i in v:
                    f = scalar(y^i,x)
                    r = B[keys.index(min(i,i^y))] if y else B[0]
                    out = B[1] if y == i == 0 else f^r
                    correct[i] += int(out == bit(x,i))
                    code[x,i] = bit(x,i)^f
            h = entropy([tuple(code[x,i] for i in v) for x in X])
            assert h <= 8+2*sum(hb(k/len(X)) for k in correct)+1e-9
            rows[y] = (h,1-sum(correct)/(N*len(X)))
        epsilon = average([rows[y][1] for y in v],weights)
        h = average([rows[y][0] for y in v],weights)
        assert (epsilon > 0)==perturb
        print("nonlinear", "changing errors" if perturb else "exact",
              "max width",4,"TV",zeta,"mean error",round(epsilon,9),
              "mean residual entropy",round(h,8))
        # Matrix entropy decomposition. All labels in a tuple can be correlated.
        T = [(i, (3*i+1)%N, i^((i+3)%N)) for i in range(4)]
        def table(y,I):
            off = y
            for z in I:
                off ^= z
            return [scalar(off,x)^c^(sum(bit(x,z) for z in I)%2)
                    for c in (0,1) for x in X]
        def H(cols):
            return entropy(list(zip(*cols))) if cols else 0.0
        for j in (2,3):
            L = 4
            t = next(i for i in range(L) if (i+1)**j >= L**(j-1))
            P = [I[:j-1] for I in T]
            V = [I[j-1] for I in T]
            diag, sample, orig, swapped, allcnt = ([] for _ in range(5))
            for y in v:
                A = [[table(y,p+(i,)) for i in V] for p in P]
                B = [table(y,p) for p in P]
                diag.append(H([A[i][i] for i in range(L)]))
                costs = []
                for K in product(range(L),repeat=t):
                    r = H([z for k in K for z in A[k]])
                    c1 = c2 = c3 = 0
                    for i in range(L):
                        a = [A[k][i] for k in K]
                        b = [B[k] for k in K]
                        c1 += H(a+[A[i][i]])-H(a)
                        c2 += H(b+[B[i]])-H(b)
                        c3 += H(b+[B[i]])/(t+1)
                    assert diag[-1] <= r+c1+1e-9
                    costs.append((r,c1,c2,c3))
                for l,vals in enumerate((sample,orig,swapped,allcnt)):
                    vals.append(sum(x[l] for x in costs)/len(costs))
            d,r,u,b,c = [average(x,weights) for x in
                           (diag,sample,orig,swapped,allcnt)]
            assert d <= r+u+1e-8
            assert abs(u-b) <= L*zeta+1e-8 and b<=c+1e-8
            print("j t",j,t,"diag rows residual switched bound",
                  [round(x,6) for x in (d,r,u,b,c)])

def rank(rows):
    piv = {}
    for x in rows:
        while x:
            j = x.bit_length()-1
            if j in piv:
                x ^= piv[j]
            else:
                piv[j] = x
                break
    return set(piv)

def group(x,y,q):
    return x^y if q == 0 else (x+y)%q

def relations(V,q,m):
    def v(I):
        y = 0
        for i in I:
            y = group(y,V[i],q)
        return y
    first = {}
    mat = []
    for I in combinations_with_replacement(range(len(V)),m):
        p = 0
        for i in I:
            p ^= 1 << i
        mat.append(p^first.setdefault(v(I),p))
    piv = rank(mat)
    J = sorted(set(range(len(V)))-piv)
    assert len({v(I) for I in combinations(J,m)}) == comb(len(J),m)
    return len(piv)

def sub(U):
    s = U
    while True:
        yield s
        if not s:
            return
        s = (s-1)&U

def cubes(c,n,q):
    N = 1 << n
    v = [0]*N
    for x in range(N):
        for y in sub(x):
            v[x] = group(v[x],c.get(y,0),q)
    for x in range(N):
        w = 0
        for y in sub(x):
            w = group(w,(-1 if q and (x^y).bit_count()%2 else 1)*v[y],q)
        assert w == c.get(x,0)
    K = Counter(x.bit_count() for x in c if c[x])
    for h in (1,2,3):
        m = 1 << (h-1)
        D = relations(v,q,m)
        peak = alpha = 0
        for H in range(N):
            if H.bit_count() != h:
                continue
            zero = 0
            for z in sub((N-1)^H):
                val = 0
                for u in sub(H):
                    val = group(val,(-1 if q and (H^u).bit_count()%2
                                      else 1)*v[z|u],q)
                zero += int(val == 0)
            peak = max(zero,peak)
            assert zero <= D
            if c.get(H,0):
                continue
            edges = [x^H for x in c if c[x] and H & x == H]
            a = max(z.bit_count() for z in sub((N-1)^H)
                    if not any(z & e == e for e in edges))
            assert 1 << a <= zero
            alpha = max(alpha,a)
        missing = comb(n,h)-K[h]
        for p in (Fraction(1,4), Fraction(1,2), Fraction(4,5)):
            # Check the stronger version using actual independent sets.
            a = sum(K[j]*comb(j,h)*p**(j-h) for j in range(h+1,n+1))
            assert missing*(p*(n-h)-alpha)<=a
            assert a <= sum(K[j] for j in range(h+1,n+1))/(1-p)**(h+1)
        print("q h",q or "xor",h,"D, most zeros, missing, alpha",
              D,peak,missing,alpha)

def large():
    # b=2^(a^2)-2, epsilon=zetas=0. L_m can be far too large
    # to write out. Use a certified upper bound on its binary logarithm.
    for a in (32,64,128,256,512):
        n = 1 << a
        h = (n//(16*a*a)).bit_length()-1
        m = 1 << (h-1)
        lam = m*(h+a*a+1)-1
        assert Fraction(n-h,4)-lam>Fraction(4,3)**(h+1)
        assert comb(n,h) >= 1 << int(a*a-3*a*log2(a)-8*a)
        print("a h",a,h,"lambda/n at most",round(lam/n,6),
              "log K at least",comb(n,h).bit_length()-1)

if __name__ == "__main__":
    data()
    c = {1:1,2:2,4:4,8:8,16:16,3:3,7:20,21:7,14:5,31:17}
    for q in (0,23):
        cubes(c,5,q)
    large()
