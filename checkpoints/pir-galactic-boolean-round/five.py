"""Exact tests for MINORS and SPLIT. Python 3.10+, standard library only."""
from itertools import combinations
from math import comb

def bit(i):
    return 1 << i

def ones(x):
    while x:
        a = x & -x
        yield a.bit_length()-1
        x ^= a

def masks(n,k):
    for I in combinations(range(n),k):
        yield sum(map(bit,I))

def rank(rows):
    pivots = {}
    for a in rows:
        while a and a.bit_length() in pivots:
            a ^= pivots[a.bit_length()]
        if a:
            pivots[a.bit_length()] = a
    return len(pivots)

def subrank(c,I,J):
    return rank(c[i] & J for i in ones(I))

def select():
    # Binary 16 by 16 example, row masks with the first column low.
    C = [37904,29024,9352,20103,48074,58129,5919,58910,
         59024,8438,41593,30456,34470,21261,3644,15635]
    n = len(C)
    all_bits = bit(n)-1
    ranks = [subrank(C,x,x^all_bits) for x in range(1<<n)]
    bysize = [min(ranks[x] for x in masks(n,k)) for k in range(n+1)]
    print("minimum directed cut ranks by size",bysize)
    assert min(bysize[k] for k in range(n+1) if n<=3*k<=2*n)>=5
    small = [x for x in range(1<<n) if 3*x.bit_count()<n]
    T = 0
    for _ in range(5):
        U = V = 0
        for x in small:
            hit = (x&T).bit_count()
            assert hit<=min(ranks[x],ranks[all_bits^x])
            if ranks[x]==hit:
                U |= x
            if ranks[all_bits^x]==hit:
                V |= x
        assert 3*max(U.bit_count(),V.bit_count()) < n
        T |= bit(next(ones(all_bits^(U|V))))
    print("retained coordinates",list(ones(T)))
    assert all((T&x).bit_count()<=min(ranks[x],ranks[all_bits^x]) for x in small)
    S = all_bits^T
    # Check (4) for all choices and, independently, exhibit a nonzero
    # monomial in each mixed minor before dividing by det(C[S,S]+Z).
    subs = lambda m:[x for k in range(m.bit_count()+1)
                     for x in [sum(map(bit,L)) for L in combinations(ones(m),k)]]
    W,B = subs(T),subs(S)
    cases = direct = checked = 0
    sizes = [0]*len(W)
    for I in W:
        for J in W:
            k = I.bit_count()
            if J.bit_count()!=k:
                continue
            cases += 1
            for A in B:
                assert subrank(C,I|A,J|(S^A))>=k
                checked += 1
            for A in B:
                if subrank(C,I|A,J|A)==k+A.bit_count():
                    sizes[A.bit_count()] += 1
                    direct += not A
                    break
            else:
                raise AssertionError("identically vanishing mixed minor")
    assert cases==comb(10,5) and direct<cases
    print("Rado inequalities",checked,"minors including empty",cases,
          "nonzero before elimination",direct)
    print("smallest outside set used to witness each minor",sizes[:1+S.bit_count()])

def det(A,I,J,p):
    M = [[A[i][j] for j in J] for i in I]
    d = 1
    for i in range(len(M)):
        k = next((j for j in range(i,len(M)) if M[j][i]),None)
        if k is None:
            return 0
        if k!=i:
            M[k],M[i]=M[i],M[k]
            d = -d
        d = d*M[i][i]%p
        for j in range(i+1,len(M)):
            b = M[j][i]*pow(M[i][i],-1,p)%p
            M[j]=[(x-b*y)%p for x,y in zip(M[j],M[i])]
    return d

def principal():
    p = 1009
    V = range(5)
    # Swapping just pair 12 preserves all 3-minors, since the
    # ratios P[1,k]/P[k,1] and P[2,k]/P[k,2] agree for k=3,4.
    P = [[1,1,1,1,1],[1,445,494,742,101],[1,550,867,158,182],
         [1,849,722,231,995],[1,1000,773,531,186]]
    for k in range(1,6):
        assert all(det(P,I,J,p) for I in combinations(V,k) for J in combinations(V,k))
    pairs = list(combinations(range(1,5),2))
    assert all(P[i][j]!=P[j][i] for i,j in pairs)
    count = [0]*6
    for x in range(1<<len(pairs)):
        Q = [row[:] for row in P]
        for a in ones(x):
            i,j = pairs[a]
            Q[i][j],Q[j][i]=Q[j][i],Q[i][j]
        for k in range(6):
            if not all(det(P,I,I,p)==det(Q,I,I,p) for I in combinations(V,k)):
                break
            count[k]+=1
    assert count[3]>2 and count[4:]==[2,2]
    print("F_1009 normalized candidates after orders 0..5",count)

def cross():
    h = 5
    M = (1<<h)-1
    C = [M<<h]*h+[1<<i for i in range(h)]
    p,q = subrank(C,M,M<<h),subrank(C,M<<h,M)
    table = []
    for x in range(M+1):
        row = 0
        for y in range(M+1):
            z = x|(y<<h)
            if subrank(C,z,z)==z.bit_count():
                row |= bit(y)
        table.append(row)
    r = rank(table)
    print("directed ranks",p,q,"flattening rank",r,"bound",comb(h+p,p))
    assert p==1 and q==5 and r==comb(h+p,p)

def constants():
    L,N = 1<<21,1<<36
    assert 32*(100*comb(32,16))**2>(79*4**16)**2
    assert 79**2*L>(100*1144)**2
    assert 64*(2*L+12)**4<=24*3**4*L**4
    # ln 2 > 2/3 by the midpoint rule for 1/x.
    assert 312+16*3//2==336 and (1144-40)//2-336==216
    assert 216*10000 > L
    assert 4*L**2<400*N
    print("SPLIT constants",L,N,"verified")

if __name__=="__main__":
    select()
    principal()
    cross()
    constants()
