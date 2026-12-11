"""Exact independent birthday, BCH, and public v0.1.5 numerical checks."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt, prod


def push(joint, left_map, right_map):
    out = Counter()
    for (q, r), mass in joint.items():
        out[left_map(q), right_map(r)] += mass
    return out


def marginals(joint):
    left, right = Counter(), Counter()
    for (q, r), prob in joint.items():
        left[q] += prob
        right[r] += prob
    return left, right


def diagonal(joint):
    left, right = marginals(joint)
    return sum(v*v / (left[q]*right[r]) for (q, r), v in joint.items())


def dot_law(i):
    # Two-bit dot-product queries plus a biased tag; (q,tag) has 8 names per role.
    # All endpoint distributions below are measured on the exact sixteen fair seeds.
    joint = Counter()
    for mask, tag in product(range(4), repeat=2):
        other = mask ^ (1 << i)
        rename = ((mask >> i) & 1) ^ (mask&1) ^ i
        joint[(mask, tag != 0), (other, (tag ^ rename) != 0)] += F(1,16)
    return joint


def birthday():
    laws = [dot_law(i) for i in range(2)]
    assert marginals(laws[0]) == marginals(laws[1])
    for i, joint in enumerate(laws):
        mu, nu = marginals(joint)
        lookup = {(q,r): joint[q,r]/(mu[q]*nu[r]) for q,r in product(mu,nu)}
        D = diagonal(joint)
        for q in mu:
            assert sum(nu[r]*lookup[q,r] for r in nu) == 1
        for r in nu:
            assert sum(mu[q]*lookup[q,r] for q in mu) == 1
        hit, moment = F(0), F(0)
        for q1,q2,r1,r2 in product(mu,mu,nu,nu):
            prob = mu[q1]*mu[q2]*nu[r1]*nu[r2]
            average = sum(lookup[q,r] for q,r in product((q1,q2),(r1,r2)))/4
            hit += prob * bool(average)
            moment += prob*average**2
        assert moment == 1+(D-1)/4 and hit >= 1/moment
        # Projection to the underlying genuine dot-product queries.
        coarse = push(joint, lambda q:q[0], lambda r:r[0])
        m0,n0 = marginals(coarse)
        assert diagonal(coarse) == 4
        delta = F(0)
        for q,r in product(mu,nu):
            coarse_score = coarse[q[0],r[0]] / (m0[q[0]]*n0[r[0]])
            delta += mu[q]*nu[r]*(lookup[q,r]-coarse_score)**2
        assert D-diagonal(coarse)==delta
        guarded = Counter()
        for (q,r), mass in joint.items():
            for tag in range(16):
                guarded[(q,tag),(r,tag^(5+i))] += mass/16
        assert diagonal(guarded) == 16*D
        print(f"dot-product law {i}: D={D}, E[mean^2]={moment}, grid hit={hit}, guard multiplies D by 16")


def gf16_mul(a,b):
    val = 0
    while b:
        if b&1:
            val ^= a
        b >>= 1
        a <<= 1
        if a&16:
            a ^= 0b10011
    return val


def bch():
    words=[]
    for alpha in range(1,16):
        third=gf16_mul(gf16_mul(alpha,alpha),alpha)
        words.append(alpha | (third<<4))
    for size in range(1,5):
        for subset in combinations(words,size):
            total=0
            for w in subset:
                total^=w
            assert total
    for w in words:
        assert {r^w for r in range(256)} == set(range(256))
    # A short cycle of the physical graph using two labels twice is allowed.
    a,b=words[:2]
    assert len({0,a,a^b,b})==4 and (a^b^a^b)==0
    print("GF(16), h=2: all 1,940 subsets of 1..4 distinct tags independent in the no-zero-sum sense; repeated-label 4-cycle exists")
    assert sum(comb(15,k) for k in range(1,5))==1940


def smallest_ground_size(N,L):
    low, high = L-1,L
    while comb(high,L)<N:
        high *= 2
    while high-low>1:
        mid=(low+high)//2
        if comb(mid,L)<N:
            low=mid
        else:
            high=mid
    return high


def certify_015(logn,p,q,expected_m):
    # Fixed published generator, no optimization over primes or partners.
    n=1<<logn
    b=n.bit_length()
    s=max(2,isqrt(b//b.bit_length()))
    prime=lambda k: k>=2 and all(k%i for i in range(2,isqrt(k)+1))
    assert p>=s and q>p and prime(p) and prime(q)
    assert all(not prime(k) for k in (*range(s,p),*range(p+1,q)))
    L=p*q-1
    m=smallest_ground_size(n,L)
    assert m==expected_m and comb(m-1,L)<n<=comb(m,L)
    U= (p-1).bit_length()*comb(m,p-1)+(q-1).bit_length()*comb(m,q-1)
    ell=0
    while 32*(1<<ell)*(U+ell+1)<n:
        ell+=1
    trace=0
    while 7*(1<<(2*trace+1))*(U+trace+1)<10*n:
        trace+=1
    # Upper bound rho<11/10 iff n^(1/(2^(q-1)-1)) < 6/5.
    g=(1<<(q-1))-1
    small = n*5**g < 6**g
    print(f"N=2^{logn}, p,q={p},{q}, m={m}, U bits-of-length={U.bit_length()}, trace lower={trace}, second-moment lower={ell}, rho<11/10 certified={small}")


if __name__=='__main__':
    birthday()
    bch()
    certify_015(32,2,3,223)
    certify_015(1024,11,13,8000)
    certify_015(4096,17,19,809157)


def actual_outcome_readout():
    # Check the rectangular sign table with zeros on unattainable answer pairs.
    n=2
    for i in range(n):
        joint=dot_law(i)
        mu,nu=marginals(joint)
        response=lambda q,x: (q[0]&x).bit_count()%2
        d=sum(len({response(q,x) for x in range(1<<n)}) for q in list(mu)+list(nu))
        assert d==28
        for x in range(1<<n):
            first, second=F(0),F(0)
            for (q,r),pr in joint.items():
                legal={(response(q,db),response(r,db)):1-2*((db>>i)&1)
                       for db in range(1<<n)}
                a,b=response(q,x),response(r,x)
                first+=pr*legal[a,b]
                second+=pr*F(sum(row==a for row,_ in legal)+sum(col==b for _,col in legal),2)
            assert first==1-2*((x>>i)&1) and second==F(7,4)
    print("genuine two-bit dot-product, decorated physical names: d=28, every database and index mean=target sign, exact second moment 7/4")


if __name__=='__main__':
    actual_outcome_readout()

    G0=2**8*3**28
    assert 4*G0 < 2**56
    print(f"56-target true address graph: 2^56={2**56} > 4*(2^8*3^28)={4*G0}, one bit per role impossible")
