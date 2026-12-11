"""Exact compressed arithmetic check at one actual three-valued release parameter.
No construction of the astronomically large query strings is attempted.
"""
from math import comb, isqrt


def main():
    b = 101**2 * 18
    N = 1 << (b-1)
    s = isqrt(b // b.bit_length())
    assert s == 101
    p,q = 101,103
    L = p*q-1
    low,high = L,2*L
    while comb(high,L)<N:
        high *= 2
    while high-low>1:
        mid = (high+low)//2
        if comb(mid,L)>=N:
            high = mid
        else:
            low = mid
    m = high
    assert comb(m-1,L)<N<=comb(m,L) and m>=2*L
    choices = (m-(p-1))//p
    family = comb(choices,q-1)
    neighbors = {(0,2),(2,2)}
    el = [(1,1),(0,2),(1,0),(2,2),(0,1),(2,0),(1,2),(2,1),(0,0)]
    at = el.index((1,0))
    assert {el[(at-1)%len(el)],el[(at+1)%len(el)]}==neighbors
    pi,qi = [],[]
    for h in range(q):
        T = p-1+p*h
        pi.append(comb(T,p-1)%p)
        qi.append(comb(T,q-1)%q)
    assert pi==[1]*q and qi==[0]*(q-1)+[1]
    allowed = [(alpha,beta) for alpha in range(1,p) for beta in range(1,q)
               if (((1+alpha)%p)%3,beta%3) in neighbors]
    assert allowed
    for u,v in allowed:
        for k in range(q):
            cp = ((1+u*pi[k])%p)%3
            cq = ((v*qi[k])%q)%3
            assert cp%2 == cq%2 == 0
    print(f'Public parameter algorithm: log2(N)={b-1}, primes {p},{q}, L={L}, minimal m={m}')
    print(f'{choices} disjoint p-blocks available outside the common core; '
          f'bitlength of the exact family size = {family.bit_length()}')
    print(f'All {len(allowed)} joint target shifts allowed by the two neighboring colors, '
          f'all {q} possible overlap levels: frozen published peer columns vanish in F2.')
    print('This checks a necessary condition for honest partners; their existence '
          'is supplied by the published complete matching and full endpoint support.')


if __name__=='__main__':
    main()
