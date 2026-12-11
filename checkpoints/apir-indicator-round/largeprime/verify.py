"""Ordinary formal interpolation, independent of closed-form coefficient identities."""
from math import comb
from itertools import product

def basis(b,s,p):
    return [((k==0)-comb(p-1,k)*(b-s)**(p-1-k))%p for k in range(p)]

def translate(p,b):
    ans = [[0]*p for _ in range(p)]
    for s in range(p):
        row=basis(b,s,p)
        for k,l in product(range(p),repeat=2):
            ans[k][l]=(ans[k][l]+s*row[k]*row[l])%p
    return ans

def digits(e,p):
    return e%p+digits(e//p,p) if e else 0

for p in (3,5,7,11,13,17,19):
    for b in range(p):
        A=translate(p,b)
        assert A[0][0]==b
        assert all(not A[k][l] for k,l in product(range(p),repeat=2) if 0<digits(k+p*l,p)<p-1)
    A=translate(p,0)
    c=A[p-1][1]*A[1][p-1]%p
    e=p-1+p + 1+(p-1)*p
    assert c and digits(e,p)==2
    print(f'p={p}: {p} full formal translates after two-slot substitution, gap >= {p-1}; two-row product term total {e} digit sum 2 coefficient {c}')
