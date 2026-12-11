"""Independent rational and finite-field checks for the block-measure argument."""
from fractions import Fraction as F
from itertools import product, combinations
from math import comb, factorial, lcm
from collections import defaultdict
from functools import cache
from sympy import Matrix, factorint


def fs2(b, M, d0):
    bits = list(product(range(2), repeat=b))
    masks = [v for v in bits if sum(v) <= d0]
    alpha = F(2**b, M)
    samples = []
    for omega in product(range(M), repeat=b):
        grams = [[[0]*len(masks) for a in masks] for _ in range(M)]
        for x in bits:
            u = sum(w*z for w,z in zip(omega,x)) % M
            vals = [(-1)**sum(i*j for i,j in zip(x,mask)) for mask in masks]
            for i,val in enumerate(vals):
                for j,v in enumerate(vals):
                    grams[u][i][j] += val*v
        samples.append(sum((g[i][j]-(alpha if i==j else 0))**2
                       for g in grams for i in range(len(g)) for j in range(len(g))))
    exact = sum(samples) / len(samples)
    expected = len(masks)**2 * 2**b * (1-F(1,M))
    assert exact == expected
    print(f'All {len(samples)} local Gram choices: observed second moment {exact}, predicted {expected}.')


def diff(vals):
    return sum((-1)**(len(vals)-1-i)*comb(len(vals)-1,i)*v for i,v in enumerate(vals))


fs2(3,4,1)
M=8
omega=(1,3,1,2,3,5,6,7)
b=len(omega)
assert b==8
D=7
d=3
B=2*b
c0=2*sum(omega)-M*B
cube=list(product(range(2),repeat=b))
weight=lambda x: sum(w*z for w,z in zip(omega,x))
fibers=[[x for x in cube if weight(x)%M==u] for u in range(M)]
sigma={}
dets=[]
for fiber in fibers:
    V = Matrix([[1]*len(fiber)]+[[(-1)**x[i] for x in fiber] for i in range(b)])
    G=V*V.T
    dets.append(int(G.det()))
    e=Matrix([1]+[0]*b)
    mass=V.T * G.inv()*e
    assert V*mass==e
    for x,value in zip(fiber,mass):
        sigma[x]=F(value)
print(f'Local ranks, exact determinants: {[b+1]*M}, {dets}.')
indices=range(b)

@cache
def select(coords):
    hist=defaultdict(F)
    for x in cube:
        if all(x[i] for i in coords):
            hist[weight(x)] += sigma[x]
    return dict(hist)

@cache
def double(A, A2):
    t=defaultdict(F)
    for k,v in select(A).items():
        for l,vv in select(A2).items():
            t[k+l]+=v*vv/M
    return t

def moments(A,A2,J):
    mass=[F(0)]*M
    for W,v in double(A,A2).items():
        r=W%M
        carry=(W-r)//M
        assert 0<=carry<B
        mass[r]+=v*F(comb(carry,J),comb(B,J))
    return mass

# The extra coordinates depend only on the number J of prescribed carry bits.
# Independently enumerate a different cycle of actual Y layers and check the
# binomial conditional probability used below.
for weight_y in (0,1,5,15):
    for j in range(4):
        subsets=combinations(range(B),weight_y)
        favorable=sum(all(i in y for i in range(j)) for y in subsets)
        assert F(favorable,comb(B,weight_y))==F(comb(weight_y,j),comb(B,j))

low=0
common_non_cube=0
corr=0
den=1
prime=101
for t in range(d+1):
    for positions in combinations(range(2*b),t):
        A=tuple(i for i in positions if i<b)
        A2=tuple(i-b for i in positions if i>=b)
        raw=moments(A,A2,0)
        assert len(set(raw))==1
        common_non_cube+=raw[0]!=F(1,2**t)
        for j in range(d-t+1):
            vals=moments(A,A2,j)
            assert all(diff(vals[start:start+j+2])==0 for start in range(M-j-1))
            den=lcm(den,*[x.denominator for x in vals])
            low+=1
            for power in range(D-d):
                wvals=[x*(c0-2*r)**power for r,x in enumerate(vals)]
                assert diff(wvals)==0
                residues=[x.numerator * pow(x.denominator,-1,prime) % prime for x in wvals]
                assert diff(residues)%prime==0
                corr+=1
norm=(-2)**D*factorial(D)
assert F(diff([(c0-2*r)**D for r in range(M)]),norm)==1
assert norm%prime!=0
assert all(det%prime for det in dets)
print(f'K=2, d=3, D=7, M=8: {low} monomial classes (carry-coordinate symmetry only), {corr} vanishing correlations over Q and F_{prime}; normalized leading correlation 1.')
print(f'{common_non_cube} residue-independent raw monomial moments differ from uniform; actual tested moment denominator primes {list(factorint(den))}.')
for P in combinations(range(b),2):
    raw=moments(P,P,0)
    if len(set(raw))>1:
        print(f'Boundary witness, degree 4 (coordinates {P} in both blocks): raw means by residue {list(map(str,raw))}.')
        break
