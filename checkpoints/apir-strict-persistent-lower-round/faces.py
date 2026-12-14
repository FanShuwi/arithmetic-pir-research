"""Integer polynomials and rational matrix ranks for FACES."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb,gcd


def rank(rows):
    bas = {}
    for v in rows:
        v = list(map(Q,v))
        while any(v):
            j = next(j for j,t in enumerate(v) if t)
            if j not in bas:
                bas[j] = [t/v[j] for t in v]
                break
            v = [a-b*v[j] for a,b in zip(v,bas[j])]
    return len(bas)


def mul(P,Q0):
    R = {}
    for (x,y),a in P.items():
        for (z,w),b in Q0.items():
            R[x+z,y+w] = R.get((x+z,y+w),0)+a*b
    return {k:v for k,v in R.items() if v}


def analyze(P):
    x = sorted({i for i,j in P})
    y = sorted({j for i,j in P})
    r = rank([[P.get((a,b),0) for b in y] for a in x])
    slopes = set()
    for (a,b),(c,d) in combinations(P,2):
        if (a-c)*(b-d)>=0: continue
        g = gcd(a-c,b-d)
        slopes.add((abs(b-d)//g,abs(a-c)//g))
    total = 0
    edges = {}
    for u,v in slopes:
        M = max(u*i+v*j for i,j in P)
        E = sorted((i,j) for i,j in P if u*i+v*j==M)
        if len(E)<2: continue
        total += len(E)-1
        f = {(i-E[0][0])//v:P[i,j] for i,j in E}
        counts = []
        for z in [-1,1]:
            # Hasse derivative of the face polynomial at z.
            h = next(h for h in range(max(f)+1) if
                   sum(c*comb(i,h)*z**(i-h) for i,c in f.items() if i>=h))
            counts.append(h)
        edges[u,v] = tuple(counts)
    assert total <= r-1
    assert sum(sum(t) for t in edges.values()) <= 2*(r-1)
    return r,edges


def main():
    for a,b in ((1,1),(2,3),(4,2)):
        P={(0,0):1}
        for l in range(1,10):
            P=mul(P,{(2*a,0):1,(0,2*b):-1})
            r,E=analyze(P)
            assert list(E.values())==[(l,l)] and r==l+1
    print("tight multiplicity tests",27)
    P={(0,0):1}
    for a,b,n in [(1,1,2),(3,2,1),(2,5,3),(2,1,1)]:
        for _ in range(n):
            P=mul(P,{(2*a,0):1,(0,2*b):-1,(0,0):5})
    r,E=analyze(P)
    assert E=={(1,1):(2,2),(2,3):(1,1),(5,2):(3,3),(1,2):(1,1)}
    print("rank and four positive-weight faces",r,sorted(E.items()))
    # For each block row pair take U_i=e_i+x*e_{m+i},
    # V_i=e_i+(y-shift_i)*e_{m+i}+e_{2m+i}. On y=x+shift_i,
    # V_i-U_i is a requested unit killed by projection to the first 2m columns.
    shifts=[-2,-2,1,1,1,4,4]
    m=len(shifts)
    F={(0,0):1}
    for h in shifts:
        F=mul(F,{(0,1):1,(1,0):-1,(0,0):-h})
    assert analyze(F)[0]==m+1
    for t in range(-4,5):
        for h in set(shifts):
            U,V=[],[]
            for i,s in enumerate(shifts):
                u,v=[0]*(3*m),[0]*(3*m)
                u[i]=v[i]=v[2*m+i]=1
                u[m+i],v[m+i]=t,t+h-s
                U.append(u)
                V.append(v)
            assert rank(U+V)==2*m
            assert 2*m-rank([row[:2*m] for row in U+V])==shifts.count(h)
            for j in range(m+1):
                H=sum(z*comb(b,j)*t**a*(t+h)**(b-j) for (a,b),z in F.items() if b>=j)
                if H: break
            assert j==shifts.count(h)
    print("simultaneous rank-loss and vanishing-order tests",9*len(set(shifts)))


if __name__=="__main__":
    main()
