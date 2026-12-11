"""An honest two-probe late primitive on a sparse database subspace, not an asymptotic instance."""
from itertools import product, combinations
from random import Random

p=3
n=3
M=64
pairs=list(combinations(range(n),2))
D=len(pairs)
modes=list(range(1<<n))
cuts=range(2*n*n+1)

def sgn(b):return 1-2*b
def at(u,j):return (u>>j)&1
def canon(row):return tuple(x%p for x in row)
def rank(rows):
    basis={}
    for row in rows:
        r=list(canon(row))
        for j in sorted(basis):
            c=r[j]
            if c:r=[(x-c*y)%p for x,y in zip(r,basis[j])]
        if any(r):
            j=next(i for i,x in enumerate(r) if x)
            c=pow(r[j],-1,p)
            basis[j]=[(c*x)%p for x in r]
    return len(basis)

def vectors(k):return list(product(range(p),repeat=k))
V=vectors(D)
zero=(0,)*D
def inspan(r,W):return rank(W+[r])==rank(W)
def minimal(H,U):
    if all(inspan(h,ui) for h,ui in zip(H,U)):return 0,[]
    lines=[v for v in V if v!=zero and next(x for x in v if x)==1]
    for v in lines:
        if all(inspan(h,ui+[v]) for h,ui in zip(H,U)):return 1,[v]
    for v,w in combinations(lines,2):
        if all(inspan(h,ui+[v,w]) for h,ui in zip(H,U)):return 2,[v,w]
    return D,lines[:0]

# All these integer gauges have identically vanishing mean on every h and every B.
def local(g,Y, gauge):
    a,b=g; z,t=Y
    base=(1-sgn(a)*z)*(2-sgn(b)*t)
    return base+gauge[0]*sgn(a)+gauge[1]*sgn(b)+gauge[2]*sgn(a)*sgn(b)+gauge[3]*sgn(a)*t

def one(alpha,beta,gauge):
    H=[];U=[]; rem=[];coords=[]
    c=next(c for c in cuts if c not in {k for z in beta for k in (z,(z+1)%M)})
    for u in modes:
        y=[(q + at(alpha,j)*sgn(at(u,r)))%M for j in range(n) for r,q in enumerate(beta[j*n:j*n+n])]
        h=[]; rows=[[] for _ in cuts]
        for j,k in pairs:
            g=(at(u,j),at(u,k)); S=(j,k); chi=sgn(g[0])*sgn(g[1])
            h.append(2*chi*sgn(at(alpha,j))*sgn(at(alpha,k)))
            for cut in cuts:
                F=0
                for flag in range(4):
                    W=[e for m,e in enumerate(S) if (flag>>m)&1]
                    Y=[]
                    for r in S:
                        Y.append(len(W)*sgn(at(u,r))-sum(y[e*n+r]+M*(y[e*n+r]<cut) for e in W))
                    F+=(-2)**len(W)*local(g,Y,gauge)
                rows[cut].append(chi*F)
        H.append(canon(h)); U.append(list(dict.fromkeys(map(canon,rows))))
        rem.append(tuple(x-b for x,b in zip(h,rows[c])))
    # exactly the F3 matrix of honest remaining values, all targets, after combining W
    for j,(s,t) in enumerate(pairs):
        for k in modes:
            if k in (0,1<<s,1<<t): continue
            assert sum(sgn((u&k).bit_count()%2)*r[j] for u,r in enumerate(rem))==0
    m,v=minimal(H,U)
    return rank(rem),m,v,tuple(map(rank,U)),H,U,rem

def main():
    verified=0
    for gu,h,B0,B1 in product([(0,0,0,0),(0,0,1,0),(0,0,0,1)], range(3),range(-9,10),range(-9,10)):
        assert sum(local((a,b),(B0+h*sgn(a),B1+h*sgn(b)),gu) for a,b in product(range(2),repeat=2))==8*(h==0)
        verified+=1
    print('integer mean checks',verified)
    rng=Random(17)
    ex=[]
    for beta in [[32]*9, [31]*9, [63,0,1]*3]+[[rng.randrange(24,56) for _ in range(9)] for _ in range(4)]:
        for alpha in range(8):
            res=[one(alpha,beta,g) for g in [(0,0,0,0),(0,0,1,0),(0,0,0,1)]]
            if max(z[1] for z in res)!=min(z[1] for z in res) or any(z[0]>z[1] for z in res):ex.append((beta,alpha,res))
    eg=next((e for e in ex if len({z[1] for z in e[2]})>1 and any(z[0]>z[1] for z in e[2])),ex[0])
    beta,alpha,res=eg
    print('same honest right seed alpha/beta',alpha,beta)
    for gauge,r in zip([(0,0,0,0),(0,0,1,0),(0,0,0,1)],res):
        print('table,raw residual rank,optimal linear extra,optimal W basis,first ranks',gauge,*r[:4])
        print('target rows',r[4], 'all distinct candidate-cut rows by target',r[5])
    print('tested seeds',7*8,'gauges per seed',3,'different condition count',len(ex))
if __name__=='__main__':main()
