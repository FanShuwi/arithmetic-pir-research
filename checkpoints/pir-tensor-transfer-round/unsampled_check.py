"""Exact checks for the crossed two-list estimator. Standard library only."""
from fractions import Fraction as Q
from itertools import product

N = 4
names = tuple(range(1<<N))
D = 4
# Random linear PIR on an unmasked four-bit block, augmented by a
# nonuniform tag (ignored in decoding) and nonlinear encoding of the bit.
# Distinct tags and nontrivial couplings prevent treating the names
# as one permutation when applying the formula.
p = {(a,k): Q(w,64) for a in names for k,w in enumerate((1,3))}
q = {(b,k): Q(w,64) for b in names for k,w in enumerate((2,1,1))}
A = list(p)
B = list(q)


def nu(i,a,b):
    return 16*p[a]*q[b] if a[0] ^ b[0] == (1<<i) else Q(0)


def bit(y,i):
    return (y>>i)&1


def signs(x):
    return [1-2*bit(x,i) for i in range(N)]


def par(x):
    return x.bit_count()&1


def left(a,x):
    t = int((a[0] ^ x)%3==0)
    return (1+t)*par(a[0]&x)


def right(b,x):
    return par(b[0]&x)


def v(i,a,b,y):
    # Hypothetical A replies incompatible with this actual b need
    # not be given a meaningful explanation.
    return [1-2*(par(k)^y) for k in range(D-1)] + [1-2*((b[0]+i*y)%3==1)]


def outer(f,g):
    return [[sum(a*b for a,b in zip(fi,gj)) for gj in g] for fi in f]


def matmul(a,b):
    return outer(a,list(zip(*b)))


def transpose(a):
    return tuple(zip(*a))


def add(a,b,scale=1):
    return [[x+scale*y for x,y in zip(row,col)] for row,col in zip(a,b)]


def zero():
    return [[Q() for _ in range(N)] for _ in range(N)]


def sq(a):
    return matmul(transpose(a),a)


def psd(a):
    for k in range(len(a)):
        if a[k][k]<0:
            return False
        if a[k][k]==0:
            if any(a[k][j] for j in range(k+1,len(a))):
                return False
            continue
        for i in range(k+1,len(a)):
            for j in range(k+1,len(a)):
                a[i][j]-=a[i][k]*a[k][j]/a[k][k]
    return True


def verify():
    assert sum(p.values())==sum(q.values())==1
    links = {}
    for i in range(N):
        assert all(sum(nu(i,a,b) for a in A)==q[b] for b in B)
        assert all(sum(nu(i,a,b) for b in B)==p[a] for a in A)
        links[i]={b:[a for a in A if nu(i,a,b)] for b in B}
    # Drop tags only after checking each weighted contribution.
    probs = {}
    kernels = {}
    maxH = Q()
    pathcount = 0
    for b,c in product(B,repeat=2):
        bc=b[0],c[0]
        probs[bc]=probs.get(bc,Q())+q[b]*q[c]
        W=zero()
        for i in range(N):
            jname=(1<<i)^b[0]^c[0]
            if jname.bit_count()!=1:
                continue
            j=jname.bit_length()-1
            for a in links[i][b]:
                W[i][j]+=nu(i,a,b)*nu(j,a,c)/(p[a]*q[b]*q[c])
        assert W==kernels.setdefault(bc,W)
        maxH=max(maxH,*map(sum,W),*map(sum,transpose(W)))
    assert all(w==Q(1,256) for w in probs.values())
    for s in range(2):
        for z,i,j in product(names,range(N),range(N)):
            assert sum(kernels[(b,z) if s else (z,b)][i][j] for b in names)==16
    for x in names:
        for i,b in product(range(N),B):
            for a in links[i][b]:
                assert v(i,a,b,right(b,x))[left(a,x)] == signs(x)[i]
                pathcount += 1
    print("exact marked triples on databases",pathcount,"pairs",len(B)**2,
          "max row/column sum",maxH)
    I=[[Q(i==j) for j in range(N)] for i in range(N)]
    for x in (0,5,11,15):
        f={}
        means=[zero() for _ in names]
        G=zero()
        for b,c in product(names,repeat=2):
            row=zero()
            for i,j in product(range(N),repeat=2):
                if kernels[b,c][i][j]:
                    a=(b^(1<<i),0)
                    p1=v(i,a,(b,0),par(b&x))
                    p2=v(j,a,(c,0),par(c&x))
                    row[i][j]=kernels[b,c][i][j]*Q(sum(y*z for y,z in zip(p1,p2)),N)
            f[b,c]=row
            means[b]=add(means[b],row,Q(1,16))
            G=add(G,row,Q(1,256))
        t=[[Q(y,2)] for y in signs(x)]
        assert psd(add(G,outer(t,t),-1))
        exp=zero()
        for a in names:
            vec=[v(i,(a,0),(a^(1<<i),0),par((a^(1<<i))&x)) for i in range(N)]
            exp=add(exp,outer(vec,vec),Q(1,16*N))
        assert G==exp
        # Decompose the covariance exactly into two projections and
        # the double-centred residual. No Monte Carlo, no SVD rounding.
        leftcov,rightcov,jointcov=zero(),zero(),zero()
        for b in names:
            Z=add(means[b],G,-1)
            leftcov=add(leftcov,sq(Z),Q(1,16))
            rightcov=add(rightcov,sq(transpose(Z)),Q(1,16))
            for c in names:
                Z=add(add(add(f[b,c],means[b],-1),transpose(means[c]),-1),G)
                jointcov=add(jointcov,sq(Z),Q(1,256))
        assert leftcov!=zero() and rightcov!=zero() and jointcov!=zero()
        vals=[]
        for K in [1,2,7,19]:
            Sigma=add([[y/K for y in row] for row in add(leftcov,rightcov)],jointcov,Q(1,K*K))
            Delta=D**2*(Q(2,K)+maxH/(N*K*K))
            assert psd(add([[y*Delta for y in row] for row in I],Sigma,-1))
            trace=sum(Sigma[i][i] for i in range(N))
            assert trace<=N*Delta
            vals.append(str(trace))
        print("X",x,"two-list squared Frobenius error K=1,2,7,19",vals)


if __name__ == "__main__":
    verify()
