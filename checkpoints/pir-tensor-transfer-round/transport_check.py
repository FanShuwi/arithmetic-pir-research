"""Exact rational enclosures of the channel test. No numerical root solver."""
from fractions import Fraction as Q
from math import prod
from itertools import product

B=1<<80

def lower(a,k):
    """Lower mesh point of a^(1/k), upward error <= 1/B."""
    assert 0<=a<=1
    h=int((a*B**k)//1)
    z=0
    bit=B
    while bit:
        if (z+bit)**k<=h:z+=bit
        bit>>=1
    assert Q(z,B)**k<=a<Q(z+1,B)**k
    return Q(z,B)

def box(q):
    return '[%d,%d)e-8'%(q*10**8//1-1,q*10**8//1+2)

def check(k,types,c):
    n=4
    Y=list(product([-1,1],repeat=n))
    def norm(v):
        total=sum(v.values())
        return {j:Q(val,total) for j,val in v.items()}
    # Null prefixes, different Markov effects, correlated parity events.
    laws=[
        norm({y:1 for y in Y}),
        norm({y:int(y[0]==1 or y[1]==y[2])*(1+3*(y[2]==y[3])) for y in Y}),
        norm({y:int(y[1]==1)*(2+prod(y)) for y in Y}),
        norm({y:int(all(z==1 for z in y)) for y in Y}),
        norm({y:int(y[0]==-1)*(1+(y[1]!=y[3])) for y in Y})
    ]
    laws=[laws[j] for j in types]
    def mean(P,y,l):
        same=[z for z in Y if z[:l]==y[:l]]
        den=sum(P[z] for z in same)
        return sum(P[z]*z[l] for z in same)/den if den else Q(-1)
    mu=[{y:tuple(mean(P,y,l) for l in range(n)) for y in Y} for P in laws]
    def channel(m,y,x):
        return prod((1+c*s*(t-r))/2 for s,t,r in zip(x,y,m))
    bar={y:tuple(sum(m[y][l] for m in mu)/Q(k) for l in range(n)) for y in Y}
    q=[{(y,x):P[y]*channel(m[y],y,x)*len(Y) for y,x in product(Y,repeat=2)}
       for m,P in zip(mu,laws)]
    for j,P in enumerate(laws):
        for x in Y:
            assert sum(q[j][y,x] for y in Y)==1
            assert sum(q[j][x,y] for y in Y)==len(Y)*P[x]
    old=loss=drift=before=after=center=Q(0)
    for y in Y:
        F=lower(prod(P[y] for P in laws),k)
        if F==0:
            assert any(P[y]==0 for P in laws)
            continue
        old+=F
        for l in range(n):
            drift+=F*sum((m[y][l]-bar[y][l])**2 for m in mu)/k
        # Signed test has both signs, depends on the full tuple (not just Y_i).
        D=[(1-2*int(y[(l+1)%n]==1 and y[(l+2)%n]==1))*t for l,t in enumerate(y)]
        before+=F*sum(t*d for t,d in zip(y,D))/n
        center+=c*F*sum((t-r)*d for t,r,d in zip(y,bar[y],D))/n
        comp=Q(0)
        for x in Y:
            geo=lower(prod(u[y,x] for u in q),k)/len(Y)
            mix=channel(bar[y],y,x)
            assert geo<=(F+Q(1,B))*mix
            loss+=F*mix-geo
            obs=Q(sum(b*d for b,d in zip(x,D)),n)
            comp+=F*mix*obs
            after+=geo*obs
        assert comp==c*F*sum((t-r)*d for t,r,d in zip(y,bar[y],D))/n
    tol=Q(2*len(Y),B)
    assert drift<=8*(1-old)
    assert -tol<=loss<=16*c*c*(1-old)+tol
    assert abs(after-center)<=loss+2*tol
    if len(set(types))==1:
        assert abs(loss)<=tol
    if set(types)=={3}:
        assert before==-1 and center==0 and abs(after)<=tol
    if types==(3,4):assert old==0
    print('k',k,'sites',types,'c',c,'old mass',box(old),'TV deficit',box(loss),
          'centered signed target',box(center),'realized',box(after))

if __name__=='__main__':
    for types in [(0,1),(1,2),(1,3),(3,4),(3,3),(0,1,2),(0,2,3),(1,2,4),(2,2,2)]:
        for c in [Q(1,4),Q(1,128)]:
            check(len(types),types,c)
