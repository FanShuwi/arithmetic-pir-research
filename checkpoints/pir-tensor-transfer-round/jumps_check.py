"""Finite exact checks of possible pitfalls in JUMPS. No asymptotic claims."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

X = range(32)
B = range(4)
K = 4
def y(x,b):
    # The two coarse names permit a genuine fall in posterior probability.
    return (x, x//2 if x < 28 else 14, int(x in (0,2,4,6,7,8,10,12,14,16,18,20,22,24,26,29)), x%8)[b]
def p(atoms,b,value):
    return F(sum(y(z,b)==value for z in atoms),len(atoms))

def check_jump(R):
    # Count all jumps with ratio > 8 and posterior at least 1/R,
    # and the first-hit/final-list comparison symbol by symbol.
    first=Counter()
    last=Counter()
    jumps=Counter()
    decreases=0
    for x in X:
        for record in product(B,repeat=K):
            atoms=list(X)
            prev=[p(atoms,b,y(x,b)) for b in B]
            hit=[r*R>=1 for r in prev]
            for c in record:
                atoms=[z for z in atoms if y(z,c)==y(x,c)]
                for b in B:
                    pv=p(atoms,b,y(x,b))
                    if pv>8*prev[b] and pv*R>=1: jumps[b,y(x,b)]+=1
                    if pv<prev[b]:
                        decreases+=1
                    if pv*R>=1: hit[b]=True
                    prev[b]=pv
            for b in B:
                if hit[b]: first[b,y(x,b)]+=1
                if prev[b]*2*R>=1: last[b,y(x,b)]+=1
    for t in set(first).union(last):
        assert first[t]<=2*last[t]
        # ln(R) < log2(R), with R a power of two
        assert jumps[t]<=R.bit_length()*first[t]
    print("R, marked first hits, final 2R hits, jumps, actual posterior decreases:",
          R,sum(first.values()),sum(last.values()),sum(jumps.values()),decreases)
    assert decreases and jumps

def check_rare():
    # Independent public names. The observation event depends on the database.
    rare=[]
    for x in X:
        prob={}
        for b,c in product(B,repeat=2):
            cond=[z for z in X if y(z,c)==y(x,c)]
            l=p(cond,b,y(x,b))/p(X,b,y(x,b))
            if l>8 and (b,c)!=(1,1):
                v=1+y(x,b)-y(x,c)
                prob[b,c]=v
        m=len(prob)
        assert m>0
        mass=F(m,16)
        top=F(1)
        while top/2>=mass:
            top/=2
        mean=F(sum(prob.values()),16)
        second=F(sum(v*v for v in prob.values()),16)
        # Include the null atom from the paper.
        sampled_mean=sum(F(1,m)*mass/top*(top*v) for v in prob.values())
        sampled_second=sum(F(1,m)*mass/top*(top*v)**2 for v in prob.values())
        assert sampled_mean==mean and sampled_second==top*second
        rare.append((mass,top))
    assert any(m<h for m,h in rare)
    print("Event mass and dyadic bound:", sorted(Counter(rare).items()))

def check_marked():
    # A real XOR PIR on a two-by-two database. The first server gets u, the
    # second u+e_i. Mark a database-dependent subset by adversarially flipping
    # some answers and using all-target signed utility, then test both halves.
    def reply(x,a):
        return (x&3 if a&1 else 0)^((x>>2) if a&2 else 0)
    def f(i,a,b,alpha,beta):
        flip=(b==0 and beta==0) or (b==1 and beta==3)
        return (-1)**((((alpha^beta)>>(i%2))&1)^flip)
    count=0
    for x in range(16):
        yb=[reply(x,b) for b in B]
        d=[]
        for b in B:
            util=0
            for i in B:
                a=b^(1<<(i//2))
                util+=(-1)**(x>>i&1)*f(i,a,b,reply(x,a),yb[b])
            d.append(int(util>0))
        # use public lists retaining marked values <=2
        hits=[b for b in B if d[b] and yb[b]<=2]
        if not hits: continue
        mu=F(len(hits),4)
        signs=0
        for i in B:
            sa=sb=0
            for b in B:
                a=b^(1<<(i//2))
                if b in hits:
                    signs+=(-1)**(x>>i&1)*f(i,a,b,reply(x,a),yb[b])
                    sa+=sum(f(i,a,b,w,yb[b])**2 for w in B)
                sb+=sum(f(i,a,b,reply(x,a),w)**2 for w in range(3))
            assert F(sa,8)/mu<=2 and F(sb,8)<=F(3,2)
            count+=1
        assert signs==4*len(hits)
    print("Marked square PIR, checked target tests:",count)

def exponents():
    # Algebraic checks on the monomials M,s,t,N with rational exponents.
    def mul(*args):
        return tuple(map(sum,zip(*args)))
    def pw(z,k):
        return tuple(a*k for a in z)
    M,s,t,N=[tuple(int(i==j) for i in range(4)) for j in range(4)]
    r=mul(M,pw(N,-2))
    b=mul(t,pw(N,-1))
    Q=mul(N,pw(r,-1),pw(s,-1))
    rho=mul(t,pw(Q,-1),pw(N,-2))
    rare=mul(M,pw(N,-3),N,rho,pw(s,2),pw(mul(M,rho),F(1,2)),pw(N,-1))
    assert pw(rare,2)==(6,7,3,-21)
    assert mul(pw(rare,2),pw(M,8),pw(t,4))==(14,7,7,-21)
    print("Rare-term square (M,s,t,N) exponents",tuple(map(int,pw(rare,2))),
          "total coefficient",F(21+16+4,7))

if __name__=="__main__":
    check_jump(2)
    check_jump(8)
    check_rare()
    check_marked()
    exponents()
