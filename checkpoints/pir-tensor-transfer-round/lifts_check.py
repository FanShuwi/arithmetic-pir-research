"""Exact toy diagnostics for the entropy training and matching laws. No estimates from floats."""
from itertools import permutations
from collections import Counter, defaultdict
from fractions import Fraction
from random import Random


def join(*records):
    return tuple(zip(*records))


def advantage(i, *records):
    scores=Counter()
    for x,letter in enumerate(zip(*records)):
        scores[letter]+=1-2*((x>>i)&1)
    return Fraction(sum(map(abs,scores.values())),len(records[0]))


def exp_entropy(record):
    # output 2^(T times entropy in bits), T = length
    h=len(record)**len(record)
    return h,prod(s**s for s in Counter(record).values())


def prod(values):
    r=1
    for v in values:
        r*=v
    return r


def potential(z,c):
    p,q,r=(Fraction(*exp_entropy(u)) for u in (z,c,join(z,c)))
    return p*q/r


def check_increase(z,c,q,i,eta,n):
    # Given a gain >eta, the exponentiated conditional potential has
    # ratio >2^(2^n eta^2 /2); chosen eta gives integral exponent here.
    b=tuple(x>>i&1 for x in range(1<<n))
    new=join(c,q,b)
    exp=(1<<n)*eta**2/2
    assert exp.denominator==1 and potential(z,new)>potential(z,c)*(1<<int(exp))
    return new


def check():
    rng=Random(1851)
    n=8
    eta=Fraction(1,4)
    m=4
    u=tuple(range(1<<n))
    bits=[tuple(x>>i&1 for x in u) for i in range(n)]
    # Each colour shares a base coordinate test; genuine duplicate edges.
    G=[tuple(rng.sample(range(m),m)) for _ in range(n)]
    for i in (1,3,6,7):
        G[i]=G[i-1]
    # One bank consists of arbitrary nonlinear masks. Responses are
    # intentionally not economical on these tiny instances.
    A=[tuple(rng.randrange(2) for x in u) for _ in range(m)]
    B=[tuple(tuple(A[G[i].index(b)][x]^bits[i][x] for i in range(n))
             for x in u) for b in range(m)]
    E=[(a,G[i][a],i) for a in range(m) for i in range(n)]
    assert all(advantage(i,A[a],B[b])==1 for a,b,i in E)
    C=[(0,)*len(u) for a in range(m)]
    D=[(0,)*len(u) for b in range(m)]
    fwd=[[] for a in range(m)]
    rev=[[] for b in range(m)]
    while True:
        touched=defaultdict(dict)
        for a,b,i in E:
            if 1-advantage(i,C[a],B[b])>eta:
                touched[b][a]=i
        if sum(1 for a,b,i in E if 1-advantage(i,C[a],B[b])>eta)<=eta*len(E):
            break
        b=max(touched,key=lambda b:len(touched[b]))
        for a,i in touched[b].items():
            C[a]=check_increase(A[a],C[a],B[b],i,eta,n)
            fwd[a].append(i)
    assert max(map(len,fwd))<=32
    for b in range(m):
        for a,y,i in E:
            if y!=b:continue
            if advantage(i,C[a],B[b])-advantage(i,C[a],D[b])>eta:
                D[b]=check_increase(B[b],D[b],C[a],i,eta,n)
                rev[b].append(i)
    true=sum(advantage(i,C[a],D[b]) for a,b,i in E)/len(E)
    assert true>=1-3*eta
    print("training labels",fwd,rev,"posterior mean",true)
    # The optimizer and graph are fixed. Reconstruct every single pointwise
    # weight from the two exposure lists, one B cell and requested bits.
    assert len({G[i][a] for a in range(m) for i in fwd[a]})<m
    original=0
    for x in u:
        P=[set(u) for a in range(m)]
        Q=[set(u) for b in range(m)]
        for a in range(m):
            for i in fwd[a]:
                b=G[i][a]
                P[a]&={y for y in u if B[b][x]==B[b][y] and not ((y^x)>>i&1)}
            assert P[a]=={y for y in u if C[a][x]==C[a][y]}
        for b in range(m):
            for i in rev[b]:
                a=G[i].index(b)
                Q[b]&=P[a]&{y for y in u if not ((y^x)>>i&1)}
            assert Q[b]=={y for y in u if D[b][x]==D[b][y]}
        for a,b,i in E:
            T=P[a]&Q[b]
            original+=Fraction(abs(sum(1-2*(y>>i&1) for y in T)),len(T))
    assert original/len(u)/len(E)==true
    print("pointwise weights reassembled",len(u)*len(E),"matches averaged optimum",true)


def swaps():
    # Test both kinds of constraints on a whole cell without replacement.
    r=Random(2110)
    cnt=0
    for n in range(2,7):
        masks=list(permutations(range(n)))
        weight=[[Fraction(r.randrange(20),19) for _ in range(n)] for _ in range(n)]
        def w(p):
            return sum(weight[i][v] for i,v in enumerate(p))
        perm=r.choice(masks)
        old=Counter(masks)
        for i in r.sample(range(n),n):
            b=perm[i]
            new=Counter()
            for x in old:
                tmp=list(x)
                j=tmp.index(b)
                tmp[i],tmp[j]=tmp[j],tmp[i]
                nxt=tuple(tmp)
                new[nxt]+=old[x]
                assert abs(w(nxt)-w(x))<=2
                cnt+=1
            assert len(set(new.values()))==1
            assert set(new)=={x for x in old if x[i]==b and x.index(b)==i}
            old=new
    print("conditional bijection swap comparisons",cnt)


def naive():
    # Unlimited adaptation can identify an edge from its endpoints even
    # though unconditioned product pairs reveal nothing about the label.
    m=6
    for perm in permutations(range(m)):
        # Choosing an arbitrary matrix *after* exposure overfits by 1-1/m.
        assert sum(b==perm[a] for a in range(m) for b in range(m))==m
    print("unchecked adaptation scores 1, independent score",Fraction(1,m))
    # A pass of the two-name diagnostic in one such graph.
    m=61
    shift=[1,2,4,8,16]
    observed=Counter((a+s)%m*100+(a+t)%m for a in range(m)
                     for s in shift for t in shift if s!=t)
    assert max(observed.values())==1
    print("single-name private, paired names identify",len(observed),"two-arm labels")


def basis():
    # Nontrivial kernel of the matched coefficient system. The canonical
    # solution removes both banks' hidden common pad.
    n=5
    m=1<<n
    salt=21
    matrix=[a^salt for _ in range(2) for a in range(m)]
    table={}
    eq=[]
    def evaluate(z,mat):
        out=0
        while z:
            i=z.bit_length()-1
            out^=mat[i]
            z^=1<<i
        return out
    for i in range(n):
        for a in range(m):
            b=a^(1<<i)
            z=(1<<a) | (1<<(m+b))
            y=1<<i
            assert evaluate(z,matrix)==y
            eq.append((z,y))
            while z:
                h=z.bit_length()-1
                if h not in table:
                    table[h]=(z,y)
                    break
                u,v=table[h]
                z^=u
                y^=v
            if not z:assert not y
    new=[0]*(2*m)
    for h in sorted(table):
        z,y=table[h]
        new[h]=y^evaluate(z^(1<<h),new)
    assert all(evaluate(z,new)==y for z,y in eq) and new!=matrix
    assert len(table)==2*m-2
    print("binary training rows",len(table),"of",len(eq),
          "new solution differs at",sum(x!=y for x,y in zip(new,matrix)),"sites")


if __name__=='__main__':
    check()
    swaps()
    naive()
    basis()
