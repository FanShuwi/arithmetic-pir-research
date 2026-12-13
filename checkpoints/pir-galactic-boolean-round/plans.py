"""Small, integer-only tests for PLANS and THREE. No solver required."""
from itertools import combinations_with_replacement, product
from collections import Counter
from fractions import Fraction as F

DB = range(8)
bits = tuple(sum(((x>>j)&1)<<x for x in DB) for j in range(3))
# Complementing a reply is absorbed in the decoder. Fix its value at 000.
answers = tuple(range(0,256,2))

def loss(a,b,x):
    # Exact best Hamming loss over all decoders of two bits.
    return sum(min((cell & x).bit_count(),(cell & ~x).bit_count())
               for cell in (a&b, a&~b, ~a&b, 255&~a&~b))

def lower():
    L = [[[loss(a,b,x) for x in bits] for b in answers] for a in answers]
    counts = Counter()
    for a,c in combinations_with_replacement(range(128),2):
        A,C = L[a],L[c]
        e = [min(row[0]+col[1]+last[2] for row,col,last in zip(*t))
             for t in product((A,C), repeat=3)]
        value = min(6*e[0],6*e[7],*(3*(e[j]+e[7-j]) for j in (1,2,3)),
                    2*(e[1]+e[2]+e[4]),2*(e[3]+e[5]+e[6]))
        counts[value] += 1
    assert min(counts)==12 and sum(counts.values())==8256
    print("uniform losses times 144, multiplicities",sorted(counts.items()))
    print("optimum with unrestricted second query",F(min(counts),144))

def protocols(two):
    # Each sample includes one extra fair guess, even on correct edges.
    # (A name, B name, integer mass, decoder)
    xor = lambda a,b,g:a^b
    take = lambda a,b,g:b
    guess = lambda a,b,g:g
    if two:
        # B alphabet is 0=x,1=y,2=z,3=x+y+z.
        rows = [
            [(0,0,2,take),(0,1,2,guess),(1,2,6,xor),(0,3,2,xor)],
            [(1,0,2,guess),(1,1,2,take),(0,2,6,xor),(1,3,2,xor)],
            [(1,0,2,xor),(0,1,2,xor),(0,2,3,take),(1,2,3,take),
             (0,3,1,guess),(1,3,1,guess)]
        ]
    else:
        rows = [
            [(0,0,2,xor),(0,1,2,guess),(1,1,4,xor)],
            [(0,1,4,xor),(1,0,2,xor),(1,1,2,guess)],
            [(0,0,1,guess),(0,1,3,take),(1,0,1,guess),(1,1,3,take)]
        ]
    tapes=[[(p,q,d,g) for p,q,w,d in row for _ in range(w)
                        for g in (0,1)] for row in rows]
    losses=[]
    for db in DB:
        x,y,z = [db>>j&1 for j in range(3)]
        A = (y^z,x^z)
        B = (x,y,z,x^y^z) if two else (x^y^z,z)
        views=[]
        for i,tape in enumerate(tapes):
            views.append((Counter((p,A[p]) for p,q,d,g in tape),
                          Counter((q,B[q]) for p,q,d,g in tape)))
            losses.append(F(sum(d(A[p],B[q],g)!=(db>>i&1)
                                for p,q,d,g in tape),len(tape)))
        assert views[0]==views[1]==views[2]
    assert set(losses)=={F(1,12 if two else 8)}
    print("widths", (1,1+two,1,1), "per instance",len(losses),
          "error",max(losses),"TV",0)

def check_permutations():
    # Every nonlinear balanced bit of a three-bit bijection has no period.
    def shift(v,t):
        return sum((v>>(i^t)&1)<<i for i in DB)
    count=Counter()
    for v in range(256):
        if v.bit_count()!=4: continue
        num=sum(shift(v,t)==v for t in range(1,8))
        count[num]+=1
        for t in range(1,8):
            if shift(v,t)!=v:
                assert (v^shift(v,t)).bit_count()>=4
    assert count=={0:56,3:14}
    print("balanced functions by nonzero periods",sorted(count.items()))

def coupling():
    # Simulate an exact distribution over giant plans, then drop support
    # by preserving only differences of marginals. A decoder can discard
    # a changed query, costing exactly the TV at the coupling step.
    configs=list(product(range(3), repeat=4))
    w=[F(1,len(configs))]*len(configs)
    def row(t):
        return [F(1)]+[F(int(t[i]==j)-int(t[0]==j))
                       for i in range(1,4) for j in range(2)]
    def check():
        assert sum(w)==1 and min(w)>=0
        assert all(sum(p*row(t)[i] for t,p in zip(configs,w))==0
                   for i in range(1,7))
    check()
    while True:
        base={}
        for j,t in enumerate(configs):
            if not w[j]:continue
            v=row(t)
            c={j:F(1)}
            while any(v):
                i=max(i for i,e in enumerate(v) if e)
                if i not in base:
                    base[i]=(v,c)
                    break
                u,d=base[i]
                f=v[i]/u[i]
                v=[x-f*y for x,y in zip(v,u)]
                for a,b in d.items():c[a]=c.get(a,F(0))-f*b
            else:
                val=min(w[a]/b for a,b in c.items() if b>0)
                for a,b in c.items():w[a]-=val*b
                break
        else:break
    check()
    assert sum(bool(p) for p in w)<=7
    print("balanced plans before, after, bound",len(configs),
          sum(bool(p) for p in w),7)
    for t in product(range(3),repeat=4):
        p=[F(t.count(j),4) for j in range(3)]
        pi=[F(1,3)]*3
        common=[min(x,y) for x,y in zip(p,pi)]
        gap=1-sum(common)
        mass=[[int(i==j)*common[i]+(p[i]-common[i])*(pi[j]-common[j])/gap
               for j in range(3)] for i in range(3)]
        assert list(map(sum,mass))==p and list(map(sum,zip(*mass)))==pi
        assert sum(mass[j][j] for j in range(3))==1-gap
    print("maximal couplings",len(configs))

if __name__=="__main__":
    coupling()
    lower()
    protocols(False)
    protocols(True)
    check_permutations()
