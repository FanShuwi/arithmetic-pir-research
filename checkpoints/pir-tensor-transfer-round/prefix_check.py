"""Checks for PREFIX.md. No numerical linear algebra or external libraries."""
from itertools import product, combinations
import random
from collections import Counter

rng = random.Random(38161)

def y(v, j):
    return (v >> j) & 1

def samples():
    n,k=6,2
    for J in combinations(range(n), k):
        I=[i for i in range(n) if i not in J]
        z=[sum(b<<j for b,j in zip(bits,J)) for bits in product([0,1],repeat=k)]
        for a in range(64):
            base=rng.randrange(64)
            t=[base^j for j in z]
            yield I,t,a,z

def check():
    # Three levels, every digit of an earlier (three-valued) pad can feed a later word.
    # Two children may reuse the same earlier pad. Each root has ten descendants in total.
    n,p=6,3
    spec=[(-1,0,4),(-1,0,0),(0,0,3),(0,1,2),(1,0,3),(1,1,2),
          (3,1,1),(3,0,4),(2,0,5),(0,1,5)]
    def part(t,j,a,b,inverse):
        out=[]
        for d,(anc,bit,player) in enumerate(spec):
            v=y(a,j) if anc<0 else y((out if inverse else b)[anc],bit)
            out.append((b[d]+(-1 if inverse else 1)*(1-2*y(t,(player+j)%n))*v)%p)
        return tuple(out)
    def left(t,a,b):
        return tuple(part(t,j,a,bl,False) for j, bl in enumerate(b))
    def coupled(I,t,a):
        v=[tuple(rng.randrange(p) for _ in spec) for j in range(n)]
        D=dict(zip(I,t))
        return lambda ah:tuple(part(D.get(j,0),j,ah,v[j],True) for j in range(n))
    # Dense affine masks over F5, using constant invertible mixing I+J at n=6.
    # (I+J)^{-1}=I-J/(1+n) over this field.
    def vec(t,j,r):
        return 1+(t*t+3*t*j+5*j*r+r+7*j+((t^j)>>r))%4
    def A(b):
        return [(q+sum(b))%5 for q in b]
    def invA(b):
        return [(q-pow(1+n,-1,5)*sum(b))%5 for q in b]
    def dense(t,a,b):
        return tuple((q+sum(y(a,j)*vec(t,j,r) for j in range(n)))%5
                     for r,q in enumerate(A(b)))
    def couple_dense(I,t,a):
        b=[rng.randrange(5) for _ in range(n)]
        col=[invA([vec(t[ij],j,r) for r in range(n)]) for ij,j in enumerate(I)]
        return lambda ah:tuple((q-sum(y(ah,j)*col[ij][r] for ij,j in enumerate(I)))%5
                               for r,q in enumerate(b))
    for kind,assembler,align in [('tree',left,coupled), ('dense',dense,couple_dense)]:
        paired=0
        for I,t,a,z in samples():
            f=align(I,t,a)
            cube=[(sum(y(h,d)<<j for d,j in enumerate(I))) for h in range(1<<len(I))]
            lefts=Counter()
            terms=Counter()
            for h in cube:
                ah=a^h
                for j,u,zz in zip(I,t,z):
                    tau=(u,assembler(u,ah,f(ah)))
                    assert assembler(u,ah^(1<<j),f(ah^(1<<j)))==tau[1]
                    coeff=(-1)**(zz.bit_count()+h.bit_count())
                    lefts[tau]+=coeff
                    terms[u^ah]+=coeff
                    paired+=1
            assert not any(lefts.values())
            assert len(terms)==64 and set(terms.values())=={-1,1}
            for p0 in (2,3,5):
                assert terms[0]%p0
        print(kind,'paired entries',paired,'signed differences on all targets OK')

def tiny():
    # An explicit nonlinear mixed-root permutation with no square alignment.
    # Use V=beta+u*alpha_0*alpha_1 for two public words u=0,1.
    # At u=0 assigned bit 0, beta has to be constant across that flip.
    # At u=1 assigned bit 1, beta has to correct both 0 and 1.
    def good(beta):
        return all(beta[h]==beta[h^1] and
                   (beta[h]^(y(h,0)*y(h,1)))==(beta[h^2]^(y(h,0)*y(h^2,1)))
                   for h in range(4))
    assert sum(good(b) for b in product(range(2),repeat=4))==0
    # The full query remains a permutation for each target.
    for x in range(4):
        assert len({(x^a,b^(y(x^a,0)*y(a,0)*y(a,1))) for a in range(4) for b in range(2)})==8
    print('mixed-root example: honest bijections, no aligned square')

def checks():
    # Exhibit the separating database for dual words of size up to m.
    for p in [2,3,5]:
        n=9
        cnt=0
        for s in range(1,8):
            assert s+s.bit_length()-1<=n
            for _ in range(35):
                T=rng.sample(range(1<<n),s)
                c={t:rng.randrange(1,p) for t in T}
                w=T
                J=0
                while len(w)>1:
                    diff=w[0]^w[1]
                    j=diff&-diff
                    J|=j
                    w=min(([t for t in w if bool(t&j)==b] for b in (0,1)),key=len)
                assert J.bit_count()<=s.bit_length()-1
                I=sum([1<<i for i in range(n) if not y(J,i)][:s])
                for J1 in sorted([z for z in range(1<<n) if z&J==z],key=int.bit_count):
                    M=Counter()
                    for t in T:
                        M[t&J1]+=c[t]*(-1)**(int.bit_count(t&I))
                    if any(v%p for v in M.values()):
                        break
                for a in range(1<<n):
                    assert sum(c[t]*(-1)**int.bit_count((t^a)&I)
                               for t in T if not ((t^a)&J1))%p
                    cnt+=1
        print('dual isolation char',p,'cases',cnt)

if __name__=='__main__':
    check()
    tiny()
    checks()
