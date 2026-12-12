"""Split auxiliary algebra over F16. Use only F4-generated node data.
No call to an abstract finite-field package. The bit labels here are for
a reference implementation of arithmetic, NOT available to the protocol.
"""
from pathlib import Path
import sys
from functools import lru_cache
from itertools import product

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"apir-two-front-round"/"upper"))
from check import K
from resolvent import Series


class Quad:
    """F16[T]/(T^2+T+d). A native element embeds by the constant coefficient."""
    p=2
    def __init__(self,F,d):
        self.F=F
        self.d=d
    def add(self,*x):
        ans=0
        for a in x:ans^=a
        return ans
    def neg(self,a):
        return a
    @lru_cache(None)
    def mul(self,x,y):
        F=self.F
        a,b=x%16,x//16
        r,s=y%16,y//16
        bs=F.mul(b,s)
        return (F.mul(a,r)^F.mul(self.d,bs))+16*(F.mul(b,r)^F.mul(a,s)^bs)
    def power(self,x,n):
        out=1
        for _ in range(n):out=self.mul(out,x)
        return out
    def unit(self,x):
        a,b=x%16,x//16
        return bool(self.add(self.F.mul(a,a),self.F.mul(a,b),
                             self.F.mul(self.d,self.F.mul(b,b))))
    def matvec(self,A,b):
        return [self.add(*(self.mul(a,y) for a,y in zip(row,b))) for row in A]
    def inverse(self,M):
        # Compute the full scalar system, not a ring solve requiring
        # pivots in a potentially reducible quotient.
        size=len(M)
        full=[[self.mul(M[i][j],e)//s%16 for j in range(size) for e in [1,16]]
              for i in range(size) for s in [1,16]]
        A=self.F.inverse(full)
        ans=[[A[2*i][2*j]+16*A[2*i+1][2*j] for j in range(size)] for i in range(size)]
        for j in range(size):
            assert self.matvec(M,[a[j] for a in ans])==[int(i==j) for i in range(size)]
        return ans
    def roots(self):
        return [r for r in range(16) if self.F.mul(r,r)^r^self.d==0]


def main():
    f=K(2,[1,1,0,0])
    assert len({f.power(2,i) for i in range(15)})==15
    g=f.power(2,5)
    B=[0,1,g,g^1]
    assert sorted(B)==[i for i in range(16) if f.power(i,4)==i]
    nodes=tuple(x+16*y for y in B for x in B)
    # Using an irreducible polynomial over the prime field alone need not work.
    wrong=Quad(f,1)
    assert g in wrong.roots() and not wrong.unit(nodes[2]^nodes[4])
    assert wrong.mul(nodes[2]^nodes[4],nodes[3]^nodes[4])==0
    print("base polynomial fails / equal residues",g,wrong.roots(),[2,4])
    A=Quad(f,g)
    roots=A.roots()
    assert len(roots)==2 and not set(roots)&set(B)
    assert A.mul(16+roots[0],16+roots[1])==0
    assert all(A.unit(x^y) for x in nodes for y in nodes if x!=y)
    print("admissible d / native roots / nonzero ordered unit differences",A.d,roots,len(nodes)*15)
    s=Series(A,nodes[:8])
    # A complete 8-record *functional* instance. For each exact raw mask tested,
    # address the left by u,Y and the right by alpha,beta. Never give u to right.
    # This is a tiny terminal-only check, without the early block reduction.
    db=(0,1,2,4,7,11,12,15)
    assert any(t not in B for t in db)
    recipes={S:tuple(A.add(*(db[x^T] for T in range(8) if T&S==T))
                     for x in range(8)) for S in range(1,8)}
    pats={S:tuple(i for i in range(3) if S>>i&1) for S in recipes}
    def bits(k):return tuple(k>>i&1 for i in range(3))
    def shifted(u,alpha,raw):
        return tuple(tuple(v^(b*(u==j)) for j,v in enumerate(pad))
                     for b,pad in zip(bits(alpha),raw))
    def left(u,Y):
        return A.add(db[u],*(s.left(u,[Y[i] for i in pat],recipes[S])
                            for S,pat in pats.items()))%16
    def right(alpha,raw):
        ans=[0]*3
        for S,pat in pats.items():
            a=s.right([bits(alpha)[i] for i in pat],[raw[i] for i in pat],recipes[S])
            for j,c in enumerate(a):ans[j]^=c
        return tuple(z for c in ans for z in (c%16,c//16))
    checked=0
    shortcut=0
    for rawbits in [0,1,0x0001fe,0x112233,0xfabcde,0xffffff]:
        raw=tuple(tuple(rawbits>>(8*i+j)&1 for j in range(8)) for i in range(3))
        for alpha in range(8):
            R=right(alpha,raw)
            for i in range(8):
                u=i^alpha
                Y=shifted(u,alpha,raw)
                assert shifted(u,i^u,Y)==raw
                L=left(u,Y)
                Rf=tuple(a+16*b for a,b in zip(R[::2],R[1::2]))
                val=L^(s.eval(Rf,nodes[u])%16)
                assert val==db[i]
                shortcut+=int((L^(s.eval(R[::2],nodes[u])%16))!=db[i])
                checked+=1
    assert shortcut
    print("honest i,alpha,pad tapes / false project-before-evaluation shortcut errors",checked,shortcut)
    # Second check exercises H>p, repeated labels, non-prime-native data
    # and the 16-node capacity of this particular two-dimensional K-algebra.
    u=Series(A,nodes)
    table=tuple((7*i+3*i*i+2)%16 for i in range(16))
    count=0
    for b0,b1 in product([0,1],repeat=2):
        names=(0,1,1,0,1)
        h=[(b0,b1)[j] for j in names]
        pads=[tuple(((j+3)*(a+2)+a//2)%2 for a in range(16)) for j in names]
        R=u.right(h,pads,table)
        for k,z in enumerate(nodes):
            Y=[tuple(a^(x*(k==c)) for c,a in enumerate(beta)) for x,beta in zip(h,pads)]
            v=u.left(k,Y,table)^u.eval(R,z)
            assert v==table[k]*int(all(h))
            count+=1
    print("full-ring repeated-label checks",count)


if __name__=='__main__':
    main()
