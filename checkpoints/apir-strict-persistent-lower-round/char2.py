"""Binary tests of the oriented pivot spaces and exact threshold arithmetic."""
from auxiliary import independent
from random import Random


def select(rows,mask):
    ans=0
    for i,x in enumerate(rows):
        if (mask>>i)&1: ans^=x
    return ans


def checks(p,h,e,rng):
    g=103
    bits=(1<<g)-1
    M=[rng.getrandbits(2*g) for _ in range(p)]
    K=[rng.getrandbits(2*g) for _ in range(h)]
    Z=[rng.getrandbits(g) for _ in range(e)]
    def det(x,y): return ((x&(y>>g))^(y&(x>>g)))&bits
    def corr(m,z): return m&z&bits  # JC=(M1,0) in characteristic two.
    dim1=p*h+p*(p+1)//2*e
    dim2=h*(h-1)//2+p*h*e
    first=[det(m,x) for m in M for x in K]
    for i,m in enumerate(M):
        for j,n in enumerate(M[:i+1]):
            for z in Z:
                v=det(m,corr(n,z))
                if i!=j: v^=det(n,corr(m,z))
                first.append(v)
    second=[det(x,y) for i,x in enumerate(K) for y in K[:i]]
    second.extend(det(x,corr(m,z)) for x in K for m in M for z in Z)
    assert len(first)==dim1 and len(second)==dim2
    d1,d2=len(independent(first)),len(independent(second))
    for _ in range(300):
        m=select(M,rng.randrange(1<<p))
        def k():
            return select(K,rng.randrange(1<<h))^corr(m,select(Z,rng.randrange(1<<e)))
        x,y=k(),k()
        first.append(det(m,x))
        second.append(det(x,y))
    assert len(independent(first))==d1 and len(independent(second))==d2
    return d1,d2


def budgets():
    cases=0
    for t in range(2,100,2):
        for d in range(1,105):
            N=t*d
            S=2*N-d
            C=2*(t+d)
            assert C*C>=16*N
            if d*d>=N:
                B=2*N-S
                assert C*B==2*(B*B+N)
                cases+=1
            if t==d: assert C*C==16*N
            if t==2: assert S*2==3*N and C==N+4
    return cases


if __name__=='__main__':
    rng=Random(1341)
    for p,h,e in [(1,0,2),(2,2,3),(3,2,4),(3,4,5),(5,3,4)]:
        print("p,H,E and observed ranks",p,h,e,checks(p,h,e,rng))
    print("rectangles attaining second branch",budgets())
