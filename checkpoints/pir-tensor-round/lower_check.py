"""Small exact checks. No floating rank, analytic estimates or checked-in dependencies."""
from itertools import product, combinations
from collections import Counter
from fractions import Fraction

def dot(a,b,p):
    return sum(x*y for x,y in zip(a,b))%p


def add(x,y,p):
    return tuple((a+b)%p for a,b in zip(x,y))


def form(A,x,p):
    return tuple(dot(a,x,p) for a in A)


def pivots(A,p):
    piv = {}
    for i,v in enumerate(A):
        r = tuple(v)
        for j in sorted(piv):
            if r[j]:
                r = tuple((x-r[j]*y)%p for x,y in zip(r,piv[j][1]))
        if any(r):
            j = next(k for k,c in enumerate(r) if c)
            piv[j] = i,tuple((x*pow(r[j],-1,p))%p for x in r)
    return [v[0] for v in piv.values()]


def rank(A,p): return len(pivots(A,p))
def e(i,n): return tuple(int(j==i) for j in range(n))
def vectors(p,n): return product(range(p),repeat=n)


def solve(M,b,p):
    # Return any solution over a small prime field.
    W = [[*r,v] for r,v in zip(M,b)]
    rr = 0
    cols = []
    for k in range(len(M[0])):
        a = next((j for j in range(rr,len(W)) if W[j][k]),None)
        if a is None: continue
        W[rr], W[a] = W[a], W[rr]
        W[rr] = [(x*pow(W[rr][k],-1,p))%p for x in W[rr]]
        for j in range(len(W)):
            if j!=rr:
                W[j] = [(x-W[j][k]*y)%p for x,y in zip(W[j],W[rr])]
        cols.append(k)
        rr += 1
    if any(w[-1] for w in W[rr:]): return None
    x = [0]*len(M[0])
    for j,k in enumerate(cols): x[k] = W[j][-1]
    assert form(M,x,p)==tuple(b)
    return x


def block(A,R,C):
    return [[A[i][j] for j in C] for i in R]


def complete(A,p):
    n = len(A)
    for r in range(n//2,-1,-1):
        for R in combinations(range(n),r):
            for C in combinations([i for i in range(n) if i not in R],r):
                M = block(A,R,C)
                if rank(M,p)!=r: continue
                X = [i for i in range(n) if i not in R+C]
                B = [list(x) for x in A]
                for j in X:
                    x = solve(M,[A[k][j] for k in R],p) if r else []
                    for i in X:
                        w = dot([A[i][k] for k in C],x,p)
                        if i!=j: assert B[i][j]==w
                        else: B[j][j] = w
                assert rank(B,p)<=5*r
                return B,r


def check_sign():
    p,n=3,4
    count = changed = direct = nonzero = 0
    hist=Counter()
    for packed in vectors(p,n*(n-1)//2):
        A = [[0]*n for _ in range(n)]
        for (i,j),a in zip(combinations(range(n),2),packed):
            A[i][j]=A[j][i]=a
        B,r = complete(A,p)
        hist[r]+=1
        for i in range(n):
            M=[list(x) for x in B]
            w=solve(M,e(i,n),p)
            a0=1
            if w is not None and w[i]==0:
                a0=0
                direct+=1
            elif rank(M,p)>rank([v for j,v in enumerate(M) if j!=i],p):
                w=solve(M,e(i,n),p)
                assert w and w[i]
                M[i][i]=(M[i][i]-pow(w[i],-1,p))%p
                changed+=1
            cols = [j for j in range(n) if j!=i]
            basis = [cols[k] for k in pivots([M[j] for j in cols],p)]
            assert not a0 or len(basis)==rank(M,p)
            # Compute exact Eisenstein coefficients of the signed expectation.
            ell=tuple((packed[j]+packed[-j-1])%p for j in range(n))
            weights = [0]*3
            for x in product((-1,1),repeat=n):
                weights[(dot(ell,x,p)+2*dot(x,form(A,x,p),p))%p] += x[i]
            a,b=weights[0]-weights[2],weights[1]-weights[2]
            beta2=Fraction(a*a+b*b-a*b,4**n)
            assert beta2**2<=Fraction(5,8)**r
            count+=1
            if not beta2: continue
            nonzero+=1
            best=None
            for coeff in vectors(p,len(basis)):
                v=tuple((a0*ell[j]+dot(coeff,[M[j][k] for k in basis],p))%p for j in range(n))
                if v[i]:
                    w=sum(x!=0 for x in v)
                    if not best or w<best[0]: best=w,v,coeff
            w,v,coeff=best
            assert beta2<=Fraction(3**len(basis),4**(w-1))
            J=[j for j in range(n) if j==i or (not v[j] and j not in basis)]
            assert all((a0*ell[j]+dot(coeff,[A[j][k] for k in basis],p))%p==(v[i] if j==i else 0) for j in J)
    print('sign cube F3, disjoint ranks',dict(hist),'tests',count,'direct',direct,'diagonal edits',changed,'nonzero correlations',nonzero)


def check_native():
    p,n=5,4
    # A cubic for which the degree-three detector genuinely matters.
    # g = x0*(x1*x2 - x3) + x1*x1 + x1
    def g(x):
        a,b,c,d=x
        return (a*(b*c-d)+b*b+b)%p
    def grad(x):
        a,b,c,d=x
        return ((b*c-d)%p,(a*c+2*b+1)%p,a*b%p,-a%p)
    def T(z,u,v):
        return (z[0]*(u[1]*v[2]+u[2]*v[1])+z[1]*(u[0]*v[2]+u[2]*v[0])+z[2]*(u[0]*v[1]+u[1]*v[0]))%p
    xs=list(vectors(p,n))
    W=[x for x in xs if x[0]==0]
    assert all(T(z,e(1,n),e(2,n))==z[0] for z in xs)
    assert all(dot(grad((0,b,c,d)),(0,0,x,y),p)==0 for b,c,d,x,y in vectors(p,5))
    assert len(set(Counter(g(x) for x in xs).values()))>1
    assert len(set(Counter(g(x) for x in W).values()))>1
    total=0
    # Complete all affine representatives in the two-dimensional test:
    # u0 sees quotient, u1 is a single mixed W direction of Hessian rank one.
    for u0 in [(1,1,2,3),(1,0,0,0),(1,4,1,0)]:
        for u1 in W:
            if u1[1]*u1[2]==0: continue
            U = [tuple((a*y+b*z)%p for y,z in zip(u0,u1)) for a,b in vectors(p,2)]
            assert all(z in W or T(z,u1,u1) for z in xs)
            for i in range(n):
                mat = [add(grad(u),e(i,n),p) for u in U]
                assert rank(mat,p)==rank(mat+[e(i,n)],p)
                total+=1
    print('native F5 cubic coset/probe tests',total)


def char2_failure():
    rows=[]
    for x,y,z in vectors(2,3):
        P=(x*y+x*z+y*z)%2
        assert P^((x^y)&(x^z))==x
        rows.extend([(y^z,x^z,x^y),(1,1,0),(1,0,1)])
    assert rank(rows,2)==2 and rank(rows+[(1,0,0)],2)==3
    print('F2 exact recovery for 8 inputs, joint gradient rank 2, augmented rank 3')


if __name__ == '__main__':
    check_sign()
    check_native()
    char2_failure()
