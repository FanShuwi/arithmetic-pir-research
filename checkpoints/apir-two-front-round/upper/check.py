"""Native-message checks. Python >=3.10, standard library only, run without -O."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product
from math import comb, prod


class K:
    """Power basis, entries encoded little endian in base p."""
    def __init__(self,p,polynomial):
        self.p=p
        self.m=len(polynomial)
        self.size=p**self.m
        self.poly=polynomial

    @lru_cache(None)
    def digits(self,x):
        return tuple(x//(self.p**i)%self.p for i in range(self.m))

    def pack(self,v):
        return sum((x%self.p)*self.p**i for i,x in enumerate(v))

    def add(self,*xs):
        return self.pack(map(sum,zip(*(self.digits(x) for x in xs))))

    def neg(self,x):
        return self.pack(-t for t in self.digits(x))

    @lru_cache(2**16)
    def mul(self,x,y):
        r=[0]*(2*self.m-1)
        for i,u in enumerate(self.digits(x)):
            for j,v in enumerate(self.digits(y)):
                r[i+j]+=u*v
        for i in range(2*self.m-2,self.m-1,-1):
            for j,c in enumerate(self.poly):
                r[i-self.m+j]-=r[i]*c
        return self.pack(r[:self.m])

    def power(self,x,k):
        y=1
        while k:
            if k&1:
                y=self.mul(y,x)
            x=self.mul(x,x)
            k>>=1
        return y

    def matvec(self,A,b):
        return [self.add(*(self.mul(x,y) for x,y in zip(row,b))) for row in A]

    def inverse(self,A):
        n=len(A)
        rows=[row+[int(i==j) for j in range(n)] for i,row in enumerate(A)]
        for i in range(n):
            h=next(j for j in range(i,n) if rows[j][i])
            rows[h],rows[i]=rows[i],rows[h]
            f=self.power(rows[i][i],self.size-2)
            rows[i]=[self.mul(f,x) for x in rows[i]]
            assert rows[i][i]==1
            for j in range(n):
                if i!=j:
                    c=self.neg(rows[j][i])
                    rows[j]=[self.add(x,self.mul(c,y)) for x,y in zip(rows[j],rows[i])]
        assert all(v==int(i==j) for i,row in enumerate(rows)
                   for j,v in enumerate(row[:n]))
        return [row[n:] for row in rows]

    def verify(self):
        # Prime dimension m here. The polynomial divides X^(p^m)-X
        # and has no linear factors, so it is irreducible.
        assert self.m in [2,3,11]
        p=self.p
        assert self.power(p,self.size)==p
        for x in range(p):
            assert (x**self.m+sum(c*x**i for i,c in enumerate(self.poly)))%p


def solve(A,p):
    a=[r[:] for r in A]
    n=len(a[0])-1
    piv=[]
    for j in range(n):
        k=len(piv)
        r=next((i for i in range(k,len(a)) if a[i][j]%p),None)
        if r is None:continue
        a[k],a[r]=a[r],a[k]
        inv=pow(a[k][j],-1,p)
        a[k]=[inv*t%p for t in a[k]]
        for i,row in enumerate(a):
            if i!=k and row[j]%p:
                a[i]=[(x-row[j]*y)%p for x,y in zip(row,a[k])]
        piv.append(j)
    ans=[0]*n
    for i,j in enumerate(piv):
        ans[j]=a[i][-1]
    assert all((sum(x*y for x,y in zip(r,ans))-r[-1])%p==0 for r in A)
    return ans,len(piv)


def digit(x,p):
    return x%p+digit(x//p,p) if x else 0


def gapcheck():
    # One hidden blank filled with a repeated trit, three decoder digits.
    # Degree cap 26. Interpolate on all ternary triples.
    p=3
    ex=list(product(range(3),repeat=3))
    A=[[prod(x**d for x,d in zip(u,v))%3 for v in ex]+
       [next((c for c in range(3) if u.count(c)>=2),0)] for u in ex]
    c,_=solve(A,p)
    fill={i+3*j+9*k:z for (i,j,k),z in zip(ex,c) if z}
    for x in range(p):
        assert sum(z*x**j for j,z in fill.items())%p==x
        for l in [1,3,9]:
            assert sum(z*comb(j,l)*x**(j-l) for j,z in fill.items() if j>=l)%p==0
    # Full four-letter system for b=2, m=3. Check every forbidden
    # coefficient at all 81 prime centers independently by binomial expansion.
    words=[u for u in product((0,1,3,9),repeat=4) if u.count(0)<=1]
    A=[[1]*len(words)+[1]]
    for pat in product((0,1,3,9),repeat=4):
        if digit(sum(pat),p)!=1:continue
        A.append([int(all(not a or a==x for a,x in zip(pat,u))) for u in words]+[0])
    weights,r=solve(A,p)
    polynomial=Counter()
    for u,c in zip(words,weights):
        if not c:continue
        for expo,z in (fill if 0 in u else {0:1}).items():
            polynomial[tuple(27*a if a else expo for a in u)]+=c*z
    polynomial={g:v%3 for g,v in polynomial.items() if v%3}
    assert max(map(sum,polynomial))<3**7
    seen=set()
    for g in polynomial:
        for j,h in enumerate(g):
            for a in (1,3,9,27,81,243):
                if h>=a and comb(h,a)%p:
                    seen.add((j,a))
    for x in product(range(3),repeat=4):
        assert (sum(z*prod(pow(u,v,p) for u,v in zip(x,g))
                    for g,z in polynomial.items())-prod(x))%p==0
        for j,a in seen:
            assert sum(z*comb(g[j],a)*prod(pow(u,v-(a if k==j else 0),p)
                        for k,(u,v) in enumerate(zip(x,g)))
                       for g,z in polynomial.items() if g[j]>=a)%p==0
    print('prime-gap p=3,H=4,b=2: words/rank/nonzero words/terms/centers/tested errors',
          len(words),r,sum(bool(c) for c in weights),len(polynomial),81,81*len(seen))
    # Separately check the signed moment against all required powers
    # and all linear tests for r=3,b=2. Smaller constants than in the theorem.
    k=K(3,[1,2,0])
    k.verify()
    keys=[(0,0)]+[(d,j) for d in range(1,27) if digit(d,3)>=2 for j in range(7)]
    data={u:0 for u in keys}
    for v in product((1,-1),repeat=6):
        z=k.pack([(2-v[j]-v[j+1]) for j in range(0,6,2)])
        assert k.power(z,26)==int(v!=(1,)*6)
        for d,j in keys:
            m=((-prod(v))*(1 if j==0 else v[j-1]))%3
            data[d,j]=k.add(data[d,j],k.mul(m,k.power(z,26-d)))
    assert data[0,0]==1 and not any(x for u,x in data.items() if u!=(0,0))
    print('digit moments p=3,r=3,b=2: normalization + vanishing tests',len(keys))


def late_and_pack():
    # n=2. One late pass on the full support. Skip unused empty-set masks.
    # Every nonconstant monomial is padded with a repeated letter to H=3.
    k=K(3,[1,0]); k.verify()
    def vec(j):
        return tuple(1-2*((j>>h)&1) for h in (0,1))
    def char(j,h):
        return 1-2*((j&h).bit_count()&1)
    def z(i):
        return k.pack(vec(i))
    M=[[k.power(z(i),h) for i in range(4)] for h in range(4)]
    mu=k.matvec(k.inverse(M),[0,0,0,1])
    assert k.matvec(M,mu)==[0,0,0,1]
    # z^3 is affine on signs, so a positive first-order test that
    # kills exponent zero would contradict the normalization.
    assert all(k.power(z(i),3)==k.pack((vec(i)[0],-vec(i)[1])) for i in range(4))

    def left(u,y):
        coeff=1
        for pos in ((0,0,0),(1,1,1),(0,1,1)):
            for tau in range(4):
                q=mu[u^tau]
                for gamma in pos:
                    q=k.mul(q,k.pack([vec(tau)[h]*y[2*h+gamma] for h in range(2)]))
                coeff+=q%3
        return coeff*char(3,u)%3

    def translated(u,alpha,b):
        return tuple((b[2*h+j]+vec(u)[h]*((alpha>>j)&1))%3
                     for h in range(2) for j in range(2))

    def right(alpha,b):
        # Virtual signs, raw tape held fixed. Use the first three
        # Fourier coefficients only, never the actual u.
        f=[left(x,translated(x,alpha,b)) for x in range(4)]
        c=[sum(y*char(j,x) for x,y in enumerate(f))%3 for j in range(4)]
        assert c[3]==char(3,alpha)%3
        # 1/4=1 mod 3. Coefficients on the four original columns.
        return [[(char(j,alpha)*char(j,r)-c[j]*char(3,r))%3 for r in range(4)]
                for j in range(3)]

    # GF(3^11), g=X. Validate the Moore solver, no log table required.
    F=K(3,[2,0,1]+[0]*8); F.verify()
    g=3
    assert all(F.power(g,3**j)!=g for j in range(1,11))
    moore=[[F.power(g,j*3**h) for j in range(11)] for h in range(11)]
    inv=F.inverse(moore)
    def message(role,h,b):
        bits=[role,h%2,h//2]+[x for a in b for x in (a%2,a//2)]
        y=F.pack(bits)
        return (g,y)
    def raw(msg):
        x=msg[1]
        wk=F.matvec(inv,[F.power(x,3**h) for h in range(11)])
        assert set(wk)<={0,1}
        return wk[0],wk[1]+2*wk[2],tuple(wk[j]+2*wk[j+1] for j in range(3,11,2))
    def answer(msg):
        role,h,b=raw(msg)
        if role==1:return right(h,b)
        return [[left(h,b)*char(3,j)%3 for j in range(4)],[0]*4,[0]*4]
    addr={(role,h,b):message(role,h,b) for role in range(2)
          for h in range(4) for b in product(range(3),repeat=4)}
    assert all(raw(v)==key for key,v in addr.items())
    answer_table={v:answer(v) for v in addr.values()}
    marg=[]
    seeds=list(product(range(4),product(range(3),repeat=4)))
    db=[100,240,571,36035]
    edges=0
    for i in range(4):
        ml,mr=Counter(),Counter()
        for alpha,b in seeds:
            u=alpha^i
            L=addr[0,u,translated(u,alpha,b)]
            R=addr[1,alpha,b]
            ml[L]+=1;mr[R]+=1
            out=[(answer_table[L][0][r]+sum(char(j,u)*answer_table[R][j][r]
                  for j in range(3)))%3 for r in range(4)]
            assert out==[int(r==i) for r in range(4)]
            assert F.add(*(F.mul(x,y) for x,y in zip(out,db)))==db[i]
            edges+=1
        marg.append((ml,mr))
    assert all(z==marg[0] for z in marg)
    print('Walsh late H=p=3: complete edges / columns / packed addresses / equal marginals',
          edges,edges*4,len(answer_table),[len(c) for c in marg[0]])
    # Exact small cap, every accepted product symbol is uniform,
    # plus marker accounting. For this illustration one native proposal
    # and two fair-bit proposals per mask.
    post=Counter(x if x<3 else y if y<3 else -1 for x,y in product(range(4),repeat=2))
    assert [post[j] for j in (-1,0,1,2)]==[1,5,5,5]
    # Prime degree 11, all and only the three base elements fail.
    tot=F.size*16**4
    failure=tot-(F.size-3)*15**4
    mark0=[(0,0)]*4
    marki=[(0,j) for j in range(4)]
    def tv_num(v):
        return max(failure*int(x!=y) for x in v for y in v)
    assert (tv_num(mark0),tv_num(marki))==(0,failure)
    print('illustrative short-cap marker failure numerator/denominator',failure,tot)


def binary():
    # H=3, t=2. Test the finite difference including zero alpha and
    # all six ordered old-label words with both types of letter.
    k=K(2,[1,1]); k.verify()
    cases=0
    for word in product((0,1),repeat=3):
        if len(set(word))!=2:continue
        for matching in range(4):
            lam=lambda u:int(matching&u==u)
            alpha=k.pack([1-lam(1),1-lam(2)])
            assert k.power(alpha,3)==1-lam(3)
            def new(y):
                h=lam(3)*prod(y[u] for u in word)
                w=1
                for u in word:
                    zeta=k.pack([y[u]-y[u|1],y[u]-y[u|2]])
                    w=k.mul(w,k.add(k.mul(alpha,y[u]),zeta))
                return h^(w&1)
            for y in product((0,1),repeat=4):
                yp=tuple(x^lam(u) for u,x in enumerate(y))
                assert new(y)^new(yp)==lam(3)*(prod(y[j] for j in word)^prod(yp[j] for j in word))
                cases+=1
    print('binary late H=3: translated evaluations with shared labels',cases)


if __name__=='__main__':
    assert __debug__
    gapcheck()
    late_and_pack()
    binary()
