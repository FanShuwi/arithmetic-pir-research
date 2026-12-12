"""Concrete composition test. Truth tables in the point, fixed rows Y.
This checks a sample of row assignments, not the general degree bounds.
Run from the checkpoint: python3 -B compose.py
"""
from itertools import combinations
from functools import cache
from random import Random
from fibers import flags, bit, join
from local.verify import unpack


def prodf(bits,unit):
    for b in bits:
        unit &= b
    return unit


@cache
def grouped_ans(d,b,q):
    _,f = unpack(d,b,q)
    groups = {}
    for w in f:
        groups.setdefault(w[0],[]).append(sum(mask << (j*(d+b)) for j,mask in enumerate(w[1:])))
    return groups


@cache
def axes(m):
    # Bit j of a table is its value at point j.
    out=[]
    for i in range(m):
        z=1<<i
        ones=(1<<z)-1
        t=ones<<z
        while 2*z<(1<<m):
            t|=t<<(2*z)
            z*=2
        out.append(t)
    return out


def degree(tab,m):
    # ANF by subset zeta transformation on the packed truth vector.
    for i,c in enumerate(axes(m)):
        tab^=(tab<<(1<<i)) & c
    return max((j.bit_count() for j in range(1<<m) if tab>>j&1),default=-1)


def project(y,cols):
    return sum(((y>>j)&1)<<i for i,j in enumerate(cols))


def evaluate(X,Y,mu,q,one,zero_indicator):
    """X gives truth vectors in ambient point variables. Y are row assignments.
    First len(Y) columns are the distinguished v components, then positions mu.
    """
    def mul(indices):
        return prodf((X[i] for i in indices),one)

    def primitive(I,U,s):
        d=len(I)
        cols=I+U
        data=tuple(project(Y[i],cols) for i in I)
        if d==1:
            out=mul(U) if data[0]&1 else 0
            for k in range(1+len(cols)//2,1+len(cols)):
                for S in combinations(range(len(cols)),k):
                    if all(data[0]>>j&1 for j in S):
                        out ^= prodf((X[c]^(one if data[0]>>j&1 else 0)
                                      for j,c in enumerate(cols) if j not in S),one)
            return out
        out=0
        missing=~sum(v<<(j*len(cols)) for j,v in enumerate(data))
        for mask,terms in grouped_ans(d,len(U),s).items():
            if sum(not (v & missing) for v in terms) & 1:
                out ^= mul(c for j,c in enumerate(cols) if mask>>j&1)
        return out

    def packet(I,U,s):
        d=len(I)
        if not d:
            return mul(U)
        if d==1 or (d==2 and s<=1) or (d==3 and not s):
            b=2+2*s if d==1 else 3+2*s if d==2 else 4
            assert b<=len(U)
            return primitive(I,U[:b],s) & mul(U[b:])
        if d>3:
            n,l,r,c=3,4,(4*(d-3)+2)//3,3
        elif d==3 and s==1:
            n,l,r,c=2,3,2,2
        else:
            n,l,r,c=1,2,2*(d-1),2
        b=l+r+c*s
        assert b<=len(U)
        pool=U[l+r:b]
        out=prev=0
        for j in range(s+1):
            left=packet(I[:n],U[:l]+pool[:c*j],j)
            right=packet(I[n:],U[l:l+r]+pool[c*j:],s-j)
            change=left^(prev & mul(pool[c*(j-1):c*j]) if j else 0)
            out ^= change & right
            prev=left
        return out & mul(U[b:])

    out=0
    for p in range(q+1 if zero_indicator else 1):
        for C in combinations(mu,len(mu)-p):
            out ^= packet(tuple(range(len(Y))),C,q-p)
    return out


def pool_test(rng,d,q):
    b=(4*d+2)//3+3*q
    m=d+b
    X=axes(m)
    mu=tuple(range(d,m))
    one=(1<<(1<<m))-1
    Y=tuple(rng.randrange(1<<m)|(1<<k) for k in range(d))
    for zero in (True,False):
        f=evaluate(X,Y,mu,q,one,zero)
        lead=prodf((X[j]^(one if zero else 0) for j in mu),one)
        assert degree(f^lead,m)<b-q
        # Repeated positions do not occur inside a subproblem but rolls
        # of the common pool change with the cut. Try concrete joint shifts.
        for _ in range(3):
            t=rng.randrange(1<<m)
            zz=tuple(y^(t if rng.randrange(2) else 0) for y in Y)
            bits=[(t>>j)&1 for j in range(m)]
            assert (f>>t)&1 == evaluate(bits,zz,mu,q,1,zero)
        print(f'pool d={d}, q={q}, b={b}, zero={zero}, fixed rows: error degree {degree(f^lead,m)}')


def homogeneous(rng,m=11,h=3,d=3):
    point=axes(m)
    one=(1<<(1<<m))-1
    top=(1<<m)-1

    @cache
    def lin(f):
        v=0
        for j in range(m):
            if f>>j & 1:
                v ^= point[j]
        return v

    plan=[]
    for path,rows,marks in flags(m,h,d):
        unmarked=tuple(v for k,v in enumerate(rows) if k not in marks)
        span=set(join(unmarked))
        extra=[]
        for u in range(1,1<<m):
            if u not in span and all(not bit(u,w) for w in path):
                extra.append(u)
                span |= {v^u for v in span}
        assert len(span)==1<<(m-len(path))
        q=h-len(path)
        b=(4*len(marks)+2)//3 + 3*q if marks else 0
        assert b<=len(extra)
        # First b extensions are L_j. All remaining equations and
        # unmarked forms define Theta. For zero marks use P itself.
        forms=tuple(rows[k] for k in marks)+tuple(extra[:b])
        theta=prodf((one^lin(g) for g in unmarked+tuple(extra[b:])),one)
        assert theta.bit_count()==1<<(len(path)+b)
        plan.append((rows,marks,forms,theta,q))

    def build(Y):
        f=1<<top if all(y&1 for y in Y) else 0
        for rows,marks,forms,theta,q in plan:
            if any(not bit(rows[j],y) for j,y in enumerate(Y) if j not in marks):
                continue
            if not marks:
                f^=theta
                continue
            X=[lin(g) for g in forms]
            data=tuple(sum(bit(g,Y[j])<<k for k,g in enumerate(forms)) for j in marks)
            mu=tuple(range(len(data),len(X)))
            f ^= theta & evaluate(X,data,mu,q,one,True)
        return f

    counts=[0,0]
    for _ in range(3):
        Y=tuple(rng.randrange(1<<m)|1 for _ in range(d))
        f=build(Y)
        assert degree(f,m)<=m-h-1
        for t in (top, rng.randrange(1<<m)|1):
            for mask in range(1<<d):
                V=tuple(y ^ (t if (mask>>j)&1 else 0) for j,y in enumerate(Y))
                g=build(V)
                assert degree(g,m)<=m-h-1
                a=((f^g)>>t)&1
                b=int(t==top) & (int(all(y&1 for y in Y))^int(all(y&1 for y in V)))
                assert a==b
                counts[b]+=1
    print('composed lowering m=11,h=3,D=3, maximum degree allowed 7; '
          f'sample endpoints with prescribed difference 0,1: {counts}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    rng=Random(120134)
    pool_test(rng,3,2)
    pool_test(rng,6,1)
    homogeneous(rng)
