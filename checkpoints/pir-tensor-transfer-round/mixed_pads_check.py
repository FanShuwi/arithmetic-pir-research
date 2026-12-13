"""Frobenius and pivot checks for MIXED-PADS. Only the standard library."""
from collections import defaultdict
from itertools import product
from random import Random
from math import comb

def rank2(rows):
    piv={}
    for x in rows:
        while x:
            pos=x.bit_length()-1
            if pos in piv:x ^= piv[pos]
            else:
                piv[pos]=x
                break
    return len(piv)

def field(g,tail):
    q=2**g
    j=1; a=[]
    for _ in range(q-1):
        a.append(j)
        j*=2
        if j>=q: j ^= q+tail
    assert set(a)==set(range(1,q)) and j==1
    b={x:y for y,x in enumerate(a)}
    def mul(x,y):
        return 0 if x==0 or y==0 else a[(b[x]+b[y])%(q-1)]
    def powr(x,d):
        return 1 if d==0 else (0 if x==0 else a[b[x]*d%(q-1)])
    return mul,powr

for g,b in [(2,3),(3,3),(4,3)]:
    mul,powr=field(g,b)
    q=1<<g
    def block(x,y):
        yvals=[powr(y,j) for j in range(1,q)]
        arr=[mul(powr(x,i),k) for i in range(1,q) for k in yvals]
        return sum(x<<(g*k) for k,x in enumerate(arr))
    basis=[]
    for x,y in [(0,0),(q-1,q//2)]:
        basis.append([block(x,y)^block(x^i,y)^block(x,y^j)^block(x^i,y^j)
                      for i,j in product(range(1,q),repeat=2)])
    assert all(rank2(a)==(q-1)**2 for a in basis)
    assert rank2(basis[0]+basis[1])==(q-1)**2
    print("q",q,"same mixed binary rank",rank2(basis[0]))

s=3
h=4
g=13
q=1<<g
R=2*h*h
l=h+1
M=s*(R+l)+s-1
pwr=lambda u:1+(u-1)%(q-1)
def aliases(r,l):
    return [(j,pwr(r<<j),pwr(l<<j)) for j in range(g)
            if max(pwr(r<<j),pwr(l<<j))<=M]
assert aliases(R,l)==[(0,32,5),(1,64,10)]
assert (11,8,1) in aliases(R,4)
print('usable conjugates',aliases(R,l),'when both even',aliases(R,4))

mul,powr=field(g,27) # X^13 + X^4 + X^3 + X + 1
rng=Random(9283)
def toggler(m,k):
    if k in m:m.remove(k)
    else:m.add(k)
def greedy(i=0,j=0):
    if i==s:return set()
    if j==s:return {frozenset()}
    no,yes=greedy(i+1,j),greedy(i,j+1)
    return no ^ {z|{i*s+j} for z in no^yes}

def altered():
    m=greedy()
    # Add a polynomial that vanishes on every promised row/column.
    for choices in product((0,1),repeat=s):
        z=set(range(0,s*s,s+1))
        z.update(i*s+(i+2)%s for i in range(s))
        z.update(i*s+(i+1)%s for i,b in enumerate(choices) if b)
        toggler(m,frozenset(z))
    return m
def dual(m):
    n={frozenset()}
    for I in m:
        for b in product((0,1),repeat=len(I)):
            toggler(n,frozenset(i for i,z in zip(I,b) if z))
    return {frozenset(i%s*s+i//s for i in I) for I in n}
def counts(I):
    return ([sum(i//s==j for i in I) for j in range(s)],
            [sum(i%s==j for i in I) for j in range(s)])
def prod(vals):
    out=1
    for v in vals:out=mul(out,v)
    return out
def binm(n,k):
    return (k>=0 and (n<0 or (n&k)==k))

output=sorted([z for z in product(range(s),repeat=s) if sum(z)<s],key=sum)
def taylor(m,e,A):
    co=defaultdict(int)
    for I in m:
        a,b=counts(I)
        assert min(b)>=1
        if not all(binm(n-1,k) for n,k in zip(b,e)):continue
        for bits in product((0,1),repeat=len(I)):
            J=frozenset(i for i,y in zip(I,bits) if y)
            co[J]^=prod(A[k] for k in I-J)
    return {I:v for I,v in co.items() if v}

def rank(rows):
    piv={}
    for row in rows:
        r=row[:]
        for i in range(len(row)):
            if not r[i]:continue
            if i in piv:
                r=[x^mul(r[i],y) for x,y in zip(r,piv[i])]
            else:
                piv[i]=[mul(powr(r[i],q-2),x) for x in r]
                break
    return len(piv)
def trial(m,special=False):
    A=[rng.randrange(2 if special else q) for i in range(s*s)]
    u=[rng.randrange(q) for j in range(s)]
    C=[rng.randrange(1,q) for i in range(s*s)]
    # One extra arbitrary frozen coefficient, plus the whole true doubling orbit.
    noise=rng.randrange(1,q)
    tay=[taylor(m,e,A) for e in output]
    choose=lambda f: min(f,key=lambda I:(-len(I),sorted(I)))
    chosen=[choose(fi) for fi in tay]
    db=[]
    for e,I in zip(output,chosen):
        a,b=counts(I)
        db.append([R*x+l*y+z for x,y,z in zip(a,b,e)])
    assert len(set(map(tuple,db)))==len(output)
    # Compute the full coefficients in a common scale c, with orbit entries
    # (c*C_ij)^(2^j). This includes all lower degrees, not only the leading test.
    mat=[[defaultdict(int) for _ in output] for _ in db]
    for I in m:
        a,b=counts(I)
        options=[]
        for i in I:
            opts=([(0,0,0,A[i])] if A[i] else [])+[
                  (r,t,1<<j,powr(C[i],1<<j)) for j,r,t in aliases(R,l)]
            if i==1:opts.append((3,1,0,noise))
            options.append(opts)
        for values in product(*options):
            d=sum(v[2] for v in values)
            if d>max(map(len,chosen)):continue
            z=[0]*s; w=[0]*s
            for i,v in zip(I,values):
                z[i//s]+=v[0]
                w[i%s]+=v[1]
            scalar=prod(v[3] for v in values)
            for j,ds in enumerate(db):
                if d>len(chosen[j]) or any(t+r>D for t,r,D in zip(z,w,ds)):continue
                for k,e in enumerate(output):
                    val=scalar
                    for i in range(s):
                        rest=ds[i]-w[i]-e[i]
                        if not (binm(ds[i],rest) and binm(a[i]-1,rest-z[i])
                                and binm(b[i]-1,e[i])):
                            val=0;break
                        val=mul(val,powr(u[i],rest-z[i]))
                    if val: mat[j][k][d]^=val
    for j,(e,I) in enumerate(zip(output,chosen)):
        d=len(I)
        # Independent diagonal. A smaller Taylor monomial may contribute via
        # doubled exponents. Only the specific squarefree coefficient is unique.
        expected=0
        naive=0
        for J,v in tay[j].items():
            if counts(J)==counts(I): naive^=mul(v,prod(C[i] for i in J))
            if len(J)>d or 2*len(J)<d: continue
            for ex in product((1,2),repeat=len(J)):
                if sum(ex)!=d:continue
                expanded=[i for i,k in zip(J,ex) for _ in range(k)]
                if counts(expanded)==counts(I):
                    expected^=mul(v,prod(C[i] for i in expanded))
        if naive!=expected and not j: print('squarefree sum alone is wrong',naive,'vs',expected)
        assert mat[j][j][d]==expected and expected
        assert all(k==j or sum(o)<sum(e) or not mat[j][k][d] for k,o in enumerate(output))
    def evaluate(pol,x):
        val=0
        for d,c in pol.items():val^=mul(c,powr(x,d))
        return val
    ranks=[rank([[evaluate(p,x) for p in row] for row in mat]) for x in (0,1,29)]
    assert ranks[-1]==len(output)
    print('degree',max(map(len,m)),'binary constants',special,'top',list(map(len,chosen)),'ranks',ranks)
for ex,f in enumerate([greedy(),dual(greedy()),altered(),dual(altered())]):
    trial(f,ex%2==0)
