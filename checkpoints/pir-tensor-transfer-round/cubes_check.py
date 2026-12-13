"""Exact checks for the two-position translated database simulation (CUBES).
All sampling in the tests is by exhaustive sums or exact moments with integers.
"""
from collections import Counter,defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb

def parity(x): return x.bit_count()&1
def bit(x,i): return (x>>i)&1
def mask(S): return sum(1<<s for s in S)
def show(f):  # rigorous closed interval endpoints in ten-thousandths
    return (f.numerator*10000//f.denominator,-(-f.numerator*10000//f.denominator))

def hashes(n=3,t=3):
    # A row of H is the sum of two independently chosen unit vectors.
    support=Counter()
    joint=Counter()
    total=2**n*t**(2*n)
    for indices in product(range(t),repeat=2*n):
        rows=[(1<<i)^(1<<j) for i,j in zip(indices[::2],indices[1::2])]
        images=[sum(parity(row&b)<<j for j,row in enumerate(rows)) for b in range(1<<t)]
        mult=Counter(images)
        assert len(set(mult.values()))==1
        for r in range(1<<n):
            support[mask(x^r for x in mult)]+=1
            for x,z in product(images,repeat=2):
                joint[x^r,z^r]+=1
    assert sum(support.values())==total
    for x,z in product(range(1<<n),repeat=2):
        h=(x^z).bit_count()
        predicted=F()
        for d in range(t+1):
            rho=F((t-2*d)**2,t**2)
            predicted+=F(comb(t,d),2**t)*((1-rho)/2)**h*((1+rho)/2)**(n-h)
        assert F(joint[x,z],total*4**t)==predicted/2**n
    print('two-hash maps',total,'distinct shifted images',len(support),'pair law entries',len(joint))
    return support

def patterns(a=(),k=0):
    if len(a)==6:
        yield a,k
    else:
        for i in range(k+1):
            yield from patterns(a+(i,),max(k,i+1))

def compressed(t):
    # Orbits of the six draws under all bucket permutations, with exact weights.
    from math import perm
    support=Counter()
    for a,k in patterns():
        if k>t: continue
        rows=[(1<<i)^(1<<j) for i,j in zip(a[::2],a[1::2])]
        images={sum(parity(row&b)<<j for j,row in enumerate(rows)) for b in range(1<<k)}
        for r in range(8): support[mask(x^r for x in images)]+=perm(t,k)
    assert sum(support.values())==8*t**6
    return support

def check_error(support,n=3,all_errors=True):
    laws={}
    for cell in range(1,1<<(1<<n)):
        p=F(cell.bit_count(),1<<n)
        possibilities=sum(support.values())
        outcomes=Counter()
        # 8 is the atom for a miss. Otherwise pick uniformly in the set.
        for cube,weight in support.items():
            hits=cube&cell
            if not hits: outcomes[1<<n]+=F(weight,possibilities)
            else:
                for x in range(1<<n):
                    if bit(hits,x): outcomes[x]+=F(weight,possibilities*hits.bit_count())
        assert sum(outcomes.values())==1
        laws[cell]=outcomes
        if not all_errors: continue
        for err in range(1<<(1<<n)):
            if err&~cell: continue
            a=b=c=e=f=F()
            for cube,weight in support.items():
                J=F((cube&err).bit_count(),cube.bit_count())/p
                L=F((cube&cell).bit_count(),cube.bit_count())/p
                Q=J/L if L else 1
                w=F(weight,possibilities)
                a+=w*Q
                b+=w*J
                c+=w*J*L
                e+=w*Q*(1-L)**2
                f+=w*L
            assert f==1 and b==F(err.bit_count(),cell.bit_count())
            assert a-b==b-c+e
            assert a==outcomes[1<<n]+sum(outcomes[x] for x in range(1<<n) if bit(err,x))
    if all_errors: print('nonempty cells, all choices of error set',len(laws),3**(1<<n)-1)
    return laws

def A(x,p,a):
    return bit(x,0)*bit(x,1)^bit(p,0)
def lastA(x,p,a,r,c):
    return parity(a&x)^r*c^bit(x,0)*bit(x,2)^bit(x,0)*bit(p,1)
def B(x,q,b,t):
    d=bit(x,1)*bit(x,2)^bit(q,0)
    return d,parity(b&x)^t*d^bit(x,0)*bit(x,2)^int(x==7)^bit(x,1)*bit(q,1)
def run(x,p,q,i,a,l,m):
    c=A(x,p,a)
    b=a^(1<<i)
    t=l^c^(i==1)
    d,w=B(x,q,b,t)
    r=m^d^(i==2)
    v=lastA(x,p,a,r,c)
    return (a,r,c,v),(b,t,d,w),v^w^r*c^t*d
def local(x,p,q,a,b):
    j,r,c,v=a
    k,t,d,w=b
    return (c==A(x,p,j) and lastA(x,p,j,r,c)==v, B(x,q,k,t)==(d,w))
def adaptive(laws):
    # A nonlinear two-sided example, including errors and independent private coins.
    # tab is the total mass of each cell and its subset of errors.
    tab=Counter()
    viewA=defaultdict(Counter)
    viewB=defaultdict(Counter)
    posterior=Counter()
    for i,a,l,m in product(range(3),range(8),range(2),range(2)):
        perword=[defaultdict(set) for _ in range(8)]
        for p,q in product(range(4),repeat=2):
            cells=defaultdict(list)
            for x in range(8):
                Arec,Brec,v=run(x,p,q,i,a,l,m)
                viewA[x,i][Arec,p]+=1
                viewB[x,i][Brec,q]+=1
                perword[x][Arec,Brec].add((p,q))
                cells[Arec,Brec,v].append(x)
                assert v^bit(x,i)==int(x==7)^bit(x,0)*bit(p,1)^bit(x,1)*bit(q,1)
            for (a0,b0,v),points in cells.items():
                cell=mask(points)
                assert all((x in points)==all(local(x,p,q,a0,b0)) for x in range(8))
                err=mask(x for x in points if v!=bit(x,i))
                tab[cell,err]+=len(points)
        for y in range(8):
            for (a0,b0),pairs in perword[y].items():
                possible={(p,q) for p,q in product(range(4),repeat=2) if all(local(y,p,q,a0,b0))}
                assert possible==pairs
                assert len(pairs)==len({p for p,q in pairs})*len({q for p,q in pairs})
                posterior[len(pairs)]+=1
    for x in range(8):
        for v in (viewA,viewB): assert v[x,0]==v[x,1]==v[x,2]
    total=sum(tab.values())
    old=sum(F(w*e.bit_count(),c.bit_count()) for (c,e),w in tab.items())/total
    new=sum(w*(laws[c][8]+sum(laws[c][x] for x in range(8) if bit(e,x))) for (c,e),w in tab.items())/total
    # A uniform r makes these expectations identical at every fixed actual word.
    print('adaptive actual tapes x words',total,'joint posterior sizes',sorted(posterior.items()))
    print('full TV 0, errors native and replay including misses',old,new)

def comparison(v=128,t=8*128):
    # Exact survival probability for one position per bit, and the lower bound
    # from the second moment for two. Cell fixes v raw bits.
    dist={0:F(1)}
    for _ in range(v):
        new=Counter()
        for k,x in dist.items():
            if k<t: new[k+1]+=x*F(t-k,t)
            new[k]+=x*F(k,2*t)
        dist=new
    moment=F(sum(comb(t,j)*(t*t+(t-2*j)**2)**v for j in range(t+1)),2**t*t**(2*v))
    lower=1/moment
    assert sum(dist.values())<F(1,20) and lower>F(4,5)
    print('fixed bits, parameters, one-position hit, two-position hit lower bound (in 1e-4)',v,t,show(sum(dist.values())),show(lower))

def degree():
    # The fourth-degree coefficient in F3 can be necessary. In F2 even the
    # degree-two part is independent of the true word.
    for mod in (2,3,5):
        coeff=[]
        for x in range(4):
            a=[(bit(x,0)^parity(y&3))*(bit(x,1)^parity(y&12))%mod for y in range(16)]
            for j in range(4):
                for s in range(16):
                    if bit(s,j): a[s]=(a[s]-a[s^(1<<j)])%mod
            coeff.append(a)
        if mod==2:
            assert all(len({a[s] for a in coeff})==1 for s in range(16) if s.bit_count()>=2)
        else: assert all(a[15] for a in coeff)
        print('field, four-variable coefficients',mod,[a[15] for a in coeff])

if __name__=='__main__':
    support=hashes()
    laws=check_error(support)
    adaptive(laws)
    assert compressed(3)==support
    print('t=16384, compressed six-draw orbits')
    adaptive(check_error(compressed(16384),all_errors=False))
    comparison()
    degree()
