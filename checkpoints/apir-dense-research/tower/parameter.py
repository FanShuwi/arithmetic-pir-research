"""Degree-threshold bridge, exact tests in the opaque native field F_729."""
from itertools import product
from exact import SIZE, add, mul, neg, period, power, dot, inverse, tower

def kernel_mod3(matrix):
    a=[list(row) for row in matrix]
    n=len(a[0]); piv=[]
    for j in range(n):
        i=len(piv)
        k=next((k for k in range(i,len(a)) if a[k][j]%3),None)
        if k is None: continue
        a[i],a[k]=a[k],a[i]
        a[i]=[(v*pow(a[i][j],-1,3))%3 for v in a[i]]
        for k in range(len(a)):
            if k!=i:
                c=a[k][j]
                a[k]=[(x-c*y)%3 for x,y in zip(a[k],a[i])]
        piv.append(j)
    result=[]
    for j in range(n):
        if j in piv: continue
        v=[int(k==j) for k in range(n)]
        for i,k in enumerate(piv):
            v[k]=(-a[i][j])%3
        result.append(v)
    return result

def primitive(basis):
    dimension=len(basis)
    primes=[p for p in range(2,dimension+1)
            if dimension%p==0 and all(p%q for q in range(2,p))]
    moore=inverse([[power(x,3**u) for x in basis] for u in range(dimension)])
    def coords(x):
        conj=[power(x,3**u) for u in range(dimension)]
        return [dot(row,conj) for row in moore]
    theta=0
    for prime in primes:
        length=prime
        while dimension%(prime*length)==0: length*=prime
        cols=[coords(add(power(x,3**length),neg(x))) for x in basis]
        vs=kernel_mod3(list(zip(*cols)))
        candidate=next(z for v in vs if (z:=dot(v,basis))!=power(z,3**(length//prime)))
        theta=add(theta,candidate)
    assert period(theta)==dimension
    return theta

def run():
    elems={k:[x for x in range(SIZE) if period(x)==k] for k in (2,3)}
    total=0
    special=set()
    for x,y in product(elems[2],elems[3]):
        for db in [(x,y),(y,x)]:
            basis,_=tower(db)
            theta=primitive(basis)
            special.add(theta)
            f=add(power(theta,3),neg(theta))
            for i,r in product(range(2),repeat=2):
                l=r^i
                left=add(db[0],mul(l,db[1]))
                right=add(db[0],mul(add(f,r),db[1]))
                den=add(add(f,r),neg(l))
                assert den
                v=mul(add(right,neg(left)),power(den,SIZE-2))
                u=add(left,neg(mul(l,v)))
                assert (u,v)[i]==db[i]
                total+=1
    print("bounded-degree crossing: H=3, all degree-2/3 ordered input pairs =",2*len(elems[2])*len(elems[3]))
    print("distinct extracted degree-6 parameters:",len(special),"; two-query rational decoder checks:",total)
    print("T^3-T vanishes at all three base-field parameters; high-degree specialization denominators all nonzero")
if __name__=="__main__":
    run()
