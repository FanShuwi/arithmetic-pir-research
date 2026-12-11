"""Independent direct linear-system check for a formally shifted small ternary row polynomial."""
from itertools import product
from math import comb, prod


def weight(i):
    s = 0
    while i:
        i, d = divmod(i, 3)
        s += d
    return s


def coeff(beta, gamma, b):
    return prod(comb(v, e) * k**(v-e) for v, e, k in zip(beta,gamma,b)) % 3 if all(v >= e for v,e in zip(beta,gamma)) else 0


def normalize_constraints(E, endpoints, n):
    rows = {}
    for v, val in zip(E, endpoints):
        a = [x % 3 for x in v] + [val % 3]
        for i in sorted(rows):
            if a[i]:
                c = a[i]
                a = [(x-c*y) % 3 for x,y in zip(a, rows[i])]
        i = next((j for j in range(n) if a[j]), None)
        if i is None:
            if a[-1]:
                return None
            continue
        rows[i] = [(k * a[i]) % 3 for k in a]
    sol = [0] * n
    for i in sorted(rows, reverse=True):
        row = rows[i]
        sol[i] = (row[-1] - sum(x*y for x,y in zip(row,sol)))%3
    return sol


def solve(D,h,max_degree):
    betas = [v for v in product(range(max_degree+1), repeat=D) if sum(v) <= max_degree]
    gammas = [v for v in betas if weight(sum(v)) < h]
    bs = list(product(range(3),repeat=D))
    eq = []
    values = []
    for b in bs:
        for gamma in gammas:
            eq.append([coeff(beta,gamma,b) for beta in betas])
            values.append(prod(b) if not any(gamma) else 0)
    sol = normalize_constraints(eq,values,len(betas))
    if sol is None:
        return None
    assert all(sum(x*y for x,y in zip(row,sol)) % 3 == val % 3 for row,val in zip(eq,values))
    # Direct binomial expansion and pointwise formal coefficient check
    for b in bs:
        for gamma in betas:
            a = sum(k*coeff(beta,gamma,b) for beta,k in zip(betas,sol) if k) % 3
            if not any(gamma):
                assert a == prod(b) % 3
            elif weight(sum(gamma)) < h:
                assert a == 0
    return {beta:k for beta,k in zip(betas,sol) if k}


if __name__ == '__main__':
    for D,h,tries in ((1,2,(2,5,6,7,8)), (2,2,(2,6,8,12,16,20,26))):
        for q in tries:
            S = solve(D,h,q)
            if S is not None:
                e = max(sum(weight(v) for v in M) for M in S)
                print('D,h,degree bound,entry weight:',D,h,q,e,'solution terms',S)
                break
            print('inconsistent exact ternary translate constraints for D,h,Q:',D,h,q)
        assert S

    P = solve(2,2,8)
    # Encode F_9 with i^2=-1, and monitor both coordinates, before projection.
    def add(x,y):
        return (x%3+y%3)%3 + 3*((x//3+y//3)%3)
    def scale(a,x):
        return (a*(x%3))%3 + 3*((a*(x//3))%3)
    def mul(x,y):
        return (x%3*(y%3)-x//3*(y//3))%3 + 3*((x%3*(y//3)+x//3*(y%3))%3)
    def power(x,k):
        val=1
        for j in range(k): val=mul(val,x)
        return val
    groups=(1,1,3,3)
    def F(mask,ys,extensions):
        lam=[(mask>>i)&1 for i in range(4)]
        al=0
        for i,g in enumerate(groups): al=add(al,scale(1-lam[i],g))
        xi=[]
        for j,y in enumerate(ys):
            zeta=0
            for i,g in enumerate(groups):
                zeta=add(zeta,scale(y-extensions[j][i],g))
            xi.append(add(scale(y,al),scale(-1,zeta)))
        out=prod(ys)%3 if mask==15 else 0
        for (v,w),b in P.items():
            out=add(out,scale(b,mul(power(al,8-v-w),mul(power(xi[0],v),power(xi[1],w)))))
        return out
    count=0
    for b in product(range(3),repeat=2):
        for code in range(15):
            ext=[[(code* (7+i*j)+i*i+2*j) % 3 for i in range(4)] for j in range(2)]
            raw=[F(mask,b,ext) for mask in range(16)]
            co=raw[:]
            for i in range(4):
                for mask in range(16):
                    if mask>>i&1: co[mask]=add(co[mask],scale(-1,co[mask^(1<<i)]))
            assert all(not z or i.bit_count()<=2 for i,z in enumerate(co))
            for u in product((0,1),repeat=2):
                for mask in range(16):
                    b2=[(y+v)%3 for y,v in zip(b,u)]
                    e2=[[(z+u[j]*((mask>>i)&1))%3 for i,z in enumerate(row)] for j,row in enumerate(ext)]
                    difference=add(F(mask,b2,e2),scale(-1,raw[mask]))
                    assert difference==((prod(b2)-prod(b))%3 if mask==15 else 0)
                    count+=1
    print('Genuine four-block, two-trit, h=2 projection: max lambda-degree <=2, both K coordinates checked; shifts:',count)
