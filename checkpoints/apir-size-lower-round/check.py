"""Finite calibrations only. No network or nonstandard packages."""
from collections import defaultdict, Counter, deque
from fractions import Fraction
from itertools import product
from math import factorial, prod
from random import Random


def orient(S):
    """Integral max-flow, with capacity one on a fibre-point incidence."""
    pts = sorted(S)
    if not pts:
        return {}, 0
    loads = {z: {next(i for i, a in enumerate(z) if a)} for z in pts}
    cap = ((len(pts)-1).bit_length()+1)//2
    F = defaultdict(list)
    for j, z in enumerate(pts):
        for i in range(len(z)):
            F[(i, z[:i]+z[i+1:])].append(j)
    arcs = defaultdict(dict)
    def arc(u, v, c):
        arcs[u][v] = c
        arcs[v][u] = 0
    need = 0
    for f, pts_f in F.items():
        arc('s', f, len(pts_f)-1)
        need += len(pts_f)-1
        for j in pts_f:
            arc(f, j, 1)
    for j in range(len(pts)):
        arc(j, 't', cap)
    for _ in range(need):
        Q = deque(['s'])
        prev = {'s': None}
        while Q and 't' not in prev:
            u = Q.popleft()
            for v, c in arcs[u].items():
                if c and v not in prev:
                    Q.append(v)
                    prev[v] = u
        assert 't' in prev
        v = 't'
        while v != 's':
            u = prev[v]
            arcs[u][v] -= 1
            arcs[v][u] += 1
            v = u
    for f, pts_f in F.items():
        for j in pts_f:
            if arcs[j][f]:
                loads[pts[j]].add(f[0])
    assert max(map(len, loads.values())) <= 1 + cap
    return loads, need


def ray(z, p):
    a = next((a for a in z if a), 0)
    if not a:
        return None
    return tuple((x*pow(a, -1, p)) % p for x in z)


def check_lists():
    N = 4
    for p in (2,3,5):
        points = list(product(range(p), repeat=N))
        rays = {ray(z,p) for z in points} - {None}
        L, need = orient(rays)
        L[None] = set()
        checked = 0
        for z in points:
            for i in range(N):
                w = tuple(((i == j)-x) % p for j,x in enumerate(z))
                assert i in (L[ray(z,p)] | L[ray(w,p)])
                checked += 1
        print('rays p', p, 'directions', len(rays), 'incidences', need,
              'max list incl pivot', max(map(len,L.values())), 'decompositions', checked)
    for h in (4,5):
        cube = {(1,)+v for v in product(range(2),repeat=h)}
        L, need = orient(cube)
        assert 2*need == h*len(cube)
        assert max(len(v)-1 for v in L.values()) == (h+1)//2
        print('binary cube dimension',h,'nonpivot marks',need,'max', (h+1)//2)


def field(p, e):
    """Base p integer notation, quadratic extensions by x^2+x+1 or x^2+1."""
    assert e == 1 or (p,e) in ((2,2),(3,2))
    def add(a,b):
        return (a+b)%p + p*((a//p+b//p)%p)
    def mul(a,b):
        x,y,r,t = a%p,a//p,b%p,b//p
        return (x*r-y*t)%p+p*((x*t+y*r-(p==2)*y*t)%p)
    def power(a,n):
        k = 1
        for _ in range(n):
            k = mul(k,a)
        return k
    return add,mul,power


def flags():
    # The single local reply is a native dot product on the green branch,
    # the p-th power of that same dot product on the red branch.
    rho = 3
    for p,e in [(2,1),(3,1),(5,1),(2,2),(3,2)]:
        F = range(p**e)
        add,mul,power = field(p,e)
        red = lambda tape: p in (2,3) and all(power(z,p)==z for z in tape)
        counts = Counter(red(tape) for tape in product(F,repeat=rho))
        # Group by the flag: these are the only two distinct computations.
        t = prod([len(F)]*rho)*4
        marg = []
        worst = Fraction(0)
        jac_good = 0
        for i in range(2):
            names = [Counter(),Counter()]
            errs = Counter()
            for mask in product(range(2), repeat=2):
                other = tuple(b^(j==i) for j,b in enumerate(mask))
                for f,c in counts.items():
                    for s,m in enumerate((mask,other)):
                        names[s][(m,f)] += c
                    sig = 1 if mask[i]==0 else p-1
                    for X in product(F, repeat=2):
                        def ans(m):
                            y = add(mul(m[0],X[0]),mul(m[1],X[1]))
                            return power(y,p) if f else y
                        out = mul(sig,add(ans(other),mul(p-1,ans(mask))))
                        errs[X] += c*(out != X[i])
                        grad = tuple(mul(sig, (p if f else 1)*(other[j]-mask[j])%p) for j in range(2))
                        assert grad == tuple(int(not f and i==j) for j in range(2))
                        jac_good += c*(grad[i]==1)
            marg.append(names)
            worst = max(worst,Fraction(max(errs.values()),t))
        assert marg[0] == marg[1]
        g = Fraction(jac_good, 2*t*len(F)**2)
        if e==1:
            assert worst==0 and g==int(p not in (2,3))
        else:
            assert worst==1-g==Fraction(1,p**rho)
        print('flag F',len(F),'TV 0, worst error',worst,'unit gradient mass',g)


def guards():
    # One integer trace. H(t)=prod_{0<=i<B}(t-i) is primitive,
    # hence no prime kills H formally. Its *values* kill all p<=B.
    B = 32
    primes = [j for j in range(2,80) if all(j%i for i in range(2,j))]
    rng = Random(415)
    Z = 1
    red_all = set(primes)
    for _ in range(10):
        t = rng.randrange(1<<60,1<<61)
        z = prod(t-j for j in range(B))
        assert z and z%factorial(B)==0
        red = {p for p in primes if z%p==0}
        assert all(((t%p)<B)==(p in red) for p in primes)
        red_all &= red
        Z *= z
    assert red_all=={p for p in primes if p<=B}
    assert pow(Z,B,factorial(B))==0
    print('primitive guard, common prime divisors below 80',sorted(red_all))
    # Independent vector packing test. Rational labels, shared native noise,
    # adaptive protected inverse. A family packing 8 bits into 2 slots over Q.
    # At each p the guard surviving masks must inject into p^2 packets.
    for p in (2,3,5,7,11,13,17):
        worst = 0
        for t in range(p):
            kept = {}
            for a,b in product(range(16),repeat=2):
                packet = []
                for x in (a,b):
                    denom = t+17+x
                    if denom%p==0:
                        break
                    # z=(x+1)/(t+17+x). A decoder tests k=0,...,x
                    # by multiplying z by the proposed denominator.
                    z = (x+1)*pow(denom,-1,p)%p
                    if any((z*(t+17+k)-k-1)%p==0 for k in range(x)):
                        break
                    packet.append(z)
                if len(packet)==2:
                    assert tuple(packet) not in kept
                    kept[tuple(packet)] = (a,b)
            assert len(kept)<=p*p
            worst = max(worst,len(kept))
        print('rational two-slot mask p',p,'max surviving',worst,'of 256')


def rational_trace():
    # A perfect two-role protocol with both native and Boolean coins.
    # Dual numbers implement AD with each guard frozen at the actual point.
    # Unit result is tested only on reductions preserving the generic trace.
    for p in (2,3,5,7):
        def add(x,y):
            return tuple((v+w)%p for v,w in zip(x,y))
        def scale(c,x):
            return tuple(c*v%p for v in x)
        def div(x,y):
            inv = pow(y[0],-1,p)
            return (x[0]*inv%p,)+tuple((a*y[0]-x[0]*b)*inv**2%p
                                        for a,b in zip(x[1:],y[1:]))
        one = (1,0,0)
        names = []
        stats = Counter()
        for i in range(2):
            marginal = [Counter(),Counter()]
            for m in product(range(2),repeat=2):
                masks = (m,tuple(bit^(i==j) for j,bit in enumerate(m)))
                for R in range(p):
                    for role,mask in enumerate(masks):
                        marginal[role][R,mask] += 1
                    for X in product(range(p),repeat=2):
                        values = []
                        G = 1
                        for mask in masks:
                            z = sum(a*b for a,b in zip(mask,X))
                            D = (z%p,)+mask
                            den = add(one,scale(R,D))
                            # Raw characteristic-zero guard including exact
                            # integer representatives, before finite reduction.
                            G *= 1+R*z
                            packet = (div(D,den),0) if den[0] else ((0,0,0),1)
                            Y,flag = packet
                            if flag:
                                decoded = scale(-pow(R,-1,p),one)
                            else:
                                decoded = div(Y,add(one,scale(-R,Y)))
                            values.append(decoded)
                        result = scale(1-2*m[i],add(values[1],scale(-1,values[0])))
                        assert result[0]==X[i]
                        unit = result[1:]==tuple(int(j==i) for j in range(2))
                        assert G%p==0 or unit
                        stats[G%p!=0,unit] += 1
            names.append(marginal)
        assert names[0]==names[1] and stats[False,False]>0
        print('rational trace p',p,'TV 0, all correct, protected',
              stats[True,True],'exceptional unit',stats[False,True],
              'exceptional nonunit',stats[False,False])


if __name__ == '__main__':
    check_lists()
    flags()
    guards()
    rational_trace()
