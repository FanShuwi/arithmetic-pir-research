"""Exact reproduction in the archived native F729. The int labels are for the field evaluator only."""
from itertools import product
from collections import Counter
from prior_field import SIZE, add, mul, neg, power, inverse, dot, period


def trim(p):
    p = [c % 3 for c in p]
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def pmul(p, q):
    if not p or not q:
        return ()
    result = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            result[i+j] += a*b
    return trim(result)


def divrem(p, q):
    if not q:
        raise ZeroDivisionError
    result = [0] * max(0, len(p)-len(q)+1)
    while len(p) >= len(q):
        i = len(p)-len(q)
        c = p[-1] * pow(q[-1], -1, 3) % 3
        result[i] = c
        p = trim(list(p[:i]) + [a-c*b for a,b in zip(p[i:], q)])
    return trim(result), p


def quo(p, q):
    a, b = divrem(p, q)
    assert not b
    return a


def gcd(p, q):
    while q:
        p, q = q, divrem(p, q)[1]
    return trim([pow(p[-1], -1, 3)*a for a in p]) if p else ()


def act(p, x):
    out = 0
    for a in p:
        out = add(out, mul(a, x))
        x = power(x, 3)
    return out


def moore(basis):
    rows = [list(basis)]
    while len(rows) < len(basis):
        rows.append([power(x,3) for x in rows[-1]])
    return rows


def solve(basis, x):
    if not basis:
        return () if x == 0 else None
    target = [x]
    while len(target) < len(basis):
        target.append(power(target[-1],3))
    c = tuple(dot(row,target) for row in inverse(moore(basis)))
    return c if all(power(y,3)==y for y in c) and dot(c,basis)==x else None


def annihilator(x, h):
    basis = []
    for _ in range(h+1):
        coeff = solve(basis, x)
        if coeff is not None:
            return trim([-c for c in coeff] + [1])
        basis.append(x)
        x = power(x,3)
    return None


def grow(db, h):
    # Exactly the first h+1 independent words, or a field closed under each generator.
    basis = [1]
    idx = 0
    while idx < len(basis) and len(basis) <= h:
        for x in db:
            y = mul(x, basis[idx])
            if solve(basis, y) is None:
                basis.append(y)
                if len(basis) > h:
                    break
        idx += 1
    return basis


def combine(v, p, w, q):
    m = pmul(quo(q, gcd(p,q)), p)
    g = quo(m, p)
    gpower = (1,)
    for _ in range(len(m)-1):
        gpower = divrem(pmul(gpower, g), m)[1]
    right = gcd(m, gpower)
    left = quo(m, right)
    theta = add(act(quo(p, left), v), act(quo(q, right), w))
    assert annihilator(theta, len(m)-1) == m
    return theta, m


def extract(db, h):
    basis = grow(db,h)
    if len(basis) <= h:
        return None, 'small'
    v, p = 0, (1,)
    for w in basis:
        q = annihilator(w,h)
        if q is None:
            return w, 'individual'
        v, p = combine(v,p,w,q)
        if len(p)-1 > h:
            return v, 'lcm'
    raise AssertionError


def main():
    # This checks that our evaluation ring really is a field.
    assert all(mul(x, power(x, SIZE-2)) == 1 for x in range(1,SIZE))
    h = 2
    g = (1,2,1)
    exceptional = [x for x in range(SIZE) if period(x)==6 and act(g,x)==0]
    assert exceptional
    first=exceptional[0]
    print('g(Z)=(Z+1)^2. Ordinary degree-six roots of T^9+2T^3+T:',len(exceptional),'example:',first)
    count=Counter()
    tested=set()
    for x in range(SIZE):
        theta,mode=extract([x],h)
        count[mode]+=1
        if theta is not None:
            assert period(x)>h and annihilator(theta,h) is None
            tested.add(theta)
        else:
            assert period(x)<=h
    print('H=2 all one-record native databases:', dict(count),'distinct specialized values:',len(tested))
    print('bad high-degree input repaired:',first,extract([first],h))
    checks=0
    for theta in tested:
        for low in product(range(3),repeat=h+1):
            if any(low):
                assert act(low,theta)!=0
                checks+=1
    print('All nonzero operators of order <=2 on these parameters:',checks)
    # Need both branches and both endpoints, avoid assuming a common specialization at F3 points.
    polys=((0,2,1), (1,2,1), (2,1))  # includes T^9-T^3 and T^3-T
    assert all(act(polys[0],x)==0 for x in (0,1,2))
    db=(first,1)
    theta,mode=extract(db,h)
    assert theta is not None
    queries=[Counter(),Counter()]
    for i in (0,1):
        marg=Counter()
        for seed in (0,1):
            l,r=i^seed,seed
            den=act(polys[(2*l+r)%3],theta)
            # Common answer interface tagged by role. Left slopes 0 or t;
            # right slopes distinct at all honest pairs once t(t-1)(t+1) is nonzero.
            t=act((2,1),theta)
            lrow=(1,l)
            rrow=(1,add(t,r))
            delta=add(rrow[1],neg(lrow[1]))
            assert den and delta # t+t0 (t0 in F3) nonzero follows here from order>2.
            left,right=dot(lrow,db),dot(rrow,db)
            y=mul(add(right,neg(left)),power(delta,SIZE-2))
            x=add(left,neg(mul(l,y)))
            assert (x,y)[i]==db[i]
            marg[('L',l)]+=1
            marg[('R',r)]+=1
        queries[i]=marg
    assert queries[0]==queries[1]
    print('native two-address example: every target/seed recovers; both marginals agree')


if __name__=='__main__':
    main()
