"""Exact four-label, tensor, digit and privacy tests. No numerical rank."""
from collections import Counter
from itertools import product
from math import prod


def u(t,x,v):
    if t == 2:
        return 2*int(x == v)
    return 1-2*int(x == v)


def change(s,t,x,w):
    return u(2 if (s==2)==(t==2) else 0,x,w)


def coeff(a,b,c):
    i = a^b^c
    if a == b:
        return (0,0,1)
    if a == i:
        return (-1,1,1)
    if b == i:
        return (1,-1,1)
    return (1,1,-1)


def letters(d):
    return list(product(range(4),repeat=d))


def kernels(q,t,w):
    # scaled count-generating linear factors
    return [tuple(c*change(s,t,q[s][j],x)
                  for s,c in enumerate(coeff(*(row[j] for row in q))))
            for j,x in enumerate(w)]


def block_count(rows):
    table = Counter({(0,0,0):1})
    for row in rows:
        after = Counter()
        for a,v in table.items():
            for j,h in enumerate(row):
                b = list(a)
                b[j] += 1
                after[tuple(b)] += h*v
        table = after
    return table


def winner(h):
    return max(range(3),key=lambda s:h[s])


def weight(q,t,w):
    return sum(v for h,v in block_count(kernels(q,t,w)).items() if winner(h)==t)


def digit_options(rows):
    for h,v in block_count(rows).items():
        for j in range(len(rows)*3+1):
            if abs(v) >> j & 1:
                yield h, (1 if v>0 else -1) << j
        assert abs(v)<=6**len(rows)


def digit_weight(q,t,w,b):
    rows=kernels(q,t,w)
    factors=[list(digit_options(rows[j:j+b])) for j in range(0,len(w),b)]
    acc=0
    for e in product(*factors):
        h=tuple(sum(z[0][s] for z in e) for s in range(3))
        if winner(h)==t:
            acc+=prod(z[1] for z in e)
    return acc


def win_list(q,w):
    return 3*sum(x==y for x,y in zip(q,w)) >= len(q)


def query(i,a,b):
    return a,b,tuple(x^y^z for x,y,z in zip(i,a,b))


def main():
    guard=0
    for t,s,x,v in product(range(3),range(3),range(4),range(4)):
        assert sum(change(s,t,x,w)*u(t,w,v) for w in range(4))==2*u(s,x,v)
    for a,b,c,v in product(range(4),repeat=4):
        assert sum(x*u(t,z,v) for t,(x,z) in enumerate(zip(coeff(a,b,c),(a,b,c))))==2*int(a^b^c==v)
    print("all local integer changes 144, target coordinates 256")
    d=2
    words=letters(d)
    rows={(t,w):[prod(u(t,x,y) for x,y in zip(w,v)) for v in words]
            for t in range(3) for w in words}
    grid=Counter(product(words,repeat=2))
    pairs=[(0,1),(0,2),(1,2)]
    checked=0
    for i in words:
        seen=[Counter() for _ in pairs]
        for a,b in grid:
            q=query(i,a,b)
            for cnt,(s,t) in zip(seen,pairs):
                cnt[q[s],q[t]]+=1
            picked=[0]*len(words)
            for t,w in rows:
                z=weight(q,t,w)
                if not win_list(q[t],w):
                    assert not z
                    guard+=1
                    continue
                if z:
                    picked=[x+z*y for x,y in zip(picked,rows[t,w])]
            assert picked==[4**d*int(i==v) for v in words]
            checked+=1
        assert all(c==grid for c in seen)
    print("d=2, complete tapes over all targets",checked,
          "unit coordinates",checked*len(words),"outside-list zeros",guard)
    d=5
    q=query((0,1,2,3,3),(2,0,3,1,2),(1,0,0,1,2))
    for t in range(3):
        for w in letters(d):
            z=weight(q,t,w)
            assert z==digit_weight(q,t,w,2)
            assert win_list(q[t],w) or not z
    print("d=5, signed local-digit checks including short last block",3*4**d)
    # Independent raw masks versus reused masks on two hidden-bit inputs.
    def view(difference,shared):
        return Counter((a,b^difference) for a,b in product(range(2),repeat=2)
                       if not shared or a==b)
    assert view(0,False)==view(1,False)
    assert set(view(0,True)).isdisjoint(view(1,True))
    print("XOR masks negative control TV, fresh 0, reused 1")


if __name__=='__main__':
    main()
