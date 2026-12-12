"""Complete toy message test for joined inner/outer evaluations.

Uses the one-letter rule and an exact singleton-support elimination.
Independent seeds are checked by products of their exact support tables.
This is not a run of the large asymptotic moment generator.
"""
from collections import Counter
from itertools import product
from math import gcd

# q0,q1,q2 in G. For d=1 the sole entry of L_t is q_t.
R=33
M=1+120*(1<<60)
assert gcd(2,R)==gcd(2,M)==1 and M%R!=0
inv2=pow(2,-1,R)

def coeff(a,b,c):
    i=a^b^c
    if a==b:
        return (0,0,1)
    if i==a:
        return (-1,1,1)
    if i==b:
        return (1,-1,1)
    return (1,1,-1)

def seed(v,alpha,b0,b1):
    raw=(alpha,b0,b1)
    u=v^alpha
    y=tuple((b+(-1)**(u>>i&1)*(alpha>>i&1))%8
            for i,b in enumerate((b0,b1)))
    avoid={x%8 for b in (b0,b1) for x in (b,b+1)}
    c=next(j for j in range(5) if j not in avoid)
    return raw,(u,*y),c

def lift(x,c):
    return x+8*(x<c)

def raw_answer(raw,cell):
    # y_i = beta_i + (-1)^u_i alpha_i lifted with one common cut.
    a,b0,b1=raw
    avoid={x%8 for b in (b0,b1) for x in (b,b+1)}
    c=next(j for j in range(5) if j not in avoid)
    return -2*cell*(lift(b0,c)-lift(b1,c))%M

def translated_answer(name,cell):
    u,y0,y1=name
    # F(v) = cell * (chi_1(v)-chi_0(v))
    return tuple(cell*(((-1)**(u>>1&1)-(-1)**(u&1))
                         +2*(lift(y0,c)-lift(y1,c)))%M for c in range(5))

tapes=list(product(range(4),range(8),range(8)))
views={}
values={}
for v in range(4):
    pairs=[seed(v,*tape) for tape in tapes]
    for k in range(2):
        views[v,k]=Counter(p[k] for p in pairs)
        assert views[v,k]==Counter(tapes)
    for cell in range(R):
        outcomes={(raw_answer(left,cell)+translated_answer(right,cell)[c])%M
                  for left,right,c in pairs}
        assert len(outcomes)==1
        lift_value=outcomes.pop()
        values[v,cell]=lift_value
        centered=lift_value-M*(lift_value>M//2)
        assert centered==2*cell*((v&1)-(v>>1&1))
print("four hidden strings, 256 raw tuples each, 33 cell values, checked",4*256*33)

dbs=[tuple(int(x==j) for x in range(4)) for j in range(4)]
dbs.extend([(2,0,0,0),(31,1,4,8),(29,20,31,31),(0,0,0,0)])
bad=top=0
roles=(((0,0),(1,0)),((0,1),(2,0)),((1,1),(2,1)))
for i in range(4):
    outer=[Counter() for _ in range(3)]
    for a,b in product(range(4),repeat=2):
        q=(a,b,a^b^i)
        hidden=tuple(int(c>0)+2*int(c<0) for c in coeff(*q))
        for site,p in enumerate(roles):
            # Each factor is the marginal of the actual incident evaluation
            # at this outer tape. Their product has mass one on each pair.
            assert all(views[hidden[t],k]==Counter(tapes) for t,k in p)
            outer[site][tuple(q[t] for t,k in p)]+=1
        for db in dbs:
            cells=[(sum(db)*inv2-db[q[t]])%R if t<2 else db[q[t]] for t in range(3)]
            top+=sum(x==R-1 for x in cells)
            ints=[values[v,c] for v,c in zip(hidden,cells)]
            centered=[z-M*(z>M//2) for z in ints]
            assert sum(centered)*inv2%R==db[i]
            bad+=sum(ints)*inv2%R!=db[i]
    assert all(cnt==Counter(product(range(4),repeat=2)) for cnt in outer)
assert bad and top
print("complete physical views per target and site",16*256**2)
print("databases",len(dbs),"outer tapes per target",16,"inner triples per tape",256**3)
print("sentinel incidences",top,"uncentered recovery failures",bad,"out of",4*16*len(dbs))
