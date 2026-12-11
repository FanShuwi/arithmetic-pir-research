"""Exact correlated rectangle, hidden refinement and mixed-direction evaluations."""
from collections import Counter
from itertools import product, permutations
from fractions import Fraction
from math import isqrt


def query_lifts(a, b, i, j, slot):
    key_l = (a+b) % 4
    key_r = ((a^i)+3*(b^j)) % 4
    mu_slots = (0,0,0,0,1,1,2,3)
    nu_slots = (0,0,0,1,1,2,2,3)
    x = mu_slots[slot] ^ key_l
    y = nu_slots[(slot+2*i+3*j+a*b) % 8] ^ key_r
    return ((a,b,x),(a^i,b^j,y))


def support_test():
    labels = range(4)
    base = [(a,b) for a,b in product(range(8),repeat=2) if (a>>2)==(b>>2)]
    L = (4,5)
    marg = [{},{}]
    edge_support = {}
    for i,j in product(labels,repeat=2):
        C = Counter()
        for a,b in base:
            for slot in range(8):
                C[query_lifts(a,b,i,j,slot)] += 1+2*(a>>2)
        for s in (0,1):
            E = Counter()
            for pair,mul in C.items(): E[pair[s]]+=mul
            marg[s][i,j] = E
            assert E == marg[s][0,0]
        edge_support[i,j]=C
    probs=[]
    for i,j in product(labels, repeat=2):
        a,b = L[0]^i,L[1]
        row = [query_lifts(a,b,i,j,z) for z in range(8)]
        assert all(p[0][:2]==(L[0]^i,L[1]) and p[1][:2]==(L[0],L[1]^j) for p in row)
        assert all(p in edge_support[i,j] for p in row)
        edges=set(row)
        good=0
        for s,t,u,v in product(range(8),repeat=4):
            A=(row[s][0],row[t][0]);B=(row[u][1],row[v][1])
            good+=any((x,y) in edges for x,y in product(A,B))
        probs.append(Fraction(good,8**4))
    assert min(probs)>=Fraction(1,4)
    print('nonuniform correlated projected support',len(base),
          'honest target colors',len(edge_support),'K=4 k=2 min/max hit',min(probs),max(probs))
    # Sharp factorwise square with no extra states.
    assert len({(L[0]^i,L[1]) for i in labels})==4
    assert len({(L[0],L[1]^j) for j in labels})==4
    print('fixed projected left/right tables 4 and 4 carry 16 independent targets')


def mixed_minor():
    composed=[0b0111,0b1010,0b1100]
    names=sorted({v for h in composed for v in range(16) if v&h==v},key=lambda v:(v.bit_count(),v))
    cross=[v for v in names if v&3 and v&12]
    m=1<<len(names).bit_length()
    def moments(i,j):
        mask=i|(j<<2);return [int(u&mask==u) for u in names]
    def defect(i,j):
        return [(a-b-c+d)%m for a,b,c,d in zip(moments(i,j),moments(i,0),moments(0,j),moments(0,0))]
    for i,j in product(range(4),repeat=2):
        expected=[int(u in cross and u&(i|(j<<2))==u) for u in names]
        assert defect(i,j)==expected
    mat=[[defect(mask&3,mask>>2)[names.index(u)] for u in cross] for mask in cross]
    assert all(mat[i][j]==(i==j) for i in range(len(cross)) for j in range(i,len(cross)))
    print('true cross moments',cross,'dyadic modulus',m,'unit lower-triangular minor size',len(cross),
          'interaction group cardinality',m**len(cross))



def joint_permutations():
    group=tuple(permutations(range(3)))
    def compose(a,b):return tuple(a[b[z]] for z in range(3))
    def inv(a):return tuple(a.index(z) for z in range(3))
    q0=(0,1,2); c=(1,0,2); rot=(1,2,0)
    A=(q0,rot,c); B=(q0,c,inv(rot))
    def f(i,j,x):
        x=compose(A[i],x)
        if i and j and (i+j)%2==0:x=compose(c,x)
        return compose(B[j],x)
    def pred(i,j,y):return next(x for x in group if f(i,j,x)==y)
    def defect(i,j,z):
        a_inv_z=pred(i,0,z)
        y=f(i,j,a_inv_z)
        return f(0,0,pred(0,j,y))
    orbit={q0}
    while True:
        expanded={defect(i,j,x) for i,j in product(range(3),repeat=2) for x in orbit}
        if expanded==orbit:break
        orbit=expanded
    assert len(orbit)==2 and {f(i,j,x) for x in group for i,j in [(2,2)]}==set(group)
    for i,j in product(range(3),repeat=2):
        left={pred(i,0,z) for z in orbit}
        right={f(0,j,pred(0,0,z)) for z in orbit}
        assert all(f(i,j,x) in right for x in left)
    assert compose(A[1],B[1])!=compose(B[1],A[1])
    print('joint S3 query actions: noncommuting outer factors, anchored defect orbit',len(orbit),
          'true edge for all nine labels in orbit tables')


if __name__ == '__main__':
    support_test()
    mixed_minor()
    joint_permutations()
