"""Exact checks for overlapping integer marginals, prime-power coupling, and cocircuit tests."""
from collections import Counter
from itertools import combinations, product
from sympy import Matrix, Rational, ZZ
from sympy.matrices.normalforms import smith_normal_form

# All 32 records; all five bits participate and actual named tables overlap.
n=5
tables=(0b00111,0b11100,0b10011,0b01010)
def subsets(s):
    return [j for j in range(1<<n) if j&s==j]
def parity(x): return (-1)**x.bit_count()
directions=Matrix([[int((x&u)==key) for x in range(1<<n)] for u in tables for key in subsets(u)])
D=[s for s in range(1<<n) if any(s&u==s for u in tables)]
missing=[s for s in range(1<<n) if s not in D]
moebius=Matrix([[parity(s^j) if j&s==j else 0 for s in range(1<<n)] for j in range(1<<n)])
assert abs(moebius.det())==1 and directions.rank()==len(D)
assert all(directions*moebius[:,s]==Matrix.zeros(directions.rows,1) for s in missing)
def q(seed):
    return directions*Matrix([int(j in seed) for j in range(1<<n)])
edges=0
for s in missing:
    positive={j for j in subsets(s) if parity(s^j)==1}
    negative=set(subsets(s))-positive
    background={j for j in range(1<<n) if j not in subsets(s) and j%3==1}
    seed=negative|background
    start=q(seed); chain=Matrix.zeros(1<<n,1)
    for sign,part in [(-1,negative),(1,positive)]:
        for j in sorted(part):
            before=q(seed)
            seed=seed.symmetric_difference([j])
            assert q(seed)-before==sign*directions[:,j]
            chain[j]+=sign
            edges+=1
    assert q(seed)==start and chain==moebius[:,s]
print('Overlap: 5 genuine index bits, T=',directions.rows,', rational rank=',len(D),', integral cycle basis size=',len(missing),', audited insert/delete steps=',edges,sep='')

# Actual role bipartite seed square 0 -> 3 -> {3,17} -> 17 -> 0
I,J=3,17
base={4,7,11,12,28}
nodes=[q(base),q(base|{I}),q(base|{I,J}),q(base|{J})]
assert (len({tuple(v) for v in nodes})==4 and nodes[1]-nodes[0]==directions[:,I]
        and nodes[2]-nodes[1]==directions[:,J] and nodes[2]-nodes[3]==directions[:,I]
        and nodes[3]-nodes[0]==directions[:,J])
E=Matrix([[1,0],[0,1],[1,0],[0,1]])
for p,H in [(2,1),(2,7),(3,5),(5,4)]:
    h=p**H; u,v=1+h,1-h
    M=Matrix([[-1,1,0,0],[0,-1,1,0],[0,0,1,-u],[-v,0,0,1]])
    invariants=[abs(t) for t in smith_normal_form(M,domain=ZZ).diagonal()]
    augmented=[abs(t) for t in smith_normal_form(M.row_join(E),domain=ZZ).diagonal()]
    assert invariants==[1,1,1,h*h] and augmented==[1,1,1,h]
    assert M*M.inv()*E==E and M.inv()[0,:].dot(E[:,1])==Rational(1,h)
    print('square primitive edge system: p=',p,', levels 1..',H,' pass; first failure level ',H+1,', top Smith invariant ',h*h,sep='')

# Seven different real neighbor queries of this full-overlap dictionary can carry the roles of
# the seven Fano points, even though every pair of their integer rows is a direct summand.
sites=[q({j}) for j in range(7)]
assert len({tuple(a) for a in sites})==7
fano=Matrix([[int(bool(v&1<<j)) for v in range(1,8)] for j in range(3)])
for a,b in combinations(range(7),2):
    M=fano[:,[a,b]]
    assert [abs(t) for t in smith_normal_form(M,domain=ZZ).diagonal()]==[1,1]
assert abs(fano[:,[2,4,5]].det())==2
print('local/global distinction: seven actual sites carry binary Fano columns; all 21 integer pairs saturated, one triple has determinant 2')

# Exercise a rectangle cycle basis on the dual of a rank-9 cographic dictionary.
e=[(x,y) for x in range(4) for y in range(4)]
rect=[{(a,b),(a,3),(3,b),(3,3)} for a,b in product(range(3),repeat=2)]
C=Matrix([[int(j in r) for j in e] for r in rect])
def rank2(rows):
    piv={}
    for x in rows:
        while x and x.bit_length() in piv:x^=piv[x.bit_length()]
        if x:piv[x.bit_length()]=x
    return len(piv)
def pack(rows):return [sum(int(a)%2<<j for j,a in enumerate(row)) for row in rows.tolist()]
assert rank2(pack(C))==9
# Replace star trees in row and column bins by paths to give congestion four.
low=[{(a,b),(a+1,b),(a,b+1),(a+1,b+1)} for a,b in product(range(3),repeat=2)]
L=Matrix([[int(j in r) for j in e] for r in low])
assert rank2(pack(L))==rank2(pack(C.col_join(L)))==9
assert max(sum(L[:,j]) for j in range(len(e)))==4
# Treat two arbitrary dense forms as extra free information. Disjoint groups of
# 3 test differences give independent surviving combinations with unchanged total congestion.
change=L[:,[e.index((x,y)) for x in range(3) for y in range(3)]]
assert (change*C-L).applyfunc(lambda u:u%2).is_zero_matrix
extra=[0b101011001,0b001101011];basewords=pack(change)
keep=[]
for i in range(0,9,3):
    for mask in range(1,8):
        word=0
        for j in range(3):
            if mask>>j&1: word^=basewords[i+j]
        if all((word&t).bit_count()%2==0 for t in extra):keep.append(word);break
assert len(keep)==rank2(keep)==3
assert max(sum((test&col).bit_count()%2 for test in keep) for col in pack(C.T))<=4
print('cographic exact check: rank 9, 16 common features, congestion 4; two free dense exceptional dimensions leave 3 independent tests at congestion <=4')
