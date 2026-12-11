"""A signed-bin recovery that is not a bridge before local refinement.

The four columns are the edges of a square. The target is the first edge.
The integer signed-bin rule has minimum target scale two; over F3 this is
a perfectly valid linear recovery. Refining bins by local sign gives an
integer unit. This checks the local lifting step, not a growing protocol.
"""
from itertools import product
from collections import deque

# (left bin, left scalar, right bin, right scalar)
cols = [(0,1,0,-1),(0,1,1,1),(1,1,0,1),(1,1,1,1)]
def local(labels,i,mod=0):
    ans=[]
    for l, ls, r, rs in cols:
        ans.append(labels[l]*ls + labels[2+r]*rs)
    if mod:
        ans=[v%mod for v in ans]
    return ans
assert local((1,1,-1,-1),0)==[2,0,0,0]
assert local((2,2,1,1),0,3)==[1,0,0,0]
# Off-target equations give L_0=L_1=-R_0=-R_1, hence even target.
assert not any(local(c,0)==[1,0,0,0] for c in product(range(-2,3), repeat=4))

def can_cut(refine):
    edges = [(('L', l,ls if refine else 0), ('R', r,rs if refine else 0)) for l,ls,r,rs in cols]
    left,right=edges[0]
    g={}
    for u,v in edges[1:]:
        g.setdefault(u,[]).append(v)
        g.setdefault(v,[]).append(u)
    seen={left}; q=deque([left])
    while q:
        u=q.popleft()
        for v in g.get(u,[]):
            if v not in seen:
                seen.add(v);q.append(v)
    return right not in seen,[int(u in seen)-int(v in seen) for u,v in edges], len({u for e in edges for u in e})
assert not can_cut(False)[0]
assert can_cut(True)[1]==[1,0,0,0]
print('unrefined square: target is not an ordinary bridge')
print('signed rows over Z give',local((1,1,-1,-1),0),'(off-target equations force even scale)')
print('same signed rows over F3 give',local((2,2,1,1),0,3))
print('refined endpoints, integer cut:',can_cut(True)[2],can_cut(True)[1])
