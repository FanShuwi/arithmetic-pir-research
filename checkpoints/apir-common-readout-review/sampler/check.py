"""Independent whole-matrix sampler check. No project dependencies."""
from collections import Counter
from itertools import product

def mv(q,x,p):
    a,b,c,d=q
    y,z=x
    return ((a*y+b*z)%p,(c*y+d*z)%p)

def past(q,r,s,p):
    u=(1,r)
    v=(0,1) if r==0 else (1,-1)
    y,z=mv(q,u,p)
    a,b,c,d=q
    return ((a+s*y*v[0])%p,(b+s*y*v[1])%p,
            (c+s*z*v[0])%p,(d+s*z*v[1])%p)

def paired(p,r):
    mats=[q for q in product(range(p),repeat=4)
          if p==2 or (q[0]*q[3]-q[1]*q[2])%p]
    qnum=len(mats)
    slots=1<<(qnum-1).bit_length()
    S=[mats[i%qnum] for i in range(slots)]
    dest=[None]*slots
    index={q:i for i,q in enumerate(mats)}
    if p==2:
        for j,q in enumerate(S):
            dest[j]=index[past(q,r,1,p)]
    else:
        visited=set()
        for q in mats:
            if q in visited: continue
            orbit=[past(q,r,j,p) for j in range(p)]
            assert min(orbit)==q and len(set(orbit))==p
            visited.update(orbit)
            blocks=[[j for j in range(index[w],slots,qnum)] for w in orbit]
            ring=sum(blocks,[])
            shift=max(map(len,blocks))
            assert 2*shift<=len(ring)
            for k,x in enumerate(ring):
                dest[x]=ring[(k+shift)%len(ring)]
    assert sorted(dest)==list(range(slots))
    occ=Counter(S)
    observed=set()
    fixed=0
    for k,x in enumerate(S):
        y=S[dest[k]]
        # A singular binary mask is allowed to remain fixed.
        moves=[t for t in range(1,p) if past(x,r,t,p)==y]
        assert len(moves)==1
        observed.add(moves[0]); fixed+=x==y
        for label in [0,1]:
            before=mv(x,(1,label),p)
            after=mv(y,(1,label),p)
            Qu=mv(x,(1,r),p)
            assert all((b-a-l*(r!=label)*moves[0])%p==0
                       for a,b,l in zip(before,after,Qu))
    assert Counter(S[k] for k in dest)==occ
    return S,[S[k] for k in dest],len(observed),fixed

def main():
    factors={}
    for p in (2,3,5):
        both=[paired(p,i) for i in (0,1)]
        for side in [0,1]:
            assert Counter(both[0][side])==Counter(both[1][side])
        factors[p]=both
        print('prime',p,'states',len(set(both[0][0])),'slots',len(both[0][0]),
              'observed multipliers',tuple(x[2] for x in both),
              'fixed-address slots',tuple(x[3] for x in both))
    joint=[]
    for r in (0,1):
        factor2=factors[2][r];factor3=factors[3][r]
        left=Counter(product(factor2[0],factor3[0]))
        right=Counter(product(factor2[1],factor3[1]))
        assert left==right
        joint.append(left)
    assert joint[0]==joint[1]
    print('CRT 2x3: 1,024 independent slot pairs per target; full two-sided laws agree on',
          len(joint[0]),'named matrices. Two distinct targets, all physical slot pairs checked.')
if __name__=='__main__':
    main()
