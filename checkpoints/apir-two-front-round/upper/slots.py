"""Small integral tangent/slot tests, including a failed pivot implication."""
from itertools import product
from math import prod,comb
import sympy as S
from sympy.matrices.normalforms import smith_normal_form


def equations(H,d,s):
    words=list(product(range(H+1),repeat=s))
    data=[]; rhs=[]
    for x in product(range(2),repeat=H):
        for J in words:
            if sum(bool(z) for z in J)>d:continue
            data.append([prod(int(v==j) if j else int(v==0 or x[v-1])
                              for j,v in zip(J,w)) for w in words])
            rhs.append(prod(x)*int(not any(J)))
    return S.Matrix(data),S.Matrix(rhs),words


def small(H,d):
    s=H+2*d
    A,B,w=equations(H,d,s)
    assert A.rows==2**H*sum(comb(s,j)*H**j for j in range(d+1))
    sn=smith_normal_form(A,domain=S.ZZ)
    assert all(abs(sn[j,j])==1 for j in range(A.rows))
    a,b,_=equations(H,d,s-1)
    assert a.rank()<a.row_join(b).rank()
    print('H d s, primitive rows, columns, one-short rank/augmented',
          H,d,s,A.rows,A.cols,a.rank(),a.row_join(b).rank())
    if H!=2:return
    assert d==1
    # Construct one integral right inverse target by unit pivots, no modular inference.
    Z=A.row_join(B)
    piv=[]
    for i in range(A.rows):
        j,h=next((j,k) for j in range(A.cols) if j not in piv for k in range(i,A.rows)
                 if abs(Z[k,j])==1)
        Z.row_swap(i,h)
        if Z[i,j]==-1:Z[i,:]=-Z[i,:]
        for k in range(A.rows):
            if i!=k and Z[k,j]:
                Z[k,:]-=Z[k,j]*Z[i,:]
        piv.append(j)
    sol=S.zeros(A.cols,1)
    for i,j in enumerate(piv):sol[j]=Z[i,A.cols]
    assert A*sol==B
    pol={u:int(k) for u,k in zip(w,sol) if k}
    assert max(sum(bool(i) for i in u) for u in pol)==s
    # Check all honest prime masks and signs as weighted Walsh tables via tensor contraction.
    # x and beta are actual bits/trits.  Group by every beta and the two center bits.
    p=3
    signs=list(product((1,-1),repeat=s))
    cases=0
    for x in product(range(2),repeat=H):
        for raw in product(range(p),repeat=s*H):
            # Expand P(x+v beta) coefficientwise as multilinear in the signs.
            # This is an exact Walsh transform, no aliasing since each slot occurs once.
            ws=[0]*(1<<s)
            for u,c in pol.items():
                mask=sum((1<<k) for k,v in enumerate(u) if v)
                sub=mask
                while True:
                    ws[sub]+=c*prod(raw[H*k+v-1] if sub>>k&1 else x[v-1]
                                    for k,v in enumerate(u) if v)
                    if not sub:break
                    sub=(sub-1)&mask
            assert ws[0]%p==prod(x) and all(ws[1<<k]%p==0 for k in range(s))
            # Independent substitution at one actual sign per pad.  Cover all signs.
            z=signs[cases%len(signs)]
            true=sum(c*prod((z[k]*((raw[H*k+v-1]+z[k]*x[v-1])%p)) for k,v in enumerate(u) if v)
                     for u,c in pol.items())
            assert (true-sum(w*prod(v for k,v in enumerate(z) if j>>k&1)
                                 for j,w in enumerate(ws)))%p==0
            cases+=1
    print('H=2 d=1 integer nonzeros, p=3 pad-center pairs, encoded sign evaluations',
          len(pol),cases,cases*len(signs))


def failed_pivot():
    # e_0 and e_1 are the old endpoints. e_2 is the new pivot.
    # A high coefficient of the perturbation of 16 detectors by the suffix pulse
    # replaces six by mu. At the old endpoints the new detectors drop to ten.
    sigma=[1,0,0,0]
    mu=[0,0,1,1]
    rows=[sigma]*10+[mu]*6
    det=lambda i,j:sum(r[i]!=r[j] for r in rows)
    assert (det(0,1),det(1,3),det(0,3))==(10,6,16)
    print('suffix pivot, old detector count after high coefficient / next two directions',
          det(0,1),det(1,3),det(0,3))


if __name__=='__main__':
    assert __debug__
    small(1,2)
    small(2,1)
    failed_pivot()
