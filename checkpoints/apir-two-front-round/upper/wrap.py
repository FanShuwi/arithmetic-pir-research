"""Two honest nested shifts, reserve and exact outer dyadic conversion.
Count original names individually; compress the long outer slot intervals."""
from collections import Counter
from itertools import product


def power(x):return 1<<(x-1).bit_length()


def graph(q,w=5):
    N=K=2; M=1<<w
    D=q*M*M; bad=D-q*(M-2)**2
    reserve=K*(N-1)*bad
    assert reserve<D-bad
    def row(mark):return tuple(int(j==mark) for j in range(N))
    base=[];wr=[]
    for i in range(N):
        table=[];wraps=0
        for a,x,y,j in product(range(q),range(M),range(M),range(K)):
            u=(i-a)%q
            sign=(1-2*(a%2),1-2*(x%2))
            l=x+sign[0]*(i==0); r=y+sign[1]*(i==1)
            wraps+=int(l not in range(M) or r not in range(M))
            L=(u,l%M,r%M,j)
            if min(x,y)==0 or max(x,y)==M-1:
                R=('tag',i); res=row(R[1])
            elif (a*(M-2)**2+(x-1)*(M-2)+y-1)<reserve and j==i:
                R=('tag',1-i); res=row(j)
            else:
                R=('raw',a,x,y)
                res=tuple(sign[i]*(c-d) for c,d in zip(L[1:3],R[2:]))
            assert res==row(i)
            table.append((L,R))
        assert len(table)==D*K
        assert all(Counter(r for l,r in table)['tag',j]==K*bad for j in range(N))
        base.append(table)
        wr.append(wraps)
    for side in [0,1]:
        assert Counter(e[side] for e in base[0])==Counter(e[side] for e in base[1])
    print("q, raw names, bad, reserve, true wraps incl tags, ordinary+explicit named edges per target",
          q,D,bad,reserve,wr,K*D)
    if q==2:return
    # FAIR Part 1: every ordinary logical pair gets K0 copies
    # per outer slot. Failed first slots never use the underlying edge.
    M0=K*D
    F=power(4*N*N*M0); K0,R=divmod(F,M0);A=K0*M0
    H=power(2*A); c=A*((H+2*A-1)//(2*A)); v=c*R//A
    assert c*R==A*v and (N*N-1)*v<=H
    laws=[]
    for i,t in enumerate(base):
        s=1-i
        C=[Counter(),Counter()]
        def emit(l,r,m,used):
            assert m>=0
            if used is not None:assert used==i
            C[0][l]+=m; C[1][r]+=m
        I=('exp',i); J=('exp',s);B=('exp',-1)
        emit(I,I,R*(2*c-H),i);emit(I,B,R*(H-c),i);emit(B,I,R*(H-c),i)
        for l,r in t:
            emit(J,('ord',r,i),K0*v,i)
            emit(('ord',l,i),J,K0*v,i)
            emit(('ord',l,s),('ord',r,s),K0*v,None)
            emit(('ord',l,-1),('ord',r,-1),K0*(H-3*v),None)
        assert all(d.total()==F*H for d in C)
        laws.append(C)
    assert laws[0]==laws[1]
    print("outer fair K0, rejected first slots, total weighted slots per target, name counts",K0,R,
          F*H,[len(c) for c in laws[0]])


if __name__=='__main__':
    assert __debug__
    graph(2)
    graph(3)
