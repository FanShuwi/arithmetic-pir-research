"""Numerical checks of the variable-width estimates. Standard library only."""
from math import e, log, log2, floor, lgamma
from envelope import fseq,A
ln2 = log(2)


def logfac(n):
    return lgamma(n+1)/ln2


def P(k,L):
    a=k*(k+1)/2
    m=a/ln2
    return m-k-a*log2(m)+k*L-logfac(k)+sum(logfac(j) for j in range(k+1))


def main():
    for r in (1024,4096,16384,65536):
        d=r*r/(2*ln2)
        L=r*(log2(r)+A)
        T=r*L+.5*r*r/ln2-2*L
        # Continuous lower envelope in (7) with the larger width in bin h.
        tested,slack,penalty=0,1e50,1e50
        for h in (0,1,2,3,5,8,12,16,20,24,32,48,64,96,128,192,256):
            D=d+(h+1)*r**1.5
            k=floor(r-12-r*log2(D/d)/log2(r/(2*ln2)))
            if k<r/4: continue
            space=L-9*log2(r)-k*log2(e*(D+k+1)/k)
            assert space>0
            m=k*(k+1)/(2*ln2)
            t=(d+h*r**1.5+k)/m
            loss=0 if h==0 else m*(t-1-log(t))
            bound=(2*P(k,L)+loss-T)/r
            assert bound>-10
            if h>0: penalty=min(penalty,(bound+10)/h)
            slack=min(space,slack)
            tested+=1
        print("r, bins, min slack, min normalized penalty",r,tested,round(slack,3),round(penalty,3))
    count=0
    maxloss=0
    for r in range(30,500,7):
        d=round(r*r/(2*ln2))
        L=r*(log2(r)+A)
        for s in (-1,1):
            F,B=fseq(L,d,r+10,s)
            k=F.index(max(F))-1
            deleted=4*k*2**(B[k]-L)+4*k*k*sum(2**(x-L) for x in B[:k])
            loss=F[k+1]-F[k]+deleted*F[k]
            maxloss=max(maxloss,loss/log2(r))
            assert loss<20*log2(r)
            count+=1
    print("one fewer layer, tests and max loss/log r",count,round(maxloss,3))


if __name__=="__main__":
    main()
