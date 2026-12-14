"""Finite comparisons in ENVELOPE. All rounding here is for illustration."""
from math import e, floor, log, log2, pi

A=log2(e/(2*log(2)))
LOGE=log2(e)

def level(d,j,sgn):
    # log B_0,...,log B_j. Formula for binary prefix normalized by its last term.
    ret=[0.]
    s=0.
    old=0.
    for i in range(1,j+1):
        if sgn<0 and i>d:
            ret.append(ret[-1])
            continue
        s+=log2((d+sgn*(i-1))/i)
        old=0 if i==1 else (old+1)*i/(d-i+1)
        ret.append(s if sgn>0 else s+log2(1+old))
    return ret

def fseq(L,d,k,sgn):
    b=level(d,k,sgn)
    pref=0.
    seq=[0.]
    for j in range(1,k+1):
        pref+=b[j]+log2(j)
        seq.append(j*(L-log2(j))-pref)
    assert all(seq[j+1]-seq[j] <= seq[j]-seq[j-1]+1.e-6 for j in range(1,k))
    return seq,b

def budget_loss(L,b,k):
    # Actual thresholds in log-scaled units, terminal 2k, wide side k^2 elsewhere.
    spent=4*k*2**(b[k]-L)+sum(k*k*2**(x-L) for x in b[:k])
    if spent>=.9999:
        return None
    share=(1.-spent)*(1.-.5/k)
    loss=-k*log2(share)+1
    for j in range(k):
        invh=k*2**(b[j]-L)/share
        c=1.-j/(k*k)-j*invh
        if c<=0:return None
        loss-=log2(c)
    return loss

def main():
    for sgn in (1,-1):
        print("rising" if sgn==1 else "binary")
        print("logN   d0   k0   gap_F   trial_loss   expansion_residual/log2r")
        for L in (256,512,1024,4096,16384,65536,262144):
            lo,hi=1.,float(L)
            for _ in range(80):
                r=(lo+hi)/2
                if r*(log2(r)+A)>L: hi=r
                else: lo=r
            d=round(r*r/(2*log(2)))
            k=floor(r-1.5)
            seq,b=fseq(L,d,k+10,sgn)
            opt=max(range(len(seq)),key=seq.__getitem__)
            assert opt in (k-1,k,k+1)
            T=2*d+2*seq[k]
            est=r*L+.5*r*r*LOGE-4*L+(4*A+log2(4*pi*log(2))-sgn*2/3)*r
            loss=budget_loss(L,b,opt)
            assert loss is not None and loss<20
            print(L,d,k,round(seq[opt]-seq[k],4),round(loss,4),round((T-est)/log2(r),4))
    # Compare the finite sequences for unequal replies near d0 with (9)-(10).
    checked=0
    for sgn in (1,-1):
        for r in range(25,180,3):
            L=r*(log2(r)+A)
            d0=round(r*r/(2*log(2)))
            for D in (int(d0*.95),d0,int(d0*1.05)):
                seq,b=fseq(L,D,r+8,sgn)
                k=seq.index(max(seq))
                assert budget_loss(L,b,k) is not None
                for d in (int(.85*D),int(.95*D),D-1,D):
                    narrow=level(d,k,sgn)
                    inc=sum(x-y for x,y in zip(b[:k],narrow[:k]))
                    assert 2*inc>=D-d-1.e-6
                    checked+=1
    print("two-sided near-optimum comparisons:",checked)

if __name__=="__main__":
    main()
