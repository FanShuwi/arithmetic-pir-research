"""Exact native-independent recovery at a saturated face and its damaged neighbours."""
from itertools import combinations
from random import Random


def main():
    # all zero-, one- and two-bit marginals are available for this check
    n=8; N=1<<n
    # Two tag bits; three independent free data bits on each of the two faces.
    # To make their union the exact zero set of one exposed linear form, use instead
    # one data bit with its complement per component, and two spare frozen bits.
    tags=(0,3); pairs=((1,2),(4,5)); frozen=(6,7)
    coeff=[0]*n; coeff[0]=1;coeff[3]=1
    for j,(t,(x,y)) in enumerate(zip(tags,pairs)):
        w=8**(j+1);coeff[t]-=w;coeff[x]+=w;coeff[y]+=w
    coeff[6]=8**3;coeff[7]=8**4
    def bit(z,j):return (z>>j)&1
    def L(z):return -1+sum(v*bit(z,j) for j,v in enumerate(coeff))
    E=[z for z in range(N) if L(z)==0]; fixed={z for z in range(N) if L(z)>0}
    assert len(E)==4
    names=[0]+[1<<j for j in range(n)]+[(1<<u)|(1<<v) for u,v in combinations(range(n),2)]
    def moments(s):return {a:sum(z&a==a for z in s) for a in names}
    base=moments(fixed)
    def syndrome(q,h):
        return -(base[h]-q[h])+sum(w*(base[h|(1<<j)]-q[h|(1<<j)]) for j,w in enumerate(coeff))
    count=0
    for seed in range(16):
        s=fixed|{z for j,z in enumerate(E) if seed>>j&1}; q=moments(s)
        assert syndrome(q,0)==0
        for i in range(N):
            if i in E:continue
            sign=1-2*int(i in s)
            r={a:v+sign*int(i&a==a) for a,v in q.items()}
            if seed==5 and i%31==0: assert moments(s^{i})==r
            den=syndrome(r,0);assert den==abs(L(i)) and den>0
            ix=sum(1<<j for j in range(n) if syndrome(r,1<<j)==den)
            assert ix==i and all(syndrome(r,1<<j) in (0,den) for j in range(n))
            count+=1
    # Two exterior errors with distinct labels cannot look like a single error in all unary ratios.
    ext=[z for z in range(N) if z not in E];rng=Random(11);m=moments(fixed)
    for _ in range(500):
        errors=rng.sample(ext,2);r=m.copy()
        for i in errors:
            for a in r:r[a]+=(1-2*(i in fixed))*int(i&a==a)
        d=syndrome(r,0);assert any(0<syndrome(r,1<<j)<d for j in range(n))
    print('All',count,'one-exterior-error edges at all 16 exposed-face masks identify the flipped label from the outer endpoint alone; 500 distinct two-error trials rejected.')

if __name__=='__main__':main()
