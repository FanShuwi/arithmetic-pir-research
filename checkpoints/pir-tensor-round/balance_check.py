"""Independent tensor check for (B1), weighted inequalities and final schedule."""
from fractions import Fraction as Fr
from itertools import combinations,product
from sweep_check import bits
from math import comb


def coefficient_system(n,s):
    # columns of the subset matrix from scratch. Every low slot pattern
    # is included, with no symmetry reduction.
    basis={}
    for z in range(1<<n):
        if not s<=z.bit_count()<=n-s: continue
        full=0
        j=z
        while True:
            full|=1<<j
            if j==0:break
            j=(j-1)&z
        low=project(full,s)
        carry=1<<z
        while low:
            where=low.bit_length()-1
            if where not in basis:
                basis[where]=low,carry
                break
            old,other=basis[where]
            low^=old
            carry^=other
    return basis


def project(full,s):
    return sum(1<<t for t in bits(full) if t.bit_count()<s)


def allpairs(n):
    s=(n+1)//3
    basis=coefficient_system(n,s)
    assert len(basis)==sum(comb(n,j) for j in range(s))
    if n==4:
        # floor(2n/3) would force s=2. The single-donor case fails.
        bad=coefficient_system(n,2)
        z=1<<1
        while z and (w:=z.bit_length()-1) in bad: z ^= bad[w][0]
        assert z
    count=0
    width=1<<n
    for B in range(1<<n):
        if B.bit_count()>n-2:continue
        count+=1
        goal=1<<B
        low=project(goal,s)
        support=0
        while low:
            u,c=basis[low.bit_length()-1]
            low^=u
            support^=c
        delta=goal^(goal<<width)  # point pair 0,w
        rem=goal
        for z in bits(support):
            k=z.bit_count()
            assert s<=k<=n-s
            T=1
            for j in bits(z):T |= T<<(1<<j)
            rem^=T
            # path 0 -> v -> w. The active sizes in this order are k,n-k.
            for a in (k,n-k):assert 1<=a and 3*(a-1)<=2*(n-1)
            delta^=T^(T<<(2*width))
            delta^=(T<<(2*width))^(T<<width)
        for C in bits(rem):
            a=n-C.bit_count()
            assert 1<=a and 3*(a-1)<=2*(n-1)
        delta^=rem^(rem<<width)
        assert delta==0
    return count,len(basis)


def probe(ws,index,J):
    # Worst possible excess under the inequalities of (B1) maximizes the
    # unsorted new sum, since each extra unit moves from j to j+1.
    ws=sorted(ws,reverse=True)
    q=Fr(J+1,J)
    def wt(j):return q**max(0,j-J)
    cost=sum(wt(j)*v for j,v in enumerate(ws))
    a=ws[index]
    assert a>=1
    out=ws[:index]
    j=index
    while a>1:
        j+=1
        b=ws[j] if j<len(ws) else 0
        nxt=1+2*(a+b-1)//3
        assert 1<=nxt<=a+b
        out.append(a+b-nxt)
        a=nxt
    out.extend(ws[j+1:])
    assert sum(out)+1==sum(ws)
    price=sum(wt(j)*v for j,v in enumerate(out))
    G=(1+Fr(7,J*J))/(q*(3-2*q))
    assert price<=cost*G
    return price/cost


def schedule(J):
    B=J**3
    M=3*J**2+10*J+40
    final=(6*J+4)//5+40
    T=0
    D=1
    ns=[]
    for j in range(1,J+1):
        T=2*T+1
        D*=2
        nu=0
        while T>B:
            h=(J*(T-M)+4*J+11)//(4*J+12)
            assert J*T >= (4*J+12)*h+J*((J+1)*(J+2)+4*J+8)
            T-=h
            nu+=1
            D+=3*h
        ns.append(nu)
        assert D<=4*(1<<j)
    assert T>B//2
    T0=T
    ext=0
    while T>final:
        h=(T-final+15)//16
        assert 5*T>=80*h+6*(J+2)+90
        T-=h
        D+=3*h
        ext+=1
    assert D<=4*(1<<J)
    print('schedule',J,'steps',sum(ns),'final steps',ext,'cap',T,'normalized weighted steps',
          Fr(sum((j+1)*v for j,v in enumerate(ns)),J*J))

    s=max(8,(J-1).bit_length())
    q=Fr(2*(s-1),s)
    k=2*s
    assert 1-2*(q/2)**k > Fr(1,2)
    assert 2*sum(q**j for j in range(k))/(1-2*(q/2)**k) < 2**(k+3) <= q**(4*s)
    assert q**(s+4) >= 2**s
    cap=((s+4)*(J+2)+s-1)//s+9*s+16
    T=T0
    v=0
    while T>cap:
        h=(T-cap+4*s+3)//(4*s+4)
        assert T*s >= (4*s+4)*h*s+(s+4)*(J+2)+(4*s+6)*s
        T-=h
        v+=1
    print('variable terminal s',s,'steps',v,'cap',T)


def main():
    print('n, all active/donor arrangements, projected rank')
    for n in range(2,11):
        print(n,*allpairs(n))
    for J in (64,127):
        q=Fr(J+1,J)
        G=(1+Fr(7,J*J))/(q*(3-2*q))
        assert G**J<=q**(J+12)
        worst=0
        count=0
        for ws in ([1]*(4*J),[3]+[1]*(4*J),[19]*(3*J),[33,22,17,15]+[4]*(2*J),
                   [2**(3*J)]+[1]*(2*J),[101-i%97 for i in range(3*J)]):
            indices=set((0,1,J//2,J-1,J,J+1,len(ws)-2,len(ws)-1))
            for i in indices:
                worst=max(worst,probe(ws,i,J))
                count+=1
        print('J',J,'weighted schedules',count,'upper ratio',G,'worst ratio floor x 10^6',int(worst*10**6))
    q=Fr(9,5)
    assert 2*sum(q**j for j in range(8))/(1-q**8/128)<2048<q**13 and q**6>32
    for J in (64,256,1024,4096,16384):schedule(J)


if __name__=='__main__':
    main()
