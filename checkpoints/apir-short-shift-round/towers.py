"""Bit-plane replay on every valid input. No aid from a decoding library."""
from itertools import combinations,product
from functools import lru_cache
from collections import Counter
from fractions import Fraction as Q


def cases(s,t):
    for k in range(t+1):
        yield from combinations(range(s),k)


def check(arities,codes,b,t,D,l):
    # codes contains generator columns over F_2
    s,c = max(codes).bit_length(),len(codes)
    full=(1<<s)-1
    sizes=[1]
    for a in arities:
        sizes.append(a*sizes[-1])
    assert sizes[-1]==s
    def encode(z):
        v=0
        for j,x in enumerate(codes):
            if z>>j&1:
                v ^= x
        return v
    C=[encode(z) for z in range(1<<c)]
    assert len(set(C))==1<<c
    def distance(B):
        v = [((w&B).bit_count()) for w in C if w&B]
        return min(v,default=B.bit_count()+1)
    leveldist=[]
    for h in sizes:
        leveldist.append(min(distance(((1<<h)-1)<<j) for j in range(0,s,h)))
    delta=min(Q(d,h) for d,h in zip(leveldist,sizes))
    theta=delta/2
    alpha=(delta-theta)/2
    assert t/(theta*alpha)+Q(D-1,l)<delta*s
    msgs=1<<(b*c)
    # One bit per case, with the low c*b bits of its index ranging over Y.
    error_map=[{} for j in range(b)]
    n=0
    for indices in cases(s,t):
        for vals in product(range(1,1<<b),repeat=len(indices)):
            for j in range(b):
                mask = sum(((val>>j)&1)<<i for val,i in zip(vals,indices))
                error_map[j].setdefault(mask,[]).append(n)
            n+=1
    N=n*msgs
    allbits=(1<<N)-1
    repeat=allbits//((1<<msgs)-1)
    truth=[sum((m>>z&1)<<m for m in range(msgs))*repeat for z in range(c*b)]
    assert msgs%8==0
    planes=[]
    for j in range(b):
        local={}
        for mask,inds in error_map[j].items():
            vec=bytearray(N//8)
            for pos in inds:
                vec[pos*(msgs//8):(pos+1)*(msgs//8)]=b'\xff'*(msgs//8)
            local[mask]=int.from_bytes(vec,'little')
        assert sum(local.values())==allbits
        planes.append(local)
    def node(i,h):
        return ((1<<h)-1)<<(i//h*h)
    @lru_cache(None)
    def good(B):
        out=full
        for h in sizes:
            for j in range(0,s,h):
                A=node(j,h)
                if (A&B).bit_count()>theta*h:
                    out&=~A
        assert (full^out).bit_count()<=B.bit_count()/theta
        return out
    @lru_cache(None)
    def represent(available,z):
        sols={0:0}
        for i in range(s):
            if available>>i&1:
                val=sum(((x>>i)&1)<<k for k,x in enumerate(codes))
                for w,chosen in list(sols.items()):
                    sols.setdefault(w^val,chosen|(1<<i))
                if 1<<z in sols:
                    return sols[1<<z]
        raise AssertionError
    @lru_cache(None)
    def decode(A,i,j):
        # Received word is EY xor error. Test all possible codeword differences
        # on the surviving positions, using uniqueness in the decoding ball.
        d=distance(A)
        bit=0
        for k,gen in enumerate(codes):
            if gen>>i & 1:
                bit ^= truth[j*c+k]
        out=0
        for e,group in planes[j].items():
            if A.bit_count()==1:
                val=e>>i&1
            else:
                matches={(x>>i)&1 for x in C if 2*((x^e)&A).bit_count()<d}
                if not matches: # specified zero extension
                    continue
                assert len(matches)==1
                val=matches.pop()
            out |= group & (allbits^bit if val else bit)
        return out
    hit,active=Counter(),Counter()
    @lru_cache(None)
    def branch(indices,B,ordinary):
        if not indices:
            return allbits
        j,z=divmod(indices[0],c)
        avail=good(B)
        counts=Counter(ordinary)
        for r,val in counts.items():
            if val>=l:
                avail &= ~(1<<r)
        assert (full^avail).bit_count()<delta*s
        used=represent(avail,z)
        out=0
        for i in range(s):
            if not (used>>i&1):
                continue
            prev=decode(1<<i,i,j)
            out ^= prev & branch(indices[1:],B,ordinary+(i,))
            for k in range(1,len(sizes)):
                child=node(i,sizes[k-1])
                A=node(i,sizes[k])
                assert i in range(s) and (B&A).bit_count()<=theta*sizes[k]
                v=decode(A&~B,i,j)
                witness=prev^v
                hit[k]+=1
                for e,group in planes[j].items():
                    if ((e&child&~B).bit_count()<alpha*sizes[k-1] and
                        (e&A&~B).bit_count()<alpha*sizes[k]):
                        assert not (witness&group)
                if witness and (B|child).bit_count()<=t/alpha:
                    active[k]+=1
                    out ^= witness & branch(indices[1:],B|child,ordinary)
                prev=v
        return out
    nb=0
    for indices in cases(c*b,D):
        want=allbits
        for z in indices:
            want &= truth[z]
        assert branch(indices,0,())==want
        nb+=1
    print("sizes",sizes,"distances",leveldist,"c,b,t,D,l",(c,b,t,D,l))
    print("all branches",sorted(hit.items()),"nonzero kept",sorted(active.items()))
    print("messages",msgs,"error patterns",n,"basis functions",nb,"checks",N*nb)
    return N*nb


if __name__=="__main__":
    num=check((3,3,3),((1<<27)-1,),4,2,4,1)
    h=18
    num+=check((3,2,3,3),((1<<(2*h))-1,((1<<(2*h))-1)<<h),3,1,6,1)
    print("total",num)
