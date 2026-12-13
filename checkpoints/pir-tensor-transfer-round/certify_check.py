"""Exact common-direction and two-round simulation checks, CERTIFY.md."""
from collections import Counter
from itertools import product

def bit(x,j): return (x>>j)&1
def parity(x): return x.bit_count()&1
def basis_image(H):
    z=[0]
    for h in H: z.extend([h^w for w in z])
    return z
def degree(f):
    a=list(f)
    for j in range(len(a).bit_length()-1):
        for i in range(len(a)):
            if bit(i,j): a[i]^=a[i^(1<<j)]
    return max((i.bit_count() for i,c in enumerate(a) if c),default=-1)
def exhaustive():
    # Every nonzero Boolean polynomial on 3 variables, with all 3 columns.
    hit=Counter()
    for mask in range(1,256):
        f=[bit(mask,x) for x in range(8)]
        r=degree(f)
        misses=0
        for H in product(range(8),repeat=3):
            table=[f[z] for z in basis_image(H)]
            if degree(table)<r:
                misses+=1
            else:
                # The same restriction must work on all eight translates.
                ss=set(basis_image(H))
                assert all(any(f[x^z] for z in ss) for x in range(8))
        assert misses*8 <= 512*((1<<r)-1)
        hit[r,misses]+=1
    print('top loss in 512 three-column maps x 255 nonzero indicators',sorted(hit.items()))

def Q(x): return parity(x&(x>>1)&85)
def c(x): return bit(x,0)*bit(x,2)
def d(x): return bit(x,4)*bit(x,6)
def q(a,x): return parity(a&x)^Q(x)
def testspace(masks):
    # A receives a, sends c. B receives b=a+e_i and t=u+c, returns d and
    # q(b,x)+td. A receives r=v+d and returns q(a,x)+rc. All binary.
    # At Y=0 the response transcript is zero, so c=d=q(a,x)=q(b,x)=0
    # is exactly the replay cell independently of u,v.
    n=8
    sub=[x for x in range(256) if all(not parity(x&z) for z in masks)]
    H=[]
    for x in sub:
        if x not in basis_image(H): H.append(x)
    image=basis_image(H)
    assert sorted(image)==sub
    def rows(f):
        # Truth tables indexed by parameter vectors, using d-1 data degrees.
        top=[]
        for z in image:
            top.append(f(z)^f(0))
        for j,h in enumerate(H):
            g=f(h)^f(0)
            for y in range(len(image)): top[y]^=bit(y,j)*g
        tests=[]
        for x in range(256):
            sent=[f(x)]+[f(x^h)^f(x) for h in H]
            ones=sum(z<<j for j,z in enumerate(sent[1:]))
            mask=0
            for y,z in enumerate(image):
                restored=sent[0]^parity(ones&y)^top[y]
                assert restored==f(x^z)
                mask|=(1^restored)<<y
            tests.append(mask)
        return tests
    C,D=rows(c),rows(d)
    masks_q=[rows(lambda x,a=a:q(a,x)) for a in range(256)]
    target=[]
    for i in range(n): target.append(sum(bit(z,i)<<y for y,z in enumerate(image)))
    misses=0
    for i,a in product(range(n),range(256)):
        b=a^(1<<i)
        blocked=False
        for x,cc,dd,left,right in zip(range(256),C,D,masks_q[a],masks_q[b]):
            opts=cc&dd&left&right
            if not opts: blocked=True
            assert (opts&target[i])==bit(x,i)*opts
        misses+=int(blocked)
    print('directions',H,'blocked scripts up to uniform pads',misses,'out of 2048')
    return misses

def interactive():
    trials=0
    for x in range(256):
        ref=None
        for i in range(8):
            lx=Counter()
            rx=Counter()
            for a,u,v in product(range(256),range(2),range(2)):
                b=a^(1<<i)
                t=u^c(x)
                r=v^d(x)
                w=q(b,x)^t*d(x)
                y=q(a,x)^r*c(x)
                lx[a,c(x),r,y]+=1
                rx[b,t,d(x),w]+=1
                assert bit(x,i)==y^w^r*c(x)^t*d(x)
                trials+=1
            if ref is None: ref=lx,rx
            assert (lx,rx)==ref
    print('real tapes x inputs',trials,'two local TVs zero')

if __name__=='__main__':
    exhaustive()
    interactive()
    assert testspace((255,15,51))==0
    assert testspace((255,15,51,85))==1472
