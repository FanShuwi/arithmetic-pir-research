"""Check exact coefficient lifts on two inseparable recoveries and a mixed one."""
from itertools import product


def convolution(f,g,p,m):
    return [sum(f[x]*g[k-x] for x in range(k+1))%p for k in range(m+1)]


def plus(f,g,p):
    return [(x+y)%p for x,y in zip(f,g)]


def power(f,k,p,m):
    r=[1]+[0]*m
    for _ in range(k):r=convolution(r,f,p,m)
    return r


def obs(x,p,m,i):
    return [[y,int(i==k)]+[0]*(m-1) for k,y in enumerate(x)]


def characteristic_two():
    # Left = (x+y,x+z), right=xy+yz+xz. Right+(x+y)(x+z)=x^2.
    # All ordinary gradients have even parity.
    p=2
    count=0
    for v in product(range(2),repeat=3):
        gradients=[]
        row=[]
        for i in range(3):
            x,y,z=obs(v,2,2,i)
            a=plus(x,y,p)
            b=plus(x,z,p)
            c=plus(plus(convolution(x,y,p,2),convolution(x,z,p,2),p),convolution(y,z,p,2),p)
            gradients.append([a[1],b[1],c[1]])
            assert plus(convolution(a,b,p,2),c,p)==power(x,2,p,2)
            row.append((c[2]+a[1]*b[1])%2)
            count+=1
        assert row==[1,0,0] and all(sum(r)%2==0 for r in zip(*gradients))
    print('binary mixed order-two row tests',count,'ordinary gradients fail, Hasse rows recover')


def torus():
    # F=x^2 y, G=x y^3. G=F^3/x^5. Differentiate formally at x!=0.
    # The right coefficient at order five is zero.
    p=5
    count=0
    for v in product(range(1,5),repeat=2):
        row=[]
        for i in range(2):
            x,y=obs(v,p,5,i)
            f=convolution(power(x,2,p,5),y,p,5)
            g=convolution(x,power(y,3,p,5),p,5)
            assert convolution(g,power(x,5,p,5),p,5)==power(f,3,p,5)
            assert g[5]==0
            cf=(-pow(f[0],3,p)*pow(x[0],-10,p))%p
            assert cf!=0
            lhs=(g[5]-power(f,3,p,5)[5]*pow(x[0],-5,p))%p
            row.append(lhs*pow(cf,-1,p)%p)
            count+=1
        assert row==[1,0]
    print('torus order-five row tests',count,'ordinary gradients fail, Hasse rows recover')


def twisted():
    # f=(x+y)^4, g=y^2, where f+g^2=x^4. Both first derivatives vanish.
    count=0
    for v in product(range(2),repeat=2):
        for i in range(2):
            x,y=obs(v,2,4,i)
            f=power(plus(x,y,2),4,2,4)
            g=power(y,2,2,4)
            assert f[1]==g[1]==0
            assert (f[4]+g[2]**2)%2==(i==0)
            count+=1
    print('both arguments inseparable, order four tests',count)


if __name__=='__main__':
    characteristic_two()
    torus()
    twisted()
