"""Arithmetic checks for the public power-basis stabilizer at one representative large degree."""
from power_star import field
def check(m):
    f,q,mul,power,_=field(m)
    theta=3
    def ord_(x):
        v=x;r=1
        while v!=1:
            r+=1;v=mul(v,x)
            assert r<q
        return r
    R=ord_(theta)
    I=set(range(m));perms=[]
    for j in range(m):
        k=3**j%R
        for shift in I:
            im=tuple((shift+k*i)%R for i in range(m))
            if set(im)==I:perms.append((j,shift,im))
    assert f[:2]==(1,0) and R>=m+2
    assert len(perms)<=2
    print('m',m,'first f coefficients low-to-high',f,'order(theta)',R,'semilinear basis permutations',perms)
if __name__=='__main__':check(6)
