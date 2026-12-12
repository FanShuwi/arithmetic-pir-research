"""Check the homogeneous quotient construction in FIBER-PASS.

This test uses an elementary, unbalanced empty-donor move for three rows,
not the asymptotic occupancy estimate. It checks all tensor test coordinates
and each leaf's mark restrictions exactly, without a random test vector.
"""
from collections import Counter
from functools import cache


def bit(a,b):
    return (a&b).bit_count() & 1


def join(rows):
    s = [0]
    for v in rows:
        s += [x^v for x in s]
    return tuple(sorted(s))


def flags(m,h,D):
    e = (1<<m)-1
    initial = tuple(1<<j for j in range(m))

    def visit(x,depth,dual,primal,slots,marks,path):
        # x is an ambient representative of the point in the quotient.
        # Stop at the special zero term, then expand all path differences.
        assert len(path)+depth==h
        assert all(not bit(t,w) for t in dual for w in path)
        assert all(bit(a,b)==(i==j) for i,a in enumerate(dual)
                   for j,b in enumerate(primal))
        yield path,slots,marks
        if not depth:
            return
        z=0
        for i,t in enumerate(dual):
            if bit(t,x):
                yield from step(z,depth,dual,primal,slots,marks,path,i)
                z ^= primal[i]
        assert (x^z) in join(path)

    def step(z,depth,dual,primal,slots,marks,path,i):
        alpha=dual[i]
        w=primal[i]
        active=[r for r,v in enumerate(slots) if r not in marks and v==alpha]
        if len(active)<=1:
            yield from visit(z,depth-1,dual[:i]+dual[i+1:],
                             primal[:i]+primal[i+1:],slots,marks+tuple(active),path+(w,))
            return
        empty=next(j for j,f in enumerate(dual) if all(
                   r in marks or v!=f for r,v in enumerate(slots)))
        beta,v=dual[empty],primal[empty]
        r=active[0]
        other=slots[:r]+(beta,)+slots[r+1:]
        yield from step(z,depth,dual,primal,other,marks,path,i)
        new=slots[:r]+(alpha^beta,)+slots[r+1:]
        ds=dual[:empty]+(alpha^beta,)+dual[empty+1:]
        ps=primal[:i]+(w^v,)+primal[i+1:]
        # The two new directions v,w+v add to w. Both points over the
        # removed direction use exactly the same new tensor.
        yield from step(z,depth,ds,ps,new,marks,path,empty)
        yield from step(z^v,depth,ds,ps,new,marks,path,i)

    yield from visit(e,h,initial,initial,(1,)*D,(),())


def check(m,h,D):
    tests = tuple(j for j in range(1<<m) if j.bit_count()<=h)
    count = Counter()
    answers = {j:0 for j in tests}

    @cache
    def odd_tests(W):
        # Pairs of identical terms cancel over the whole fiber W.
        return tuple(j for j in tests if sum(int(x&j==j) for x in W)%2)

    for path,forms,marks in flags(m,h,D):
        W=join(path)
        ell=len(path)
        d=len(marks)
        assert len(set(W))==1<<ell and len(set(marks))==d
        count[ell,d]+=1
        rest=[v for i,v in enumerate(forms) if i not in marks]
        assert all(not bit(v,w) for v in rest for w in path)
        mark_matrix=tuple(sum(bit(forms[i],w)<<k for k,w in enumerate(path))
                          for i in marks)
        assert len(set(join(mark_matrix)))==1<<d
        R=len(set(join(rest))).bit_length()-1
        b=(4*d+2)//3+3*(h-ell)
        assert d==0 or R+ell+b<=m
        # The m**D bits below are all ordered choices of one basis
        # input per slot, with each marked or unmarked input kept distinct.
        tensor=1
        for k,v in enumerate(forms):
            tensor=sum(tensor << (j*m**k) for j in range(m) if (v>>j)&1)
        for j in odd_tests(W):
            answers[j]^=tensor
    # At e=all ones and phi=e_0^*, only basis tuple (0,...,0)
    # evaluates nontrivially and every point monomial is one.
    assert set(answers.values())=={1}
    assert count[D,D]>0
    print(f'fibers m={m}, h={h}, D={D}: {sum(count.values())} leaves, '
          f'{len(answers)*m**D} moment equations, by (dimension,marks) {sorted(count.items())}')


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    check(11,3,3)
    check(14,4,3)
