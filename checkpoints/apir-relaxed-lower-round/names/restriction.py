"""Use two independently protected data coordinates, then quotient by one public row."""
from check import Field, basis_rows, contains


def main():
    f = Field(101)
    k, m, n, block = 2, 24, 26, 12
    one = tuple(int(j == 0) for j in range(m))
    # This annihilator sets a combination of D and Z, not just a protected coordinate.
    annihilator = one+(1,1)
    lifted_zero = (0,)*n
    g = 2
    shifts = [f.power(g,i) for i in range(m)]
    assert len(set(shifts))==m
    signatures = [(1,s) for s in shifts]+[(1,0),(0,1)]
    targets = [tuple(int(i==j) for j in range(m))+signatures[i] for i in range(n)]
    survivors = [i for i,s in enumerate(signatures) if not contains(f,[(1,1)],s)]
    assert len(survivors)==n-1
    curves = [tuple(f.power(t,j) for j in range(block)) for t in range(f.q)]
    contexts = [0,1,21,42,0x55555,0x8888]  # each is an actual old binary mask
    trials = 0
    bestleft = bestright = 0

    def hit(left, right, target, menu, role):
        # Represent target by both sides modulo the restricted annihilator.
        # Require the actual selected row of the indicated side to be in the menu mod that annihilator.
        equations=[]
        for name, rows in [('L',left),('R',right)]:
            for row in rows:
                equations.append(row+(row if role==name else lifted_zero))
        equations += [annihilator+lifted_zero,lifted_zero+annihilator,
                      lifted_zero+menu]
        return contains(f,basis_rows(f,equations),target+lifted_zero)

    for i in (survivors[0],survivors[-2],survivors[-1]):
        beta=signatures[i]
        # One-dimensional menu chosen to capture a genuine readout at t=0.
        chosen=(curves[0]+(0,)*block, (0,)*block+curves[0])
        correction=f.dot_add(f.scale(beta[0],chosen[0]),f.scale(beta[1],chosen[1]))
        for mask in contexts:
            a=tuple((mask>>j)&1 for j in range(m))+(0,0)
            partner=mask^(1<<i)
            b=tuple((partner>>j)&1 for j in range(m))+(0,0)
            sign=f.neg(1) if ((mask>>i)&1) else 1
            left_menu=f.dot_add(f.scale(f.neg(sign),a),correction+(0,0))
            right_menu=f.dot_add(f.scale(sign,b),f.scale(f.neg(1),correction)+beta)
            lh=rh=0
            for wt in curves:
                added=(wt+(0,)*block, (0,)*block+wt)
                left=[a,added[0]+(0,0),added[1]+(0,0)]
                right=[b,f.scale(f.neg(1),added[0])+(1,0),f.scale(f.neg(1),added[1])+(0,1)]
                assert contains(f,basis_rows(f,left+right),targets[i])
                lh+=hit(left,right,targets[i],left_menu,'L')
                rh+=hit(left,right,targets[i],right_menu,'R')
                trials+=1
            # h=1, b_L=b_R=1, c=1, d_L=d_R=1, k=2.
            assert 1<=rh<=2*(1+1+1)
            assert 1<=lh<=2*(1+1+1+2+1)+2*(1+1+1)
            bestleft=max(bestleft,lh)
            bestright=max(bestright,rh)
    print(f'F_101: codimension 1, 2 protected records, {len(survivors)}/{n} nonexceptional target signatures; {trials} true edges with all linear combinations tested')
    print(f'F_101: largest exact one-menu hit counts after restriction: left={bestleft}, right={bestright}, of {f.q} scalar masks')


if __name__=='__main__':
    main()
