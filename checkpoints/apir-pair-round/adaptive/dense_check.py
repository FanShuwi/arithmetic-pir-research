"""Dense comparison, with physical single moment tables and exact integer collisions."""
from itertools import product
from random import Random
from fractions import Fraction

B = 6
M = 1 << B
MODULUS=2*M  # all subsets of a single full child name: r=M
BLOCK_WIDTH=8
BLOCKS=M//BLOCK_WIDTH

def all_subsets(v):
    u=v
    while True:
        yield u
        if not u: return
        u=(u-1)&v

def mom_from_low(keys):
    return [(MODULUS-2) + sum(keys[z] for z in range(M) if z&u==u)%2 for u in range(M)]

def child_rows(q):
    return [sum(((-1)**u.bit_count()) * q[z|u] for u in all_subsets((M-1)^z))%2
            for z in range(M)]

def singleton_word(q):
    return sum((q[1<<d]%2)<<d for d in range(B))

def shift(q,i):
    return [(a+int(u&i==u))%MODULUS for u,a in enumerate(q)]

def comparison(word,z,b):
    return int((b^word)<=z)

def test():
    rng=Random(421)
    first=[rng.randrange(2) for _ in range(M)]
    second=[rng.randrange(2) for _ in range(M)]
    q1=mom_from_low(first);q2=mom_from_low(second)
    assert child_rows(q1)==first and child_rows(q2)==second
    left_word=singleton_word(q1)^singleton_word(q2)
    right_rows={j:child_rows(shift(q2,j)) for j in range(M)}
    for i in range(M):
        assert child_rows(shift(q1,i))==[a^(i==z) for z,a in enumerate(first)]
        assert right_rows[i]==[a^(i==z) for z,a in enumerate(second)]
        assert singleton_word(shift(q1,i))==singleton_word(q1)^i
    star=0
    for z in range(0,M,2):
        for offset in range(0,M,2):
            differences=[comparison(offset,z,b)-comparison(offset^1,z,b) for b in range(M)]
            pair=(z^offset,(z^offset)^1)
            assert differences[pair[0]]==1 and differences[pair[1]]==-1
            assert sum(bool(v) for v in differences)==2
            star+=1
    # Every possible ternary or binary field sees the same true triangular minors.
    k=4; interval=M//(4*k)
    for test_index in range(40):
        export=rng.randrange(M)
        columns=[(interval*2*j+rng.randrange(interval))^export for j in range(2*k)]
        rows=[interval*(2*j+1)+rng.randrange(interval) for j in range(2*k)]
        for i,z in enumerate(rows):
            assert [comparison(export,z,b) for b in columns]==[int(j<=i) for j in range(2*k)]

    local_blocks=0
    for offset in range(M):
        nonconstant=0
        for A,C in product(range(BLOCKS),repeat=2):
            if A==(C^(offset//BLOCK_WIDTH)):
                nonconstant+=1
            else:
                val=comparison(offset,A*BLOCK_WIDTH,C*BLOCK_WIDTH)
                assert all(comparison(offset,z,h)==val
                           for z in range(A*BLOCK_WIDTH,(A+1)*BLOCK_WIDTH)
                           for h in range(C*BLOCK_WIDTH,(C+1)*BLOCK_WIDTH))
                local_blocks+=1
        assert nonconstant==BLOCKS

    def amp(addr, z):  # arbitrary endpoint-specific native integer weights
        return (addr + 3*z + (addr & z).bit_count())%3

    invisible=0; example=None
    # Both projections true. Build witnesses using identical restricted coefficient columns.
    for i,j in product(range(M),repeat=2):
        right_word=singleton_word(shift(q1,i))^singleton_word(shift(q2,j))
        assert right_word==left_word^i^j
        A=i//BLOCK_WIDTH; C=j//BLOCK_WIDTH
        if any(A==(C^(offset//BLOCK_WIDTH)) for offset in (left_word,right_word)):
            continue
        z2=next((z for z in range(A*BLOCK_WIDTH,(A+1)*BLOCK_WIDTH)
                 if z!=i and first[z]==first[i] and amp(left_word,z)==amp(left_word,i)),None)
        b2=next((u for u in range(C*BLOCK_WIDTH,(C+1)*BLOCK_WIDTH)
                 if u!=j and right_rows[j][u]==right_rows[j][j]
                 and amp(right_word,u)==amp(right_word,j)),None)
        if z2 is None or b2 is None:continue
        # g=e_i-e_z2, h=e_j-e_b2, unit at (i,j) over Z.
        # First role's old full first tensor and second role's full second tensor vanish.
        assert first[i]-first[z2]==0 and right_rows[j][j]-right_rows[j][b2]==0
        for off in (left_word,right_word):
            val=sum(sg*sh*amp(off,z)*amp(off,u)*comparison(off,z,u)
                    for z,sg in ((i,1),(z2,-1)) for u,sh in ((j,1),(b2,-1)))
            assert val==0
        invisible+=1
        if example is None and first[i]==right_rows[j][j]==1 and left_word!=right_word:
            example=i,j,z2,b2,left_word,right_word
    assert example is not None
    print('honest full child r=64, m=128, all 64 directions flip just their physical key')
    print('signed isolated adjacent-pair differences:',star,'; exact triangular minors:',40)
    print('ordinary coarse rectangles on all 64 mask words:',local_blocks)
    print('two-sided integral invisible ranks on 4096 independent targets for the chosen honest root:',
          invisible,'example (i,j,z2,b2,maskL,maskR):',example)
    print('all-edge success probability upper bound at M=64,T=8,H_L=H_R=c_L=c_R=u=v=1:',
          2*Fraction(1,8)+8*Fraction(4,64))

if __name__=='__main__':
    test()
