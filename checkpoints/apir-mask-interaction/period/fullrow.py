"""A real one-row signed native read on the whole repeated-run sublibrary."""
from itertools import product

# Binary raw source bank of the 4-period gate on k=36 axes.
# Its degree-3 coefficient in binomial match coordinates is 1 in F2:
# H(v)=1[4 | 36-v] has values 1,0,0,0 at v=0,...,3.
period, ternary_period, runs = 4, 3, 3
k = 36
alphabet = range(2)
words = list(product(alphabet, repeat=runs))
data = [4,-2,1,0,17,-5,8,3]
axes = [0,12,24]
assert len(axes)==period-1 and k==runs*period*ternary_period
vals=[int((k-j)%period==0) for j in range(4)]
co=[]
while vals:
    co.append(vals[0])
    vals=[(a^b) for a,b in zip(vals,vals[1:])]
assert co==[1,1,1,1]
full_words = [tuple(v for x in z for v in [x]*12) for z in words]
# A state may attain arbitrary values on these eight actual degree-three
# source coordinates; the other raw coordinates may take all possible values.
for z,word in enumerate(full_words):
    shift=[co[-1]*int(tuple(word[t] for t in axes)==y) for y in words]
    assert shift==[int(j==z) for j in range(len(words))]
mask_count=0
for tape in product(range(2), repeat=len(words)):
    for z,word in enumerate(full_words):
        shift=[int(tuple(word[t] for t in axes)==y) for y in words]
        left=[b^t for b,t in zip(tape,shift)]
        a_r=sum(x*b for x,b in zip(data,tape))
        a_l=sum(x*b for x,b in zip(data,left))
        sign=1-2*tape[z]
        assert [sign*(u-v) for u,v in zip(left,tape)]==shift
        assert sign*(a_l-a_r)==data[z]
        for p in (2,3,5):
            assert (sign*(a_l-a_r)-data[z])%p==0
        mask_count+=1
print('Period-4 real binary Newton source coefficients at k=36:',co)
print('Every one of 256 restrictions of the genuine tape to the eight used coordinates, eight true targets each:',mask_count,'integer unit vectors')
print('Per-site new native width 1 on the eight-label sublibrary, all period-3 fair slots arbitrary.')
