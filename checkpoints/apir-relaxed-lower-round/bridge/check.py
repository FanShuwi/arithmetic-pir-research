"""Exercise the field-uniform Boolean communication simulation on its two regimes."""
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def field_oracle():
    root = Path(__file__).resolve().parents[2]
    for name in ("apir-full-ais-round", "full-model"):
        source = root / name / "native" / "check.py"
        if source.exists():
            spec = spec_from_file_location("apir_replay_field", source)
            module = module_from_spec(spec)
            spec.loader.exec_module(module)
            return module
    raise FileNotFoundError("previous checkpoint native/check.py")


def toffoli(bits):
    a,b,c = bits
    return (a,b,c ^ (a & b))


def binary_answer(mask, plane):
    sums = [0,0,0]
    for j, bit in enumerate(plane):
        sums[j % 3] ^= ((mask >> j) & 1) * bit
    return toffoli(sums)


def check_small():
    oracle = field_oracle()
    field = oracle.Field(3, [1,0,1])
    n = 6
    # In this quadratic field the first record outside the prime field is a generator.
    data = [3, 5, 7, 8, 1, 2]
    g = next(x for x in data if field.power(x,field.p) != x)
    basis = [1,g]
    coordinates = [oracle.solve(field,basis,x) for x in data]
    digit_count = (field.p-1).bit_length()
    cap = field.p.bit_length()-1
    assert binary_answer(3,[1,1,0,0,0,0]) != tuple(x^y for x,y in zip(
        binary_answer(3,[1,0,0,0,0,0]), binary_answer(3,[0,1,0,0,0,0])))
    def reply(mask):
        output = [[binary_answer(mask,[(row[j] >> k) & 1 for row in coordinates])
                   for k in range(digit_count)] for j in range(len(basis))]
        slots = []
        for slot in range(3):
            for part in range(2):
                digits = [sum(output[j][k][slot] << (k-part*cap)
                              for k in range(part*cap,min((part+1)*cap,digit_count)))
                          for j in range(len(basis))]
                slots.append(oracle.pack(field,basis,digits))
        return g,slots

    def unpack(packet):
        header,slots=packet
        digits=[oracle.solve(field,[1,header],w) for w in slots]
        return [[toffoli(tuple((digits[2*s+k//cap][j] >> (k%cap))&1
                                for s in range(3))) for k in range(digit_count)]
                for j in range(len(basis))]
    masks=list(range(1 << n))
    all_answers={r:unpack(reply(r)) for r in masks}
    for i,x in enumerate(data):
        assert Counter(r^(1<<i) for r in masks) == Counter(masks)
        for r in masks:
            left,right=all_answers[r],all_answers[r^(1<<i)]
            decoded = [sum((left[j][k][i%3] ^ right[j][k][i%3]) << k
                           for k in range(digit_count)) for j in range(len(basis))]
            assert oracle.pack(field,basis,decoded)==x
    print(f"F9: nonlinear 3-slot Boolean answers, 2 basis directions, {n*len(masks)} true edges")


def check_large(p, length=3, n=7):
    data=[(5*j*j+2*j+1)%p for j in range(n)]
    blockmask=(1<<length)-1
    def encode(mask):
        return tuple((mask>>off)&blockmask for off in range(0,n,length))
    def read(blocks):
        bits=[]
        for block in blocks:
            # Equality lookup on native values, not a bit inspection of the native input.
            bits.extend(sum((block-label)%p==0 for label in range(1<<length)
                            if label&(1<<k)) for k in range(length))
        return sum(v*b for v,b in zip(data,bits))%p
    masks=list(range(1<<n))
    ans={r:read(encode(r)) for r in masks}
    for i,x in enumerate(data):
        assert Counter(encode(r^(1<<i)) for r in masks) == Counter(encode(r) for r in masks)
        for r in masks:
            assert (1-2*((r>>i)&1))*(ans[r^(1<<i)]-ans[r])%p == x
    print(f"F{p}: {len(encode(0))} radix-{1<<length} blocks per name, {n*len(masks)} true edges")


if __name__ == "__main__":
    check_small()
    for prime in (11,17):
        check_large(prime)
