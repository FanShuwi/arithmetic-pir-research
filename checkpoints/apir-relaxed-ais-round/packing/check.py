"""Exercise every native seed and both full query marginals for the packed-mask branch."""
from collections import Counter
from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path


def previous_field_oracle():
    base = Path(__file__).resolve().parents[2]
    for directory in ("apir-full-ais-round", "full-model"):
        path = base / directory / "native" / "check.py"
        if path.exists():
            spec = spec_from_file_location("baseline_native", path)
            module = module_from_spec(spec)
            spec.loader.exec_module(module)
            return module
    raise FileNotFoundError("The pinned full-AIS native/check.py field oracle is required")


def check(f, oracle, n=2):
    # The data include a generator whenever its degree exceeds the capped fallback.
    x = 1 if f.e == 1 else f.p
    data = [1, x]
    assert n == len(data)
    recovered_width = list(range(1 << n))
    laws = []
    failures = []
    queries = {}
    for target in range(n):
        left, right = Counter(), Counter()
        mistakes = 0
        for t in range(f.size):
            admissible = all(f.power(t, f.p**j) != t for j in range(1, n))
            basis = [f.power(t, j) for j in range(n)]
            for mask in recovered_width:
                sites = []
                for site, local in enumerate((mask, mask ^ (1 << target))):
                    bits = [(local >> j) & 1 for j in range(n)]
                    if admissible:
                        packed = oracle.pack(f, basis, bits)
                        query = (1, t, packed)
                        if query not in queries:
                            decoded = oracle.solve(f, basis, packed)
                            assert decoded == bits
                            queries[query] = oracle.pack(f, data, decoded)
                        answer = queries[query]
                    else:
                        # The finite fallback's answer contains the database for its promised
                        # degrees and a dummy beyond its cap. Its mask is independent of t.
                        query = (0, site, local)
                        answer = tuple(data) if f.e <= 2*n else (0,)*n
                    sites.append((query, answer))
                left[sites[0][0]] += 1
                right[sites[1][0]] += 1
                if admissible:
                    value = f.add(sites[1][1], f.neg(sites[0][1]))
                    if mask >> target & 1:
                        value = f.neg(value)
                else:
                    value = sites[0][1][target]
                mistakes += (value != data[target])
        laws.append((left, right))
        failures.append(Fraction(mistakes, f.size * (1 << n)))
    assert all(law == laws[0] for law in laws)
    assert max(failures) <= Fraction(1, 1 << n)
    eligible = sum(all(f.power(t, f.p**j) != t for j in range(1,n))
                   for t in range(f.size))
    assert max(failures) == (0 if f.e <= 2*n else Fraction(f.size-eligible, f.size))
    print(f"F_{f.p}^{f.e}: {eligible}/{f.size} usable generators, "
          f"worst error {max(failures)}, both TVs zero, {n*f.size*(1 << n)} honest target/seeds")


if __name__ == "__main__":
    native = previous_field_oracle()
    for p, modulus in ((2, [1,1]), (3,[1,0,1]), (2,[1,0,1,0,0,1])):
        check(native.Field(p, modulus), native)
