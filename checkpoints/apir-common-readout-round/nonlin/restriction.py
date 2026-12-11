"""Binary projective-plane case. Check every true edge and every database restriction."""
from fractions import Fraction
from itertools import product
from check import monomials, scalar, universal_rows

def span(rows):
    seen = {0}
    for row in rows:
        seen.update({x ^ row for x in seen})
    return seen

def gap(A, B):
    # Uniform on A and B expresses the coset overlap as |A intersect B|/max(|A|,|B|).
    return (max(len(A), len(B)) // len(A & B)).bit_length() - 1

def main():
    pts = [v for v in product(range(2), repeat=3) if any(v)]
    features = [monomials(v, 2) for v in pts]
    lines = [[j for j,z in enumerate(pts) if sum(x*y for x,y in zip(a,z))%2==0] for a in pts]
    C, _ = universal_rows(7, lines)
    physical_rows = []
    for seed in range(16):
        bits = [scalar([(seed >> k) & 1 for k in range(4)], z, 2) for z in features]
        physical_rows.append([sum(((entry & 1) * b) << j for j,(entry,b) in enumerate(zip(row,bits))) for row in C])
    seen, aligned, overlap_checks = 0, 0, 0
    for J in range(128):
        spaces = [span([w & J for w in rows]) for rows in physical_rows]
        law = [sum((Fraction(int(x in U), 16*len(U)) for U in spaces), Fraction()) for x in range(128)]
        assert sum(law)==1
        for a,S in enumerate(lines):
            shift = 1 + sum(bit << (k+1) for k,bit in enumerate(features[a]))
            for i in S:  # A stronger test: every incident choice, including any perfect matching.
                if not J & (1 << i): continue
                ov = sum(min(w, law[x ^ (1 << i)]) for x,w in enumerate(law))
                low = Fraction()
                for seed,U in enumerate(spaces):
                    V = spaces[seed ^ shift]
                    assert any((x ^ (1 << i)) in V for x in U)
                    g = gap(U, V)
                    low += Fraction(1, 16*(1 << g))
                    if all(j==i or not (J & (1 << j)) for j in S):
                        assert g<=1
                        aligned += 1
                    seen += 1
                assert ov>=low
                overlap_checks += 1
    print(f"Fano plane: {seen} restricted honest edge/target cases; {aligned} requiring gap <= 1; {overlap_checks} exact mixture-overlap inequalities")

if __name__ == '__main__':
    main()
