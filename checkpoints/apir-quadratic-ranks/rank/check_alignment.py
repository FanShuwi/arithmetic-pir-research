"""Exact 2x2 checks for the quotient condition in phase_alignment.md."""


def bit(mask, row, col):
    return (mask >> (2 * row + col)) & 1


def main():
    accepted = 0
    for phase_ratio in range(16):
        for local_ratio in range(16):
            factors_by_edge = {}
            for x in range(2):
                for q in range(2):
                    values = {bit(phase_ratio, x, z) ^ bit(local_ratio, q, z)
                              for z in range(2)}
                    factors_by_edge[x, q] = values
            aligned = all(len(v) == 1 for v in factors_by_edge.values())
            if aligned:
                accepted += 1
                # Fix the shared query 0 for both targets.
                u = [next(iter(factors_by_edge[x, 0])) for x in range(2)]
                v = [bit(local_ratio, 0, z) for z in range(2)]
                assert all(bit(phase_ratio, x, z) == u[x] ^ v[z]
                           for x in range(2) for z in range(2))
            # Direct characterization of when a common column shape works.
            differences = {bit(mask, row, 0) ^ bit(mask, row, 1)
                           for mask in (phase_ratio, local_ratio)
                           for row in range(2)}
            assert aligned == (len(differences) == 1)
    assert accepted == 32
    print('256 quotient-table pairs; 32 align and all 32 admit row/column scalings')


if __name__ == '__main__':
    main()
