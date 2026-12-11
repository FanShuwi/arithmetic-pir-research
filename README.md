# Two-server arithmetic PIR: research archive

Private working archive for the cyclotomic constructions. The earlier interpolation-based paper remains separate in [`arithmetic-pir`, v0.1.5](https://github.com/FanShuwi/arithmetic-pir/tree/v0.1.5).

For the current research and reproducible results, start with the [checkpoint index](checkpoints/README.md).

| Snapshot | Total communication in native field elements | Status |
| --- | --- | --- |
| Subcubic | $2^{\Theta((\log\log N)^2\log\log\log N)}$ for the allocated messages | Current result; independently checked. [Proof](arithmetic-pir-subcubic.md) · [PDF](arithmetic-pir-subcubic.pdf) · [Checks](verify_subcubic_pir.py) · [Audit and generator corrections](SUBCUBIC-AUDIT.md) |
| Cubic | $2^{O((\log\log N)^3)}$ | Independently checked predecessor. [Proof](arithmetic-pir-cubic.md) · [PDF](arithmetic-pir-cubic.pdf) · [Checks](verify_cubic_pir.py) |
| Quartic | $2^{O((\log\log N)^4)}$ | Independently checked predecessor. [Proof](arithmetic-pir-cyclotomic-reduction.md) · [PDF](arithmetic-pir-cyclotomic-reduction.pdf) · [Checks](verify_cyclotomic_pir.py) |

All three constructions operate over arbitrary finite fields with one round, two servers, exact privacy for each server's entire query, and zero error for every fair-bit seed. The cubic version uses the strict AIS interface: a common answer circuit, a fixed role bit in each query, and equal-width replies. Its circuits are uniformly generated in polynomial time.

Read [AUDIT.md](AUDIT.md) for the independent cubic audit, including two clarifications to Section 6. Read [RESEARCH.md](RESEARCH.md) for the bottleneck, the limits of the negative results, and the next research question. The original reports are preserved as snapshots, not silently edited in place. Finite tests and the Lean threshold proof do not constitute an end-to-end formalization.

## Reproduce the original finite checks

```sh
python3 verify_subcubic_pir.py
python3 verify_cubic_pir.py
python3 verify_cyclotomic_pir.py
```

## References

- Applebaum, Ishai, and Shechter, [arithmetic PIR and its model](https://eprint.iacr.org/2026/1224).
- Ragavan, [Doubly-Efficient 2-Server PIR with Quasi-Polylogarithmic Communication, v2](https://hexagonmath.org/2612.01006v2).
- Ball, Podolskii, and Prior, [their two-server bit PIR construction](https://arxiv.org/abs/2612.15483).
