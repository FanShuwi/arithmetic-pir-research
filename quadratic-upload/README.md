# Quadratic upload and the low-initial-support split

Private research checkpoint, 2026-12-10. This follows the independently checked subcubic word-reduction construction. Put \(a\asymp\log\log N\).

- **Whole protocol:** the two uploads and the logical first reply have logarithmic lengths \(\Theta(a^2)\). The terminal reply still costs \(\Theta(a^2\log a)\) in the logarithm. Under the AIS shared-answer, equal-width convention both replies are padded to that width. Total communication remains \(2^{\Theta(a^2\log a)}\) native field elements.
- **Restricted obstruction:** over \(\mathbb F_3\), with the audited queries and first reply fixed, the second reply alone needs logarithmic length \(\Omega(a^2\log a)\). The argument covers nonlinear second replies and joint decoding for those fixed queries and first reply. It is not a lower bound for the model.
- **Separate low-initial-support contribution:** for \(v=\lceil\log_2(a+2)\rceil\) and \(R=2^{\lfloor a/(v+1)\rfloor}\), the contributions with initial support at most \(R\) can be handled independently. The four logical logarithmic costs are \(O(a^2/v),O(a^2/v),O(a^2),O(a^2)\). This is not a full protocol improvement. The high-initial-support study is separate and not included here.

## Files and verification

- [Work's proof notes](arithmetic-pir-quadratic-upload.md) and [PDF](arithmetic-pir-quadratic-upload.pdf).
- [Original exact-check script](verify_quadratic_upload.py) and [replay log](VERIFY.log).
- [Codex's independent audit, including the low-support split](CODEX-AUDIT.md). This preserves the final audit report. The additional replay sources and logs referenced in it remain in the original [Codex session](https://chatgpt.com/codex/6b109af3-a040-83e9-b6ed-505c450c803f); those originals are not part of this snapshot.
- [Checksums](SHA256SUMS).

The general proofs are mathematical arguments; the finite checks are not end-to-end formalization.

