# Response to the independent model review

> Note (8 December 2026): "version 4" was an internal pre-release draft of the version 1.0.0 release, not a public version. Section numbers refer to version 1.0.0. This record is otherwise unchanged.

The review was commissioned from Anthropic Claude Opus 5.5 in a fresh Claude Code session. It received a problem statement first, then the version 4 manuscript, its exact source and the verification code. The frozen [review packet](qutrit-independent-review.zip) identifies the version it received. OpenAI Codex prepared the following response and the release version of the paper.

## Changes made in the release manuscript

- **Dimension of the fifth-power span.** Section 1 now proves that the twelve stabilizer fifth powers are linearly independent in a 21-dimensional symmetric space. Each row of the normalized Gram matrix has diagonal entry one and off-diagonal absolute row sum 9 × 3^(−5/2) = 1/√3 < 1.
- **Terminal measurements and randomness.** Section 3 specifies that every register except the single output is measured at a refined terminal history, including after early success. It explains why an input-independent random Clifford encoding presents the same logical ensemble to the continuation.
- **Score scaling and scope.** Section 3 gives the normalization of a single leaf after its nondiagonal measurements. The discussion specifies that the 40% theorem optimizes the Haar mean. Optimal success for a particular input is a different objective.
- **Bibliography.** The journal metadata for Zurel, Jana and de Silva were checked against the publisher DOI. Balada Gaggioli and Mareček's preprint was checked on arXiv. Zhang's note was checked against the archival PDF, which matches the author's copy byte for byte. The bibliography now links to the archive. [IOP article](https://doi.org/10.1088/2058-9565/aea362) · [arXiv preprint](https://arxiv.org/abs/2610.31115) · [Zhang's archived manuscript](https://zenodo.org/records/23032999/files/eight-copy-ccz-concentration.pdf)

These changes clarify the manuscript and its attribution. The theorem, protocol, seven primary verification programs and numerical bound remain those in the packet supplied to the reviewer. The new one-command runner compares the primary programs' outputs. Code produced in the independent review is included separately for inspection.

## Independent calculation and reconciliation

The independent upper-bound program completed all 3,280 first Pauli directions. Its largest integer score is 22,680 in its own normalization. This gives 22,680/453,600 = 1/20 per nontrivial sector and 2/5 overall. All 13 score classes and the 15 maximizing directions agree. Codex also compared all 3,280 scores **direction by direction**, allowing for the factor of ten difference in scale. The primary score was emitted by adding a direction-and-score logging line to the primary verifier. Both programs used the same coordinate order after cyclically relabeling the six identical physical copies. The [full comparison](direction-comparison.tsv) labels each first check by its four shift and four clock trits.

Claude's separate 729-dimensional physical simulation found 144 accepted records, a Haar mean of 0.4 and success of 0.5 on the Strange input. Codex reran that source and verified those outputs within floating-point precision. The [independent code and raw results](independent-code/README.md) are included. Both upper-bound calculations use the analytic reduction to three rank-reducing measurements, which is covered by the written review.
