# Independent technical review: six-copy exact qutrit magic concentration

**Reviewer:** Claude Opus 5.5 (model id `claude-opus-5-5`, Anthropic). A different model family from
the manuscript's stated origin (OpenAI Codex).
**Date:** 2026-11-26.
**Environment:** Claude Code desktop app, macOS (Darwin 25.4.0, arm64, 10 cores, shared and heavily
loaded). Python 3.12.0 with numpy 2.4.4 and sympy 1.13.3; Apple clang 21.0.0 (C++17); poppler
`pdftotext`; web search for public literature only. No proof assistant or computer algebra system
(Sage, Magma, Macaulay2, Singular) was available.
**Scope:** This is a technical model review, not journal peer review. The manuscript, source and
this report were kept local. Nothing was published, pushed, shared or sent.

Packet integrity: SHA-256 of `six-copy-qutrit-concentration.pdf` (f2f08f2c…e215) and
`six-copy-qutrit-source.zip` (b4d0be37…74d2) match `SHA256SUMS.txt`. The PDF (11 pages, built
2026-11-26 13:31 GMT) matches the `.tex` on every key number I checked: 2/5, 1/20, 2268,
1512, the histogram and the 144 records.

## Verdict: **SOUND** (computer-assisted; nothing bound-changing found)

For the stated model, the claimed optimum holds. The model is: six i.i.d. pure qutrit copies;
qutrit Cliffords, stabilizer ancillas, full-spectral Pauli measurements, feed-forward,
randomness, postselection and discards; an input-independent acceptance rule; exact output
|N⟩ = (|1⟩+|2⟩)/√2 up to a Clifford correction; and positivity on every pure nonstabilizer input.

The claimed optimum is a maximum Haar-average success of exactly **2/5**. It is attained by a
deterministic, universal protocol built from collective X^{⊗6}, Z^{⊗6} measurements and three
adaptive Z-type checks.

I reproduced every supplied verifier. I then checked the protocol and the upper bound with
independent code written from the definitions, using different conventions. Every number agrees.
I could not break the reduction (Lemma 3) on the full physical domain. The five-copy impossibility
proof (Lemmas 4–5) checks by hand.

The answer to the question in START-HERE is **no**. Arbitrary adaptive circuits cannot beat the
finite search, because every circuit reduces to a finite tree of logical Pauli measurements whose
Bellman value is computed exactly. The bound is computer-assisted. Its correctness rests on Lemma 3
plus an exhaustive enumeration that two independent codebases now agree on.

## 1. Phase one (independent attempt, before opening phase-two)

Saved in `phase-one-notes.md`, with an addendum of computations run before phase-two was opened.

My reduction was as follows:
- Refine discards into Z-basis readouts. These keep exactness and probability.
- Every leaf Kraus operator is a scaled stabilizer code projection [[6,1]], then a decoder, then a
  Clifford.
- Exactness ⟺ the code contains a 2-dimensional subspace orthogonal to Sym^6, whose complement is
  an encoded Clifford image of N.
- The Haar objective is linear (E ψ^{⊗6}ψ^{⊗6†} = Π_sym/28), so randomness and adaptivity can only
  be bounded through a finite relaxation.
- A single leaf can never be universal, because its amplitude polynomial vanishes on a curve.

Phase-one facts that I later confirmed in the packet:
- The Clifford group modulo phases has order 216.
- The orbit of N has 36 rays. Stab(N) = {I, P} × ⟨diag(1,ω,ω)⟩, of order 6.
- N is not Clifford-equivalent to the Strange state.
- The 12 stabilizer sixth powers span 12 of the 28 dimensions, so the crude bound is 4/7.

The manuscript's route is sharper than mine. Its key idea, which I had not found, is to dephase by
the collective X^{⊗6}, Z^{⊗6} measurement first. This leaves the objective unchanged and splits
Sym^6 into a stabilizer-only trivial sector (dimension 4) and eight 3-dimensional sectors. Each
of those contains one stabilizer mode u and two useful modes (types 330 and 411).

Phase-one risk points, and how each resolved:

| Risk | Outcome |
|---|---|
| F1: garbage | Handled by refinement. |
| F2: normal form for d = 3 | Holds (Lemma 3). |
| F3: per-leaf exactness | Required and enforced. |
| F4: orbit of N | Correct, 36 rays. |
| F5: Haar normalisation | Correct. |
| F6: the bound must cover all codes, not only collective ones | Holds, via the Δ argument plus the full-tree enumeration. |
| F7: whether any universal protocol exists | Yes; the attaining protocol is universal. |
| F8: max vs sup | It is a max, attained by a deterministic universal protocol. |
| F9: spectral measurement | Essential. The manuscript notes that a coherent two-outcome projection would already give 2/3 from a free state. |

## 2. Audit of the argument

**Normal form (Lemma 3, §3) on the full physical domain.** I traced each branch type asked about.

- **Extra ancillas at the start, or added mid-branch.** These are absorbed into the Clifford
  encoding V_h = U_h(·⊗|0^r⟩). Rank is unchanged.
- **A measured Pauli pulled back as L⊗A, where A shifts the ancilla.** The outcome is uniform,
  probability 1/3 for every logical input. The map is a Clifford isometry that is the identity on
  the logical register, and rank is unchanged. I re-derived this:
  ‖(1/3)Σ_t ω^{−jt}L^tφ⊗A^t|0⟩‖² = 1/3. So these steps are pure randomness, and a mixture is
  bounded by its best component.
- **A preserves the ancilla ray.** This is a logical Pauli eigenspace measurement, so rank divides
  by exactly 3.
- **Early stopping or entangled garbage.** If the garbage is entangled with the output, the output
  is mixed and cannot be accepted. If it is product, refining it into computational readouts keeps
  every refined leaf exact and keeps the total probability.
- **Refining a discard.** This can turn an inexact coarse leaf into some exact sub-leaves. That only
  enlarges the class optimised over, so it is safe for an upper bound, and the refined protocol is
  itself allowed.
- **Endpoint decoder.** At a terminal history, all non-output registers sit in a fixed word g. So
  ran V_h ⊆ C³⊗|g⟩, which forces m ≤ 1. Since m = 0 gives a stabilizer output, m = 1, and the
  decode is a Clifford.
- **Conclusion.** Every productive leaf has exactly three rank-reducing logical Pauli measurements
  on the 81-dimensional decoded sector. I found no missing case.

**Reduction to collective sectors (§3, first paragraphs).** Three properties are preserved, in
different senses:
- **Haar objective: preserved exactly.** Δ(Π_S) = Π_S because the nine P_η commute with Π_S and sum
  to I.
- **Exactness: preserved.** E(Π_S) = 28·p̄·ρ_N, and P_ηρP_η ≤ Π_S, so every E(P_ηρP_η) lies on the N
  ray.
- **Universality: preserved only up to a factor.** p_new ≥ p_old/9, by Cauchy–Schwarz (checked).

The upper bound does not need universality. It optimises over all exact trees, including
non-universal ones. Derandomising (a mixture is bounded by its best component) can lose
universality, but that is harmless for an upper bound. The attaining protocol is already
deterministic and universal, so the supremum is attained.

The trivial sector is 4-dimensional and lies inside the stabilizer span, so every exact leaf kills
it. The eight nontrivial sectors are equivalent under the single-qutrit Clifford group, which acts
transitively on nonzero (p,q) through SL(2,3).

I verified the sector dimensions numerically: 4 + 8×3 = 28, with stabilizer part 4 + 8×1 = 12.

**Haar normalisation and terminal success condition (Eq. 3.1, §3 "leaf test").** I derived these
independently and confirmed them numerically.
- The decoded sector Haar operator is (1/28)(uu† + vv†/20 + w′w′†/30). My check gave an error of
  2e-16 against the physical Π_sym.
- A terminal branch K is exact iff Ku = 0 and Kv, Kw′ lie on one ray in the 36-ray orbit (either
  may be zero). Ku = 0 is forced because u spans the sector's share of the stabilizer powers.
- Leaf score: (1/1680)(3‖Kv‖² + 2‖Kw′‖²).
- The orbit description is correct: 9 two-support rays with relative phase 1, ω or ω², plus 27
  permutations of (−2,1,1) with cube-root phases. "Norrell" is consistent with the literature form
  (2|0⟩−|1⟩−|2⟩)/√6 = F|N⟩ up to phase.

I looked for a missing direction, outcome or correctable ray and found none. Both implementations
enumerate all (3^{2n}−1)/2 projective directions: 3280, 364 and 40. Each direction has 3 outcomes.
Clifford corrections and physical continuations are covered because every Clifford decode differs
from another by a Clifford, and the leaf test is Clifford-invariant.

**Protocol (§2).** The following check out:
- The identities C_{p,q}^{⊗6}Π_{p,q}C^{⊗6†} = Π_{k,0}.
- The 18 accepted lines per sector.
- The amplitudes V_k, W_k.
- The Dirichlet moments: E|V_k|² = 3/560 and E|W_k|² = 1/280.
- H_k = 4|V|² + 8|W|², giving E H_k = 1/20.
- Universality: the support-2 case uses V_k, and the full-support case uses W_1 = W_2 = 0 ⟹ f_t³
  constant ⟹ ψ is a stabilizer.
- The Strange-state value 1/2.
- The pointwise sandwich (3/5)Q ≤ ΠE₀Π ≤ (4/5)Q.

**Five-copy impossibility (§4, Lemmas 4–5).** I checked this by hand:
- K†K = γP follows from the Choi marginal.
- Rank 3 and dim L = 4 follow.
- The four checks: the characters-sum argument and u_d·u_e = 0 hold.
- If the checks are independent, X^{⊗5} and Z^{⊗5} commute with P but anticommute up to ω⁵ ≠ 1 on
  a 1-dimensional invariant image.
- If they are dependent, the argument goes through weight-3 equal-sign vectors and a shared triple.
  The collapse to f(ψ)·Bψ^{⊗2} holds, and the integral-domain step is valid.
- The 9 flat stabilizer squares span Sym² (distinct characters).

I found no gap. The supplied enumeration (`verify_lower_bound.py`) agrees.

## 3. Reproduction of the supplied verifiers

All commands were run from a scratch copy of the extracted source. The PDF/zip in the review
folder were left untouched. Times are wall-clock on the loaded machine.

```
c++ -std=c++17 -O3 verification/verify_all_paulis.cpp -o qutrit-all-paulis && ./qutrit-all-paulis
score  diagonal  nondiagonal
828 0 270 | 864 0 360 | 1008 0 540 | 1080 0 540 | 1116 0 45 | 1134 0 540 | 1170 0 300
1188 0 45 | 1404 0 360 | 1440 0 120 | 1512 0 120 | 2052 25 0 | 2268 15 0
Best sector score: 2268 / (27 * 1680)
Eight-sector Haar yield: 18144 / 45360            (= 2/5; 2 min 8 s)

c++ -std=c++17 -O2 verification/verify_weyl_flags.cpp -o qutrit-weyl-flags && ./qutrit-weyl-flags
first-check score histogram: 276:270 288:360 336:540 360:540 372:45 378:540 390:300 396:45
  468:360 480:120 504:120 684:25 756:15
best canonical score /15120: 756                  (= 1/20; scores are exactly 1/3 of the main ones)

python3 verification/check_projectors.py
[(828,270),(864,360),(1008,540),(1080,540),(1116,45),(1134,540),(1170,300),(1188,45),
 (1404,360),(1440,120),(1512,120),(2052,25),(2268,15)]          (same histogram, mod-8191 route)

python3 verification/verify_yield.py
Canonical sector k=1: 12 type-411 leaves, 6 type-330 leaves, Haar contribution 1/20. (k=2 same)
Eight syndrome sectors give 2/5; restricted tree optimum verified.

python3 verification/verify_lower_bound.py
5 copies: 40 balanced rays; counts by span dimension all {2: 10, 3: 480, 4: 2880}

python3 verification/verify_sector_matrices.py
144 accepted records verified on the full symmetric subspace.
Haar mean 0.400000000000. Strange-state success 0.5.
Symmetric-space eigenvalues 0, 3/5 and 4/5 with multiplicities 12, 8 and 8.

python3 verification/check_normal_form.py
129600 refined terminal branches: {'zero': 12284, 'rank-one stabilizer': 75744,
  'scaled Clifford': 41572}, error 3.33e-15
Trivial sector spanned by four stabilizer sums. Projector discrepancy: 3.26e-15
```

What these establish:
- The exhaustive tree value in sector (1,0) is 1/20, so 2/5 over eight sectors, given Lemma 3. Two
  integer routes and one modular route agree on the full 13-class histogram.
- The protocol attains 2/5.
- The five-copy check classification holds.

## 4. Separate checks from first principles (my code; copies in `claude-review-checks/`, supplied-verifier logs in `claude-review-checks/supplied-verifier-outputs/`)

1. **`protocol_sim.py`: the protocol in the full 729-dimensional space.**
   - Built from the definitions: X^{⊗6} and Z^{⊗6} spectral projectors, the stated C_{p,q},
     Z-type record projectors, and Π_sym from Dicke vectors.
   - Each accepted code's symmetric compression was checked for rank 1, with its logical state
     tested against my own 36-ray orbit.
   - Output:
     - ‖C P C† − P_{k,0}‖ ≤ 1.9e-15 in all 8 sectors.
     - 18 accepted lines per sector, 144 in all, every one exact.
     - The rejected line in each (i,j) class containing u is the 600 line.
     - E is a projector, so the instrument is valid.
     - **Tr(EΠ_sym)/28 = 0.39999999999999947.**
     - Spectrum of ΠEΠ: {0, 0.6, 0.8} with multiplicities {12, 8, 8}.
     - Strange 0.5, N 0.5, (2,−1,−1)/√6 0.5.
     - Minimum over 3000 Haar samples: 0.0134.
     - Near stabilizers: 7.8e-3, 1.3e-5 and 6.0e-7 at ε = 0.1, 0.01 and 0.001. Exactly 0 on
       stabilizers.
2. **`span_check.py`.**
   - The 12 stabilizer 5th and 6th powers have rank 12 in Sym^5 (21-dim) and Sym^6 (28-dim).
   - Sector dimensions are 4 + 8×3, with stabilizer part 4 + 8×1.
3. **`path_check.py`: the column calculus against physical Kraus operators.**
   - My Pauli-eigenspace decode maps equal the true eigenprojectors of Z^sX^r. Error 1.5e-15 over
     all directions for n = 2, 3 and 60 sampled for n = 4.
   - Decoded Haar operator vs physical: error 2.2e-16.
   - On 600 random three-measurement paths (diagonal and nondiagonal), the column leaf test agreed
     with direct physical exactness on random ψ^{⊗6} 600/600 times, with 85 exact leaves.
   - Leaf score vs physical Haar contribution: maximum error 1.3e-18.
4. **`bellman_fresh.cpp`: a fresh exact Bellman search over all 3280 first directions.** Exact
   Z[ω] int64 arithmetic. It was written without reusing packet code, and deliberately uses
   different conventions:
   - big-endian coordinates;
   - Pauli order Z^sX^r with my own eigenvector phases;
   - pivot on the last nonzero coordinate;
   - a different projective normalisation;
   - relative coordinates pivoted on site 6;
   - columns generated from all 28 monomials of ψ^{⊗6};
   - the u column tracked in full;
   - the orbit taken from my own Clifford closure.

   My integer scale is 10 × theirs.
   Command: `c++ -std=c++17 -O3 bellman_fresh.cpp -o bellman_fresh && ./bellman_fresh rays.txt
   columns.txt fresh_scores.txt`. It took 18 min 21 s wall-clock and 75 s CPU on the loaded
   machine.

   Output:
   - Column norms 20 and 30; 36 rays.
   - Histogram, (score/10: count, d = diagonal and n = nondiagonal):
     828: 270n, 864: 360n, 1008: 540n, 1080: 540n, 1116: 45n, 1134: 540n, 1170: 300n,
     1188: 45n, 1404: 360n, 1440: 120n, 1512: 120n, 2052: 25d, 2268: 15d.
   - `best=22680 ; sector contribution = 22680/453600 ; eight sectors = 181440/453600`. This is
     1/20 per sector and **2/5** in total.

   This is identical to the packet's histogram class by class, with the same multiplicities and
   the same diagonal/nondiagonal split. It used no orbit reduction.

   Cross-check: a separate numpy implementation (`bellman.py`, the same conventions but
   vectorised) was run on six nondiagonal first directions. It matched the C++ scores exactly:
   indices 40, 41, 1500, 1501, 3270 and 3271 gave 11160, 8640, 11340, 11340, 10800 and 8640. It
   also gave 22680 and 20520 on the first diagonal directions.

**Assumptions shared with the supplied code.** My checks rest on the same reduction: Lemma 3 and
the collective-dephasing step. I checked both by reasoning (§2), not by computation over all
physical circuits, which is infeasible. They also share:
- the definition of exactness up to a Clifford correction;
- the standard (Fubini–Study) Haar measure.

My checks share no code, coordinate frame, phase convention, orbit table or column formula with the
packet.

**Not executed:**
- A formal proof-assistant check.
- Exhaustive enumeration of raw physical circuits.
- The paper build (`tectonic` was not run; the supplied PDF was used).

## 5. Strongest attempted counterexamples

1. **Non-diagonal first measurements** (Paulis with an X part on the decoded sector, for example
   Fourier-type checks across copies). The best of the 3,240 is 1512 vs 2268 in both
   implementations. Score classes: 828 through 1512.
2. **Permutation-invariant [[6,1]] codes** (my pre-phase-two search, plus a second,
   weight-biased run). Codes were invariant under S3×S3, C3×C3, C6, diagonal S3 and similar
   groups, with all 243 syndromes. This found several thousand rank-1 leaves, but every one had a
   stabilizer logical output. None was N-like, so none beats the tree.

   As a control, the same classifier, applied to one of the manuscript's accepted records (sector
   (1,0), record (0,0,1)), does label it N-like, with ‖Π_sym t‖² = 0.1. Any exact leaf from such a
   code is in any case a tree leaf after dephasing.
3. **Exotic branches:**
   - early acceptance with unmeasured garbage;
   - ancillas entering mid-circuit;
   - measurements that shift ancillas while acting on logical qutrits;
   - outcome-dependent Clifford re-encodings;
   - coarse-graining before feed-forward.

   Each reduces to the tree with no extra rank-reducing step and no extra weight (§2).
4. **Relaxing an assumption breaks the bound, as it should.** A coherent two-outcome projection
   onto span{|1⟩,|2⟩} gives N with probability 2/3 from the free |+⟩. So the result depends
   essentially on the spectral-measurement restriction.

   Likewise, exactness is only forced on Sym^6 because the promise set's sixth powers span Sym^6.
   With a much smaller promise set (for example a finite set of named states), the polynomial-
   identity step fails and higher yields become possible.

No circuit beating 2/5 was found.

## 6. Unresolved or minor issues

None of these changes the bound. All are local.

- **§1, sentence on fifth powers.** "The twelve stabilizer fifth powers lie in a space of dimension
  21" is trivially true. The intended point is that they span only 12 of the 21 dimensions. I
  computed rank 12. Suggest rewording.
- **§3, Lemma 3 proof.** It is terse at three points:
  - the claim that, after refinement, every non-output register is measured at a terminal history;
  - that an ancilla-shift step leaves the logical register unchanged (logical-identity Clifford
    re-encoding);
  - that the Bellman maximum may be taken per child because such random steps return the same
    logical state.

  Each is correct. A sentence each would make the computer-assisted proof easier to audit.
- **§3, text after Eq. (3.3).** The scaling argument (a factor 3 per level, with the omitted 1/√3)
  is right but compressed. path_check (b) confirms it to 1e-18.
- **Citations.**
  - Rizzo–Leone arXiv:2608.13376 is verified (v1 13 Aug 2026, v2 30 Sep 2026).
  - Zurel–Jana–de Silva is cited as Quantum Sci. Technol. 11, 045052 (2026). I could confirm only
    arXiv:2603.18560 (Mar 2026), not the journal details.
  - Balada Gaggioli–Mareček arXiv:2610.31115 was found only via secondary coverage.
  - Zhang's eight-copy manuscript could not be verified.

  None of these is load-bearing.
- **Scope wording.** Theorem 2 is a Haar-average optimum only. Pointwise optimality is open. The
  manuscript says so in §5, and its pointwise guarantee is a factor 3/5 of any exact protocol.

  Rizzo–Leone's qubit result is pointwise optimal. So "the qutrit analogue" should not be read as
  pointwise.

## 7. Prior work

Closest theorem: J. Rizzo and L. Leone, *Universal magic state concentration*,
[arXiv:2608.13376](https://arxiv.org/abs/2608.13376) (v2, 30 Sep 2026). For unknown pure
nonstabilizer **qubit** inputs, under stabilizer operations with postselection, they prove two
things. First, exact universal conversion to any fixed nonstabilizer target needs at least six
copies. Second, the optimal six-copy CCZ success is pointwise (1/3)·M₃^lin(ψ). They use a Haar
integral of M₃^lin only as a tool, and give no qutrit result.

I found no prior qutrit or qudit result with this target, input promise, six-copy constraint,
operational class and Haar objective. Searches used descriptive keywords only. Related but different:
- [Anwar–Campbell–Browne 2012](https://iopscience.iop.org/article/10.1088/1367-2630/14/6/063006),
  [Dawkins–Howard 2015](https://arxiv.org/abs/1504.05965) and
  [Prakash 2020](https://arxiv.org/abs/2003.02717): iterative qutrit distillation from noisy
  inputs, not exact universal concentration.
- [Campbell–Browne](https://arxiv.org/abs/0908.0838) and
  [Heimendahl–Heinrich–Gross](https://doi.org/10.1063/5.0085774): normal forms for stabilizer
  protocols, which Lemma 3 adapts.

## 8. Signature

Reviewed and signed: **Claude Opus 5.5** (`claude-opus-5-5`), Anthropic, 2026-11-26.
Verdict: **SOUND**. Optimal six-copy Haar yield 2/5 for target (|1⟩+|2⟩)/√2, and five copies
insufficient, under the stated operational model and input promise. The upper bound is
computer-assisted and was reproduced by an independent implementation. No defect that changes the
bound was found. The minor issues in §6 are locally repairable.
