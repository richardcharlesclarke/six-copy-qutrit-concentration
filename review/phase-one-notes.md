# Phase-one notes (independent attempt, written before opening phase-two)

Reviewer: Claude Opus 5.5 (model id `claude-opus-5-5`), Anthropic.
Date: 2026-11-26.
Environment: Claude Code desktop app on macOS (Darwin 25.4.0), shell + local Python, no prior
conversation. Only START-HERE.md has been opened in this folder at the time of writing. No file
under phase-two has been listed or opened.

## 1. Formalisation I will use

- Input: |ψ⟩^{⊗6}, ψ ∈ C^3 pure, unknown. Target |T⟩ = (|1⟩+|2⟩)/√2. Stabilizer pure qutrit states
  are 12 points of CP^2 (the 3 computational states and the 9 states (|0⟩+ω^a|1⟩+ω^b|2⟩)/√3).
- Haar average: E_ψ[ψ^{⊗6}] = Π_sym/28, with dim Sym^6(C^3) = C(8,2) = 28. So for any linear map K,
  E_ψ ||K ψ^{⊗6}||² = Tr(K†K Π_sym)/28.
- A protocol is a finite tree of Clifford gates, stabilizer-ancilla preparations, full-spectral Pauli
  measurements, classical feed-forward, randomness, discards; a fixed classical rule accepts some leaves.

## 2. Proposed reduction (my own, to be compared with the manuscript)

R1. Refine every discard. Tracing out a qutrit equals measuring it in the Z basis and ignoring the
result (also mid-circuit, since later operations do not depend on the ignored record). If an accepted
leaf outputs T exactly with garbage G, then K ψ^{⊗6} = |T⟩⊗|g(ψ)⟩ (the joint state is pure and its
output marginal is pure, so it is a product). Projecting G onto Z-basis outcomes keeps every refined
leaf exact and preserves the total accepted probability. So WLOG no garbage: each accepted leaf has a
Kraus map K_b : (C^3)^{⊗6} → C^3 (ancillas absorbed).

R2. Normal form of a leaf. A leaf Kraus is a product of Cliffords, ancilla isometries and Pauli
eigenprojectors, so its (unnormalised) Choi vector is a stabilizer vector. For d = 3 and one output
qutrit, the output marginal of that Choi state is either pure stabilizer (k = 0) or maximally mixed
(k = 1). Hence K_b = c_b · C_b · Dec_b · Π_{V_b}, with V_b a 3-dimensional stabilizer code (a [[6,1]]
code with a fixed syndrome), Dec_b its decoder, C_b an output Clifford and c_b a scalar with
|c_b|² ≤ 1 (powers of 3^{-1/2} times any randomness weight). Rank-1 leaves output a stabilizer state
and so must annihilate Sym^6 to be exact; they contribute zero.

R3. Exactness. Exactness on every nonstabilizer input extends by continuity (the nonstabilizer
states are dense) and polynomial identity (span{ψ^{⊗6}} = Sym^6) to: rank(Dec_b Π_{V_b} Π_sym) ≤ 1
with image ∝ C_b^† T. Equivalently, V_b contains a 2-dimensional subspace orthogonal to Sym^6, and the
orthogonal complement of that subspace in V_b is an encoded logical state t_b that is Clifford-
equivalent to T. On stabilizer inputs the leaf then has probability zero automatically.
Concretely, with a stabilizer logical basis L_0, L_1, L_2 and T-like logical state (L_1 + ω^k L_2)/√2:
Π_sym L_0 = 0 and Π_sym L_1 = ω^k Π_sym L_2 ≠ 0. A relative sign −1 would give the strange state
(|1⟩−|2⟩)/√2, which I expect is NOT Clifford-equivalent to T (qutrit diagonal Cliffords only give
cube-root relative phases on |1⟩,|2⟩). A sign error there would change the target.

R4. Leaf amplitude. On such a leaf, amplitude = c_b ⟨t_b|ψ^{⊗6}⟩, a homogeneous degree-6 polynomial
p_b(ψ). Success probability on input ψ is |c_b|² |p_b(ψ)|². Haar average |c_b|² ||Π_sym t_b||²/28.

R5. Optimisation. Objective = (1/28) Σ_b y_b ||Π_sym t_b||², y_b = |c_b|², subject to the instrument
constraint Σ_b y_b Π_{V_b} ≤ I on the FULL 3^6-dimensional space (and to realisability by a stabilizer
circuit). Two relaxations are valid upper bounds:
  (a) Sym-compressed: Σ_b y_b |u_b⟩⟨u_b| ≤ Π_sym, u_b = Π_sym t_b, PLUS y_b ≤ 1.
  (b) full rank-one: X = Σ_b y_b |t_b⟩⟨t_b| ≤ I.
Warning I want to test: relaxation (a) without per-leaf and non-symmetric-sector constraints is not
the physical constraint; permuting qudits gives up to 720 codes with the same u_b, so the full-space
coupling matters for whether a bound is tight and for whether a claimed protocol is physical.
The admissible set {t_b} is finite and invariant under S_6 (permuting copies) and under g^{⊗6} for
single-qutrit Cliffords g. Twirling X over that group leaves the objective unchanged, so the SDP can
be block-diagonalised into "collective sectors" of Sym^6 under the single-qutrit Clifford group, with
LP/SDP weights per sector. The 12 vectors s^{⊗6} (s stabilizer) span a Clifford-invariant subspace
that every u_b must avoid, so the crude bound is (28 − dim span{s^{⊗6}})/28 ≤ 16/28 = 4/7 if the 12
are independent. The real optimum should be far smaller.

R6. Answer to "can arbitrary adaptive circuits beat a finite search over logical measurements?"
My expectation: adaptivity, ancillas, randomness and early stopping cannot beat relaxation (b) (or
the stronger realisable SDP), because every leaf reduces to R2 and the objective is linear. A finite
search over non-adaptive logical measurements gives a LOWER bound; the claim "no gain" is proved only
if a separate, valid UPPER bound over ALL admissible leaves equals the searched value. Adaptivity can
in principle realise combinations of codes that do not come from one stabilizer group, so a search
restricted to "measure one stabilizer group, then logical measurements" needs that matching bound.

R7. Universality (positive probability on every nonstabilizer input). Each p_b vanishes on a curve
in CP^2, so a single leaf is never universal. The protocol is universal iff the common zero set of
{p_b : accepted b with y_b > 0} is exactly the 12 stabilizer points. This needs several leaves of
different type. Randomness cannot change the Haar objective (it is linear and Haar is invariant under
g^{⊗6}), but it can change universality: a Clifford-twirled protocol may be universal while each
fixed-g component is not. Derandomising by fixing one g can therefore destroy universality.
Derandomising with ancilla coins (3-adic weights; e.g. X-measure |0⟩ ancillas) keeps all components
with positive weight and keeps both the objective and universality. "Max" vs "sup": if no optimal
protocol is universal, the optimum is a supremum not attained by any admissible protocol.

## 3. Points whose failure could change the answer

F1. Garbage: an entangled-garbage leaf is not exact; a product-garbage leaf refines without loss.
    Check the manuscript does not count entangled-garbage leaves or lose product-garbage ones.
F2. Normal form for d = 3, including ancillas, early stopping and adaptivity (each leaf is a fixed
    sequence); check the rank dichotomy and the scalar |c_b| ≤ 1.
F3. Exactness must hold for every accepted leaf, not just in aggregate; coarse-graining two inexact
    leaves cannot make them exact (mixtures of non-T states are not T), but fine-graining an exact
    leaf with product garbage stays exact.
F4. Clifford orbit of T: which logical states count as "correctable"; relative phase −1 vs ω^k.
    Missing orbit elements would undercount admissible leaves (bound too low); extra ones would
    overcount (claimed protocol not exact).
F5. Haar normalisation 1/28 and use of Π_sym vs. the full identity.
F6. Upper bound must cover every [[6,1]] code, not only permutation-symmetric ("collective")
    measurements; and must not use the Sym-only constraint in a way that is not a relaxation.
F7. Universality: whether ANY 6-copy exact protocol is universal. If some nonstabilizer ψ is a common
    zero of every admissible p_b (for instance a highly Clifford-symmetric state such as the strange
    state or T itself), the feasible set is empty and the "optimum" is vacuous. This is a refutation
    route I will test directly by computing common zeros.
F8. Whether the optimiser is attained by a universal protocol (max vs sup), and whether the stated
    protocol uses randomness that is later "derandomised".
F9. Spectral measurement assumption: coarse-grained Pauli measurements (projecting onto a union of two
    eigenspaces) are non-stabilizer and would enlarge the class; the result depends on excluding them.

## 4. Assumptions on the instrument and the promised inputs (as I read the problem)

Instrument: ideal Clifford unitaries; pure stabilizer ancillas, unlimited; projective Pauli
measurements resolving all three eigenvalues; feed-forward; classical randomness; postselection;
fixed input-independent acceptance; exact output up to global phase, with a final Clifford
correction allowed; no non-Clifford gates, no non-stabilizer ancillas, no knowledge of ψ.
Inputs: exactly six i.i.d. copies of a pure state; promise = nonstabilizer; positivity only (no
uniform lower bound; states near stabilizer points may have arbitrarily small probability).
Exactness is required on pure inputs only; it does not imply exactness on mixed ρ^{⊗6}.

## 5. Planned checks

1. Read manuscript; locate normal form, exactness lemma, sector reduction, bound and protocol.
2. Run supplied exact verifier(s); record commands and outputs.
3. Fresh implementation from definitions: build Π_sym on 729-dim space, Clifford group of a qutrit,
   simulate the claimed optimal circuit's leaves on symbolic/random ψ, check exactness, compute the
   Haar average exactly as Tr(K†K Π_sym)/28, check instrument completeness on the full space.
4. Universality: compute common zeros of the accepted leaf polynomials (Gröbner/resultants or
   exact algebra over Q(ω)); test strange state, T, Norrell-type states, and random states.
5. Try to break the upper bound: look for admissible leaves outside the manuscript's search class,
   and test the relaxation for whether it uses only Sym-compressed constraints.
6. Literature: descriptive-keyword search for exact/probabilistic qutrit magic-state conversion
   from unknown nonstabilizer inputs.

## 6. Addendum: independent computations run before opening phase-two (same date)

Scripts in the session scratchpad (`mine/basics.py`, `mine/search.py`, `mine/classify.py`), written
from the definitions above, not from the packet. Executed with local Python 3.12, numpy 2.4.4.

- Single-qutrit Clifford group modulo phases: order 216 (generated by X, Z, Fourier F, S=diag(1,1,ω)).
- Clifford orbit of T: 36 rays; Stab(T) has order 6 = {I, P} × {diag(1,ω,ω)^k}, where P|j⟩=|−j⟩.
  diag(1,ω,ω) fixes T only up to the phase ω. Strange state orbit: 9 rays. T is NOT Clifford-
  equivalent to the strange state (confirms the sign concern in R3/F4).
- 12 single-qutrit stabilizer states; their sixth powers span a 12-dimensional subspace of the
  28-dimensional Sym^6. So the crude bound is 16/28 = 4/7.
- Monte-Carlo check of E[ψ^{⊗6}] = Π_sym/28: max entry error 1e-3 at 2e4 samples (consistent).
- Heuristic search over permutation-invariant [[6,1]] stabilizer codes (all 243 syndromes each) found
  hundreds of rank-1 leaves, i.e. rank(Π_sym|_V)=1, but in the first run every one had a STABILIZER
  logical output, not a T-like one. Exact T-leaves are therefore special; random symmetric codes do
  not give them. A structural mechanism I expect to matter: if qudit permutations preserve V and act
  logically as diag(ω²,1,1) and P, then Π_sym|_V has image in span{T_L}.
