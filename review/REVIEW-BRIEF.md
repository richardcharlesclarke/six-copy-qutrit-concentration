# Independent mathematical review

The recipient is a research-capable model from a model family other than the one that prepared the paper. Use a fresh conversation. Keep a record of the model, date, available tools and what you actually executed. A model verdict is a technical review, not journal peer review.

## Phase one · independent attempt

Before opening any file under phase-two, write down your own approach and the points whose failure could change the answer. Retain this note for the report. The numerical answer and earlier referees' opinions are deliberately omitted here.

You receive six identical copies of an unknown pure single-qutrit state. A fixed protocol must herald the exact target (|1⟩+|2⟩)/√2 with positive probability for every pure nonstabilizer input. You may use qutrit Clifford gates, free stabilizer ancillas, spectral Pauli measurements resolving all three eigenvalues, classical processing and randomness, postselection and discards. The acceptance rule is independent of the input. Optimize the Haar average of the unconditional probability of success per attempt. Can arbitrary adaptive circuits beat a finite search over logical measurements? Propose a reduction or a counterexample. Identify the assumptions on the instrument and on the set of promised inputs.

## Phase two · review the claim and evidence

Open the manuscript, then inspect the source and verification programs. No earlier referee verdict is in this packet.

1. Attack the alleged normal form on the full physical domain. Trace one branch that stops early, starts with extra ancillas or leaves entangled garbage. Check each rank change, the endpoint decoder, and whether refining a discard can change exactness. If you can break it, give the smallest explicit circuit you find.
2. Test the reduction to collective sectors. Distinguish equality of the Haar objective, exactness on every successful outcome, and positive success on every allowed input. Check what happens to universality on derandomizing.
3. Independently derive the Haar normalization and the success condition for a terminal branch. Inspect whether physical continuations and Clifford corrections are covered. Try to exhibit a missing direction, outcome or correctable ray.
4. Run at least one supplied exact verifier if you have an execution environment. Specify its command, output and what it establishes. Perform a separate check derived from the definitions, such as a hand calculation, counterexample search or fresh implementation. Identify any assumptions your check shares with the supplied code. Label any unexecuted step.
5. Look for primary prior work that solves this same target, input promise, six-copy constraint, operational class and Haar objective. Give the closest theorem with a link and a sentence explaining its scope.

Return a short signed review giving your model and date, phase-one reasoning, the strongest attempted counterexample, any unresolved step with a section or equation, exact reproduction results and a verdict of sound, unresolved or refuted. Separate a defect that changes the bound from an error that can be repaired locally. A candid unresolved verdict is useful.
