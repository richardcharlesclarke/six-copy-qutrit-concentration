# Optimal copy number and Haar yield for exact qutrit magic concentration

[alphaXiv preprint](https://www.alphaxiv.org/abs/2611.six-copy-qutrit-magic-concentration), version 3 · Physics / Quantum Physics (`quant-ph`) · 26 November 2026, revised 8 December 2026

Six copies of an unknown pure nonstabilizer qutrit suffice to herald the exact Norrell state, (|1⟩ + |2⟩)/√2. The maximum unconditional success probability per six-copy attempt, averaged over Haar-random pure qutrit inputs, is **2/5**. The attaining protocol has strictly positive success probability on every pure nonstabilizer input. With five or fewer copies, a stabilizer protocol that must herald a fixed pure nonstabilizer target exactly has zero success probability on every pure input.

Version 2 (alphaXiv only, 1 December 2026) strengthened the five-copy result from impossibility of universal heralding to zero success probability on every pure input; it has no separate GitHub release. Version 3 adds Section 5, a computer-assisted classification of single-qutrit targets. Exactly six Clifford orbits of pure nonstabilizer targets, 405 rays in all, admit an exact six-copy stabilizer protocol with positive success probability on some pure input. Each admits a universal one, with optimal Haar averages 2/5 (Norrell), 4/15, 16/105, 1/7, 2/21 and 2/21. An analytic argument shows that every target reached exactly from any number of copies has coordinates in Q(ω), so the qutrit T-type state is never reached.

The allowed operations are qutrit Clifford unitaries, stabilizer ancillas, Pauli measurements resolving all three eigenvalues, classical randomness, feedforward, postselection and discards. Individual inputs have different success probabilities. The protocol succeeds with probability 1/2 on the Strange input.

**Research direction and correspondence**  
Dr Richard Clarke · [richardcharlesclarke@gmail.com](mailto:richardcharlesclarke@gmail.com)

## Read or check the proof

- [Paper (PDF)](paper/six-copy-qutrit-concentration.pdf) · [Full text and equations (LaTeX)](paper/six-copy-qutrit-concentration.tex)
- [Exact verifier](verification/verify_all_paulis.cpp) · [All reproduction commands](verification/REPRODUCE.md) · [Clean-run output](verification/results.txt) · [Result and histogram (JSON)](verification/certificate.json)
- [Section 5 classification: programs, logs and reproduction](verification/classification/README.md) · [Independent exact recheck](verification/classification/independent/)
- [Research path and how to try the method](process/RESEARCH-PATH.md) · [Verbatim human research prompts](process/USER-PROMPTS.md) · [Prior work and search receipts](process/PRIOR-WORK.md)
- [Signed Claude technical review of version 1](review/claude-review.md) (26 November 2026; predates the strengthened five-copy argument and Section 5) · [Response and changes](review/RESPONSE.md) · [Blind phase-one notes](review/phase-one-notes.md)
- [Reviewer instructions](review/REVIEW-BRIEF.md) · [Exact packet supplied for cross-model review](review/qutrit-independent-review.zip)
- [Machine-readable metadata](metadata.json) · [File checksums](SHA256SUMS)

For a single command that builds both integer programs, compares their complete histograms, and checks the construction and lower bound, run from the repository root. It covers Sections 2–4; Section 5 is reproduced separately from `verification/classification`.

~~~sh
python3 verification/reproduce.py
~~~

Pass `--all` to include the three NumPy checks. The shortest reproduction of the primary certificate starts at the repository root and requires only a C++17 compiler and its standard library.

~~~sh
c++ -std=c++17 -O3 verification/verify_all_paulis.cpp -o /tmp/qutrit-all-paulis
/tmp/qutrit-all-paulis
~~~

The final numerator and denominator are **18144 / 45360**. Fifteen of the 3,280 first directions attain the largest integer sector score, 2268. Each of eight collective outcomes contributes at most 1/20 to the unconditional Haar mean. Section 3 supplies the analytic reduction that makes this enumeration cover every allowed protocol. The integer output alone only establishes the optimum of the enumerated trees.

## Who did what

Dr Richard Clarke chose the line of inquiry, asked for the copy threshold and optimal yield, and requested attempts to disprove each claim. OpenAI Codex developed the mathematical arguments of Sections 2–4 and 6, wrote the first manuscript and its verification code, and executed the initial checks. The main research turns used OpenAI model `gpt-6.2-astra` in Codex at the `ultra` reasoning setting. Anthropic Claude Opus 5.5 provided a separate technical model review and wrote an independent verifier. Codex compared the two outputs direction by direction. All 3,280 scores agreed, and the reviewer reported no defect changing the bound. During an editorial review on 1 December, Claude Fable 5.2 observed that the five-copy proof needs success at only one input; Codex drafted the strengthened argument and Claude reviewed it. The same review reorganized and clarified the exposition and completed one proof step. Claude Opus 5.5 carried out the target classification of Section 5, wrote that section and its programs in `verification/classification`, made the accompanying edits elsewhere, and shortened the text without changing any statement. Three independent Claude referee passes checked Section 5, one by reimplementation; their reports are not included, but the reimplementation is in `verification/classification/independent/`. [Research prompts](process/USER-PROMPTS.md) covers the version 1 research turns. The human name identifies research direction and the contact for questions and corrections. The process documents distinguish the human prompts, the AI-generated mathematics and the executable evidence.

## Cite this work

*Optimal copy number and Haar yield for exact qutrit magic concentration*. The paper, source and verification data are available in the [version 3.0.0 release](https://github.com/richardcharlesclarke/six-copy-qutrit-concentration/releases/tag/v3.0.0); the original is the [version 1.0.0 release](https://github.com/richardcharlesclarke/six-copy-qutrit-concentration/releases/tag/v1.0.0). Please cite the version used. Dr Richard Clarke is the correspondence contact.

## Reuse

The depositor dedicates the manuscript, verification material and public research prompts under CC0 1.0 to the extent that he holds the rights. Third-party works cited in the paper retain their own terms. [CC0 1.0 Universal](LICENSE)
