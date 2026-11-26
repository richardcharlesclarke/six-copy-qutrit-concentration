# Optimal copy number and Haar yield for exact qutrit magic concentration

[alphaXiv preprint, version 1](https://www.alphaxiv.org/abs/2611.six-copy-qutrit-magic-concentration) · Physics / Quantum Physics (`quant-ph`) · 26 November 2026

Six copies of an unknown pure nonstabilizer qutrit suffice to herald the exact Norrell state, (|1⟩ + |2⟩)/√2. The maximum unconditional success probability per six-copy attempt, averaged over Haar-random pure qutrit inputs, is **2/5**. The attaining protocol has strictly positive success probability on every pure nonstabilizer input. Five copies cannot universally herald a fixed pure nonstabilizer target.

The allowed operations are qutrit Clifford unitaries, stabilizer ancillas, Pauli measurements resolving all three eigenvalues, classical randomness, feedforward, postselection and discards. Individual inputs have different success probabilities. The protocol succeeds with probability 1/2 on the Strange input.

**Research direction and correspondence**  
Dr Richard Clarke · [richardcharlesclarke@gmail.com](mailto:richardcharlesclarke@gmail.com)

## Read or check the proof

- [Paper (PDF)](paper/six-copy-qutrit-concentration.pdf) · [Full text and equations (LaTeX)](paper/six-copy-qutrit-concentration.tex)
- [Exact verifier](verification/verify_all_paulis.cpp) · [All reproduction commands](verification/REPRODUCE.md) · [Clean-run output](verification/results.txt) · [Result and histogram (JSON)](verification/certificate.json)
- [Research path and how to try the method](process/RESEARCH-PATH.md) · [Verbatim human research prompts](process/USER-PROMPTS.md) · [Prior work and search receipts](process/PRIOR-WORK.md)
- [Signed Claude technical review](review/claude-review.md) · [Response and changes](review/RESPONSE.md) · [Blind phase-one notes](review/phase-one-notes.md)
- [Reviewer instructions](review/REVIEW-BRIEF.md) · [Exact packet supplied for cross-model review](review/qutrit-independent-review.zip)
- [Machine-readable metadata](metadata.json) · [File checksums](SHA256SUMS)

For a single command that builds both integer programs, compares their complete histograms, and checks the construction and lower bound, run from the repository root.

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

Dr Richard Clarke chose the line of inquiry, asked for the copy threshold and optimal yield, and requested attempts to disprove each claim. OpenAI Codex developed the mathematical arguments, wrote the manuscript and verification code, and executed the initial checks. The main research turns used OpenAI model `gpt-6.2-astra` in Codex at the `ultra` reasoning setting. Anthropic Claude Opus 5.5 provided a separate technical model review and wrote an independent verifier. Codex compared the two outputs direction by direction. All 3,280 scores agreed, and the reviewer reported no defect changing the bound. The human name identifies research direction and the contact for questions and corrections. The process documents distinguish the human prompts, the AI-generated mathematics and the executable evidence.

## Cite this work

*Optimal copy number and Haar yield for exact qutrit magic concentration*. The paper, source and verification data are available in the [version 1.0.0 release](https://github.com/richardcharlesclarke/six-copy-qutrit-concentration/releases/tag/v1.0.0). Please cite the version used. Dr Richard Clarke is the correspondence contact.

## Reuse

The depositor dedicates the manuscript, verification material and public research prompts under CC0 1.0 to the extent that he holds the rights. Third-party works cited in the paper retain their own terms. [CC0 1.0 Universal](LICENSE)
