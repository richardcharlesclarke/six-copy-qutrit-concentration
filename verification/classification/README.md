# Six-copy target classification (Section 5)

These programs and logs support Section 5 of the paper, "Which targets admit six copies". They check:
- Theorem 6: exactly six Clifford orbits of pure nonstabilizer single-qutrit targets, 405 rays in all, admit an exact six-copy stabilizer protocol with positive success probability on some pure input;
- the optimal Haar-average success probability for each orbit;
- universality of the optimal protocols.

Claude Opus 5.5 wrote them in a research session, starting from `../verify_all_paulis.cpp`.

Run every command from this folder (`verification/classification`). Paths such as `logs/tree_orbit1.txt` are relative to it.

## Results

| Orbit (paper) | Name in code/ and logs/ (independent/) | Representative | Rays | Best sector score τ₄ | Haar optimum 8τ₄/45360 |
|---|---|---|---|---|---|
| Norrell | Norrell | (\|1⟩+\|2⟩)/√2 | 36 | 2268 | 2/5 |
| Strange | Strange | (\|1⟩−\|2⟩)/√2 | 9 | 1512 | 4/15 |
| O₁₀₈ᵃ | O108a | (2\|0⟩+\|1⟩+\|2⟩)/√6 | 108 | 864 | 16/105 |
| O₁₀₈ᵇ | O108b | (\|0⟩+\|1⟩−\|2⟩)/√3 | 108 | 810 | 1/7 |
| O₇₂⁻ | O72a (O72-) | (√3\|1⟩−i\|2⟩)/2 | 72 | 540 | 2/21 |
| O₇₂⁺ | O72b (O72+) | (√3\|1⟩+i\|2⟩)/2 | 72 | 540 | 2/21 |

For the two orbits of size 72 the code uses different representatives from the paper: O72a = (0, 2+ω, −3−3ω) lies in O₇₂⁻ and O72b = (0, 3ω, 1−ω) in O₇₂⁺. `independent/indep.py` checks this with an exact Clifford computation (group order 216). Programs list orbits in code order, and `tree_orbit<k>.txt` uses k = 0 Norrell, 1 Strange, 2 O72a, 3 O72b, 4 O108a, 5 O108b.

## Proof-relevant computations (exact arithmetic)

| Claim | Program | Command | Log |
|---|---|---|---|
| Leaf enumeration (1,289,433,600 leaves), the seven orbits, exact ratio classes, no compatible leaf outside them | `code/exact_targets.cpp`, `code/exact_ray.h` | `c++ -std=c++17 -O3 -pthread code/exact_targets.cpp -o /tmp/exact_targets && /tmp/exact_targets enumerate` | `logs/exact_targets_enumerate.log` |
| Per-orbit recursion, τ₄ values | same | `/tmp/exact_targets yields` | `logs/exact_targets_yields.log` |
| O₇₂ universality (Gröbner certificate over Q(√−3), SymPy 1.13) | `code/o72_groebner.py` | `python3 code/o72_groebner.py` (also with argument `1` or `w`) | `logs/o72_groebner*.log` |
| Independent reimplementation: counts, maxima, orbits, all 36 class examples, the leaves and ratio classes of every extracted optimal tree | `independent/indep_rec.cpp`, `independent/indep.py` | `c++ -std=c++17 -O3 -pthread independent/indep_rec.cpp -o /tmp/indep_rec && /tmp/indep_rec`; `python3 independent/indep.py logs` | `independent/indep_rec.log`, `independent/indep.log` |

`exact_targets` is multithreaded. The example path it prints for each class (`CLASS … path …`) can differ between runs. All counts, classes and maxima are deterministic. To check the paths of your own run, copy `logs/` to a new folder, replace `exact_targets_enumerate.log` there with your output, and pass that folder to `independent/indep.py`.

## Supporting computations

| Purpose | Program | Log |
|---|---|---|
| Tree-free enumeration of all 24,796,800 rank-3 codes (226,980 compatible; 52 × code count = leaf count per orbit) | `code/enumerate_codes.cpp` (`c++ -std=c++17 -O3 -pthread`, about a minute) | `logs/enumerate_codes.log` |
| Extraction of one optimal tree per orbit (floating-point ray lookup, used only to find the tree) | `code/tree_extract.cpp`: build with `c++ -std=c++17 -O3 -pthread`, run `tree_extract <k>` for k = 0..5 | `logs/tree_orbit0..5.txt` |
| Gate-level check of the full eight-sector optimal protocols (NumPy) | `code/verify_trees.py logs/tree_orbit<k>.txt` | `logs/verify_trees.log` |
| Gate-level check of one leaf for each of the 36 (orbit, ratio class) pairs (NumPy) | `code/verify_class_examples.py` | `logs/verify_class_examples.log` |
| Random sampling of rank-3 codes (not a proof) | `code/sample_codes.py 75000 <seed>` | `logs/sample_codes_seed11..14.log` |
| Hand-checkable leaf expansions (Strange; other orbits) | `python3 code/strange_certificate.py 0,16,1,1,6,0,7,3,1 0,16,1,1,6,1,7,3,2` (leaf specs from the tree logs) | `logs/strange_certificate.txt`, `logs/other_orbit_certificates.txt` |
| O₇₂⁻ amplitude formula in the full 729-dimensional space (pure Python) | `python3 independent/o72_fullspace.py logs/tree_orbit2.txt` | none |
| The same formula, cross-checked with the gate-level code (NumPy) | `code/o72_formula_check.py` | none |

## Superseded programs

The following are kept only for the record:
- `code/enumerate_targets.cpp`, `code/orbit_yields.cpp`, `code/optimal_tree_ratios.cpp` and `code/verify_constructions.py`. These are the first floating-point versions. Their logs agree with the exact results.
- `code/universality_o72.py` and `code/orbit_reps.py`. These are numerical explorations.

An earlier run of `enumerate_codes.cpp` had an unsorted-invariant bug. Its log is not included; `logs/enumerate_codes.log` is the corrected run.
