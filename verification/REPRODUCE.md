# Reproduce the result

All commands start at the top of this release. The main calculation uses a C++17 compiler and its standard library.

## Run the checks together

From the top level, run `python3 verification/reproduce.py` with Python 3 and a C++17 compiler available as `c++`. This checks agreement of both complete integer histograms and verifies the construction and five-copy classification. Run `python3 verification/reproduce.py --all` to add three NumPy checks. The runner builds in a temporary directory and requires no network access.

## Reproduce the upper bound

From the top-level directory of the release, compile and run the main verifier with a C++17 compiler. It uses only the standard library.

~~~sh
c++ -std=c++17 -O3 verification/verify_all_paulis.cpp -o /tmp/qutrit-all-paulis
/tmp/qutrit-all-paulis
~~~

The program tries all 3,280 possible first Pauli directions in a canonical nontrivial sector. For each preceding measurement outcome it optimizes over every next direction. It writes the score histogram from Section 3 and the maximum. Its final fraction is 18144/45360, which reduces to 2/5. Fifteen directions achieve the maximum. All are diagonal in the relative-coordinate basis.

Two additional implementations check the result.

~~~sh
python3 verification/check_projectors.py
c++ -std=c++17 -O2 verification/verify_weyl_flags.cpp -o /tmp/qutrit-weyl-flags
/tmp/qutrit-weyl-flags
~~~

The Python program requires NumPy. It constructs spectral projectors using powers of the measured Pauli and generates the target orbit by applying Clifford generators. Two embeddings of the Eisenstein integers into the field of 8,191 elements recover the integer squared norms. The 38 first-direction symmetry classes carry the multiplicities of all 3,280 possible first directions. The program reproduces the entire score histogram from the main calculation.

The second C++ program works from leaves toward the root. It enumerates systems of commuting Weyl constraints, tests the compatible measurement records and groups them by shared earlier outcomes. It reports the maximum unconditional sector contribution as 756/15120, equal to 1/20. Its integer first-direction scores are one third of the main program's scores, with identical multiplicities.

## Reproduce the construction and copy threshold

~~~sh
python3 verification/verify_yield.py
python3 verification/verify_lower_bound.py
python3 verification/verify_sector_matrices.py
~~~

The first two programs use standard Python. They verify the constructive yield and the five-copy check classification, respectively. The last requires NumPy and checks the 144 accepted records of the attaining protocol directly in the 729-dimensional input space. It gives Haar probability 2/5 and Strange-input probability 1/2.

## Referee stress test

The following independent NumPy check compresses physical Pauli projectors onto logical inputs with ancillas, classifies 129,600 refined two-qutrit circuit branches, and reconstructs the collective-sector projectors from all 729 computational basis words. These are floating-point checks of the reduction. The proof uses the branch lemma and the integer certificate.

~~~sh
python3 verification/check_normal_form.py
~~~

## Reproduce the target classification (Section 5)

The programs, logs and full instructions are in `verification/classification/README.md`. Run the commands there from that folder. The exact enumeration and per-orbit recursion need only a C++17 compiler.

~~~sh
cd verification/classification
c++ -std=c++17 -O3 -pthread code/exact_targets.cpp -o /tmp/exact_targets
/tmp/exact_targets enumerate
/tmp/exact_targets yields
~~~

`enumerate` reports the seven orbits (the six targets and the stabilizer orbit), 1,289,433,600 leaves and 0 compatible leaves outside them. `yields` reports best sector scores 2268 (Norrell), 1512 (Strange), 540 and 540 (O72a, O72b), 864 (O108a) and 810 (O108b), giving the optima 2/5, 4/15, 2/21, 2/21, 16/105 and 1/7. `verification/reproduce.py` and `results.txt` (the 26 November run of programs unchanged since version 1) cover Sections 2–4 only. The Gröbner certificate for the orbits of size 72 needs SymPy (`python3 code/o72_groebner.py`). An independent reimplementation is in `independent/`.

## Build the paper

The bibliography is included in the source. Tectonic can build the PDF with the following command.

~~~sh
tectonic paper/six-copy-qutrit-concentration.tex
~~~
