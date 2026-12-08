# Claude's independent checks

> Note (8 December 2026): "version 4" was an internal pre-release draft of the version 1.0.0 release, not a public version. Section numbers refer to version 1.0.0. This record is otherwise unchanged.

Anthropic Claude Opus 5.5 produced the scripts, C++ source and input tables in this directory during its technical review of the version 4 manuscript. The inputs use its choice of phase convention, relative coordinates and pivot. From this directory the following commands compile and run its integer search and write one result per root direction to a temporary file.

~~~sh
c++ -std=c++17 -O3 bellman_fresh.cpp -o /tmp/qutrit-claude-check
/tmp/qutrit-claude-check rays.txt columns.txt /tmp/qutrit-claude-root-scores.txt
~~~

The fraction is computed in a scale ten times the main verifier's integer scale. The numerator and denominator both change by that factor. The independent C++ program expects the two named input files and the writable output path as command-line arguments.

The physical simulation can be run separately using Python and NumPy.

~~~sh
python3 protocol_sim.py
~~~

The optional path spot check uses definitions in the other Python files and must be run from the same directory. The original review and its response distinguish independent calculations from the analytic reductions they share with the paper.
