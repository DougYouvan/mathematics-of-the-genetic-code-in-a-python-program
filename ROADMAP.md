# Architecture

The package separates mathematical computation, verification, rendering, and release promotion.

- `data.py` loads authoritative input tables.
- `matrix.py` builds the complete one-hot matrix, Gram structure, closed-form exact pseudoinverse, generic exact pseudoinverse, explicit numerical SVD, and projectors.
- `hydropathy.py` projects declared output properties and exposes both 64-codon and 61-sense-codon systems.
- `topology.py` builds codon lattices, quotient structures, loop counts, and exhaustive order searches, including independent verification routes.
- `general_word_space.py` checks the generalized complete alphabet-word construction.
- `combinatorics.py` defines explicit finite code-assignment spaces.
- `verify.py` computes the invariant report without requiring rendering.
- `artifacts.py` consumes verified objects and renders the 14 figure / 9 table programmer-book target.
- `release.py` implements the fail-closed staged build and checksum-rich manifest.
- `run_verify.py` is the one-command entry point.

## Fail-closed build order

1. Run preflight verification with no writes to `results/`.
2. If any invariant fails, stop. Existing `results/` remains untouched.
3. If preflight passes, copy input data into a temporary staging root.
4. Re-run verification and render all artifacts inside staging.
5. Write environment metadata, SVD/exact comparison data, and SHA-256 manifest.
6. Recheck manifest hashes.
7. Promote the complete staged `results/` directory as one release unit.

A rendered artifact is never treated as a source of a mathematical answer.
