# Mathematics of the Genetic Code in a Python Program

Version 1.1.1

Author: Douglas C. Youvan

This repository treats the standard genetic code first as a programmer would treat any other finite object: a **complete 64-entry lookup table** from three-character RNA keys to 21 one-character output classes.

The program then asks what can be computed from that lookup table without hand-inserting the book's conclusions. It regenerates the incidence matrix, exact pseudoinverse, projector rules, hydropathy projection, codon lattice, quotient multigraph, exhaustive nucleotide-order searches, maximum-family intersection, and a fail-closed verification report.

The repository is the executable companion and visual-artifact generator for the programmer-first book:

> *Mathematics of the Genetic Code in a Python Program*

It is not intended to reproduce the artwork or layout of an earlier book. The target is the **logical output of the program**.

## Quick start

```bash
python -m pip install -r requirements.txt
python run_verify.py
python -m unittest discover -s tests -v
```

A successful verification run ends with:

```text
ALL REQUIRED INVARIANTS PASS
```

and regenerates:

- **14 core figures** in `results/figures/`
- **9 core tables** in `results/tables/`
- CSV or JSON siblings for the visual artifacts
- `results/verification.json`
- `results/artifact_manifest.json`
- machine-readable numerical result files

## What the program starts with

Two small primary data inputs drive the core calculation:

- `data/standard_rna_code.csv` — the 64-entry standard RNA lookup table
- `data/kyte_doolittle.csv` — the output-property values used for the hydropathy example

Figure 8 additionally uses a deposited reaction-center L-subunit RNA sequence with provenance recorded in:

- `data/reaction_center_L_subunit_example_rna.fasta`
- `data/reaction_center_L_subunit_example_source.txt`

## Core computed results

The verifier checks, among other invariants:

- 64 complete three-symbol RNA keys and 21 output classes;
- the exact output degeneracy profile;
- a 64 × 12 one-hot incidence matrix with three 1s per row and sixteen 1s per column;
- matrix rank 10 and right nullity 2;
- Gram eigenvalues 48 (once), 16 (nine times), and 0 (twice);
- singular values 4√3 (once), 4 (nine times), and 0 (twice);
- the exact Moore–Penrose pseudoinverse
  `D+ = (1/16) D^T - (1/96) J`;
- pseudoinverse entries restricted to `5/96` and `-1/96`;
- all four Moore–Penrose conditions in exact arithmetic;
- projector values `5/32`, `3/32`, `1/32`, `-1/32` at Hamming distances 0, 1, 2, 3;
- the complete-code Kyte–Doolittle coefficient vector under `H(X)=0`;
- the gauge-invariant second-position U−A contrast `6.5875`;
- amino-acid reconstruction regression near `r = 0.915646`, `R² = 0.838407`;
- all 69 synonymous Hamming-distance-one codon pairs;
- the G-A-C-U 4 × 4 × 4 lattice with 144 edges, 44 synonymous and 100 nonsynonymous;
- the exact decomposition `44 = 4 + 1 + 39`;
- the complete 21-output self-loop profile;
- all 24 oriented isotropic nucleotide orders;
- all 13,824 oriented anisotropic axis-order triples;
- exactly 192 oriented and 24 undirected anisotropic maximizers;
- G-A-C-U as the unique undirected path common to all three positional maximum families;
- general complete alphabet-word incidence formulas in exact finite test cases;
- several explicitly defined finite genetic-code assignment spaces.

## Visual artifact contract

The v1.1.1 programmer-book artifact target remains fixed at 14 figures and 9 tables.

Revision 1.1.1 is a reproducibility-hardening release: deterministic serialization, source-tree hashing, lossless machine-readable tables, check classification, quantitative Figure 8 profile statistics, stricter input validation, corrected provenance numbering, and split MIT / CC BY 4.0 licensing.

### Figures

1. Output-class degeneracy histogram
2. 64 × 12 binary incidence matrix with output strip
3. Singular-value spectrum
4. Exact two-value pseudoinverse
5. Projector value versus Hamming distance
6. Twelve hydropathy coefficients grouped by codon position
7. Empirical versus reconstructed hydropathy
8. Programmatic membrane-profile comparison
9. G-A-C-U translated 4 × 4 × 4 codon lattice
10. Twenty-one-vertex translated quotient multigraph
11. Self-loop multiplicity by output class
12. All 24 oriented isotropic order scores
13. Exact distribution across 13,824 anisotropic cubes
14. Axis-separable maximum and maximum-family intersection

**Figure 15 is intentionally not generated.** It is reserved for a future null-model comparison after a rigorously specified randomization module exists.

### Tables

1. Complete standard RNA lookup table
2. Output classes, degeneracies, and codon membership
3. Matrix invariants
4. Exact pseudoinverse and projector rules
5. 3 × 4 hydropathy coefficient matrix
6. Complete isotropic-order enumeration
7. Position-specific synonymous nucleotide-pair weights
8. Position-specific maximum families and counts
9. Book-core verification summary

See `docs/BOOK_ARTIFACT_CROSSWALK.md` for the intended chapter placement.

## Design rule: recompute, do not illustrate by hand

Rendering code does not define a result. `run_verify.py` first computes and verifies the mathematics and only then renders the visual artifacts. Where practical, important results are computed by independent routes—for example explicit cube scoring versus pair-weight scoring, and direct anisotropic enumeration versus convolution of positional score spectra.

Every visual artifact has a machine-readable sibling where the underlying object admits a useful tabular or structured representation. PNGs are for readers; CSV/JSON files are for programmers.

## Repository layout

```text
data/                       authoritative input data
genetic_code_math/          reusable computation modules
results/figures/            14 generated figure PNGs + data siblings
results/tables/             9 generated table PNGs + CSV siblings
results/verification.json   all fail-closed verification checks
tests/                      repository tests
docs/                       programmer-book crosswalk and scope
BOOK_TARGET.md              book/repository target statement
run_verify.py               one-command verifier and artifact generator
```

## Scope

The package makes computational claims about a declared finite lookup table and declared property data. It does not infer a historical or metaphysical origin for the genetic code. Combinatorial assignment-space counts are mathematical ensembles, not historical biological probabilities.

The membrane-profile figure is a fresh programmatic calculation from the deposited sequence and documented parameters. It is not a historical-image reproduction.

## Canonical distribution and wheel scope

The **GitHub/source-tree repository and release ZIP are the canonical reproducibility units**. The current Python wheel contains the reusable library modules only; it is not advertised as a self-contained archival reproduction bundle because the authoritative data, tests, documentation, and generated results live in the source tree.

## Licensing

- Software code: **MIT License** (`LICENSE-MIT`).
- Original documentation and generated figures/tables: **CC BY 4.0** (`LICENSE-CC-BY-4.0`).
- Source-data provenance and third-party/factual-data notes: `data/SOURCES.md`.


## License

See `LICENSE` for the split MIT / CC BY 4.0 licensing summary.
