# Roadmap

## Next major target: null-model module

Figure 15 is reserved for an observed-statistic-versus-null-ensemble comparison. Before it is added, the repository should define the ensemble in code, state exactly what constraints are preserved, pre-register the statistic to be compared, and use exact enumeration where feasible.

Candidate ensembles may include unrestricted output reassignment, degeneracy-preserving reassignment, or other explicitly constrained finite spaces. They must not be conflated.

## Additional programmer extensions

- alternative output property vectors;
- alternative genetic-code tables;
- generalized alphabet size `q` and word length `l` demonstrations;
- optional ports or reference implementations in other languages;
- artifact hashing and reproducible-build metadata.
