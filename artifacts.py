# Verified result snapshot

A clean v1.1.1 run verifies 118 required invariants with zero failures and generates 14 figures, 9 tables, and machine-readable siblings for the programmer-book artifacts.

Additional v1.1.1 verification highlights:

- explicit numerical SVD gives rank 10 and reconstructs the exact 64-codon pseudoinverse with maximum elementwise error below 1e-12;
- the numerical-SVD hydropathy coefficient vector agrees with the exact rational calculation below 1e-12;
- the 61-sense-codon numerical-SVD coefficient vector agrees with the generic exact pseudoinverse calculation below 1e-11;
- the two explicit right-null gauge vectors are verified directly;
- the projector is verified idempotent with trace and rank 10;
- every codon has Hamming-sphere populations 1, 9, 27, 27;
- hydropathy residuals are verified orthogonal to the design columns;
- 69 synonymous Hamming-distance-one pairs are independently enumerated from codon pairs;
- loop multiplicities are independently reconstructed from within-fiber pairs;
- the 13,824 anisotropic cubes are independently built and scored, agreeing exactly with the convolution result;
- the undirected anisotropic search space is verified as 1,728 cases.

Core exact/exhaustive results remain: rank 10; exact two-value pseudoinverse; 44 G-A-C-U synonymous edges; 4 + 1 + 39 = 44; 192 oriented / 24 undirected maximizers; and unique common positional maximum path G-A-C-U.
