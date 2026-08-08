# Reproducibility and provenance

Run:

```bash
python -m pip install -r requirements.txt
python run_verify.py
python -m unittest discover -s tests -v
```

For the exact reference environment used for the v1.1.1 release, install `requirements-lock.txt` instead of the ranged compatibility requirements.

A successful verified build writes:

- `results/environment.json` with Python, platform, NumPy, SymPy, and Matplotlib versions;
- `results/artifact_manifest.json` with build time, reproduction command, source-tree hashes, input hashes, output sizes, SHA-256 hashes, and a deterministic generated-files fingerprint;
- `results/svd_exact_comparison.json` with explicit numerical-SVD versus exact-pseudoinverse diagnostics.

If verification fails, no new figures, tables, or numerical results are promoted into `results/`. The failure details are written to `diagnostics/last_failed_verification.json`.
