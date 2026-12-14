# Triangle nonlocality with independent 2% readout replacement

The EJM law after independent uniform replacement with probability `1/50` at each observer has no classical triangle model. The certificate is a compressed integer inflation dual. It uses two distinct ways of grouping the twelve outputs of a two-copy web into repeated observations. The same coefficients give a finite proof with 2,400 copies per source.

Run from this directory:

```sh
python3 -B verify_certificate.py
```

The replay uses only Python's standard library and integer arithmetic. It computes the noisy distribution, expands the score on all 15,418 assignment orbits, and checks strict negativity, including the finite-copy diagonal correction. The largest corrected integer score is **−3,889,336,530,103,517,184**.

- `Proof.md` defines the dual, derives its sign and explains the enumeration.
- `integer.json` contains the two score tables and integer Gram factors.
- `verify_certificate.py` is the complete replay; `proof_verification_output.txt` is its stdout.
- `log.md` records construction and validation. `SHA256SUMS` covers the six other files.

The search is not part of the replay. No solver, network connection, or precomputed orbit list is needed.
