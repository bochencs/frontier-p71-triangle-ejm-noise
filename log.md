# Construction and replay log

1. Represented outputs as edge labels of a tripartite source-copy graph. Small character-moment tests and the two-copy marginal LP alone did not yield a separator.
2. Reduced the two-copy web by common output permutations, source-type permutations and copy swaps. Used centered head–tail constraints for an edge and a triangle.
3. Searched numerically for a separating score using both the four-edge stars at fixed core and the five-edge observations at fixed source pair. Optimized the linear coefficients against the resulting Gram terms. Factored the matrices and rounded factors and scores to integers. The numerical search has no role in the proof.
4. Added the diagonal terms from finite replication. Checked all 15,418 orbits with the reduced integer data. The corrected score is strictly negative for 2,400 copies per type.
5. Ran `python3 -B verify_certificate.py`, `python3 -BO verify_certificate.py` and `python3 -BOO verify_certificate.py`. All returned success; bytewise comparison of stdout agreed. The first run is recorded in `proof_verification_output.txt`.
