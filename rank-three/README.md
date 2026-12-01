# Rank-three horizon appendix and replay

Include `rank-three.tex` with `\input{rank-three/rank-three}` from a parent document that loads `amsmath` and `amssymb`. The file begins with a standard section and contains the full rank-three argument. It covers finite alphabets and every nonzero total effect in ambient dimension three over either field. The rank-two obstruction is included to handle a smaller active support on the same footing.

The sufficiency proof uses the first two adjacent equalities and the two-label marginal through length four. All adjacent equalities through length four imply these conditions. Sharpness comes from two different physical binary examples, one per field. `H(3)=4` concerns exact laws, with a single Haar direction reused within a block and conditioning on complete success.

The proof translates Google Gemini 4 Neon's 24 November 2026 `NEON-H3-SHARP-PROOF.md` and its checked witness parameters. The original source SHA-256 is `492e11b15d2990cfff4ab1edea69263c838486f8812ebac8e45f606f71f06aa0`. The original verifier `neon_h3_exact_proof_verify.py` has SHA-256 `b59282939f5cc605208cd88a25eff8c5a406ed33b55c23af7acfad7e14c0e88f`. The appendix makes the rank-two support case explicit and obtains the pair recurrence by size-biasing the two coordinate gamma laws.

Run the included checker from this directory using Python 3.10 or later.

```sh
python3 -B verify_rank_three.py
```

The checker expands gamma moments with rational arithmetic and uses exact tensor-grid interpolation to verify the polynomial identities at the two field parameters. It also checks the Schur complements and all printed pair probabilities. The expected length-four gaps are `1/1776` over the reals and `1/9030` over the complexes. The written argument supplies the reduction from the block law, diagonal elimination, and strict positivity. The checker uses only the standard library and runs without remote resources.
