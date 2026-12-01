# Five-dimensional proof companion

Read [Seven successes suffice in five dimensions](../../five-dimensional-horizon.pdf) alongside this index. For each field, the theorem compares the full n-label law with the first n labels of the fully successful (n+1)-trial law for every n from 1 through 6. The theorem concerns these exact population laws with a single Haar preparation per block. The lower witnesses first fail in the sixth comparison and give no finite-sample power claim.

## H1. Active rank and the rank-four upper bound

[Rank reduction and scope](phase3/PORTABLE-RANK-BOUND.md) gives the lower-rank closure and identifies the needed parts of the [rank-four written proof](phase3/NEON-EXACT-H4-AND-EQUAL-BLOCKS.md). Silent coordinates contribute a cancelling common factor. H5 uses the rank-four upper bound of six. The [rank-four appendix and replay](../../rank-four/PROOF.md) give the sharpness witnesses over both fields. The [rank-four verifier](phase3/neon_exact_h4_and_equal_blocks_verify.py) checks the relevant exact Wronskian signs and includes numerical checks.

## H2. Tilted moments and the spectral pole rule

[Section 1 of the spectral proof](phase3/SPECTRAL-MULTIPLICITY-BOUND.md#1-a-finite-prefix-determines-moments-under-every-gaussian-tilt) derives the finite-prefix tilt identity and the singleton rule. It treats the nonflat partitions with a singleton and at most three distinct levels. The subsequent broader dimension bounds in that source note are background.

## H3. Mixed spectrum and the fourth-mark determinant

The [mixed pair classification](phase3/MIXED-FIVE-PAIR.md) derives the necessary family in the 1+1+1+2 case. The [main quartic proof](phase3/FIVE-QUARTIC-OBSTRUCTION.md#every-spectrum-with-three-singletons-and-one-double-level) gives the quartic determinant criterion and its exact positive coefficients in both fields. The [quartic verifier](phase3/five_quartic_obstruction.py) checks both mixed determinants and also the singular simple-spectrum constraints.

## H4. Five simple levels and exact exclusion

The [pair-recurrence derivation](phase3/SINGLETON-PAIR-CERTIFICATE.md#from-five-success-probabilities-to-a-detector) gives the necessary pair equations. The [singular pair equations](phase3/FIVE-QUARTIC-OBSTRUCTION.md#five-simple-levels-and-the-singular-pair-equations) and [regular projection and lifting](phase3/FIVE-QUARTIC-OBSTRUCTION.md#all-regular-five-simple-level-cases) cover the exceptional fibers and regular cases. Run the [exact projection-and-lifting verifier](phase3/five_regular_cad.py) for 16 open sectors with 74 real sections over the reals, and 14 sectors with 60 sections over the complexes. Exact root counts also cover the required exceptional cases. The upper bound uses these computations with the written continuation and positivity arguments.

## H5. Upper bound for the 2+3 spectrum

The [two-level upper proof](phase3/NEON-D5-2PLUS3-EXACT-7.md) combines the fourth- and sixth-order conditions for arbitrary cross-block entries. The [exact 2+3 verifier](phase3/neon_d5_2plus3_exact_7_verify.py) checks the rational identities and exclusions and includes separate numerical checks.

## H6. Exact sharpness witnesses

The [two exact lower witnesses](phase3/NEON-D5-H-AT-LEAST-7.md) and [lower-witness verifier](phase3/neon_d5_h_at_least_7_verify.py) give rational identities and strict effect inequalities for one instrument per field, with realizability certified by the stated intermediate-value argument. Floating-point word discrepancies illustrate the witnesses. The proof rests on the exact coefficients and positivity.

## H7. Independent checks and how to run them

The [Bernstein proof note](phase3/NEON-D5-EXACT-7.md) and [alternate verifier](phase3/neon_d5_exact_7_verify.py) reproduce the main exclusions by a separate route. The named proof-critical stages use exact arithmetic. The verifier also performs numerical random-matrix cross-checks.

The [archive guide](../../README.md#verify-the-files-and-run-the-python-checks) gives the full replay command. To run these certificates separately, install the [pinned requirements](requirements.txt) with a tested CPython version in an isolated environment. With that environment active and assertions enabled, run from this directory.

```sh
for name in five_quartic_obstruction five_regular_cad neon_d5_exact_7_verify neon_d5_2plus3_exact_7_verify neon_d5_h_at_least_7_verify neon_exact_h4_and_equal_blocks_verify; do
  python -B "phase3/$name.py" || exit
done
```

The `neon_*.py` verifiers write JSON reports beside their scripts. Run in an extracted copy. Reports referenced in the proof notes are generated outputs. Four additional included checks can be run with the same dependencies.

```sh
for name in mixed_five_pair_check mixed_five_tree_quartic singleton_pair_certificate collision_four_mark_bound; do
  python -B "phase3/$name.py" || exit
done
```

## Scope of the archive

[The short proof map](phase3/HORIZON-RESULTS.md) summarizes the dependencies. The chosen projection-and-lifting proof is executable from this archive. The numerical cross-checks supplement the exact exclusions. The joint archive also contains the [sharp rank-three proof and witnesses](../../rank-three/README.md), the [sharp rank-four proof and witnesses](../../rank-four/PROOF.md), and the [all-rank growth argument](../../growth/growth.tex) with its [sample-order checker](../../growth/check.py). Those results accompany the record-selection paper. Some source notes cite other historical proof variants. This release's dimension-five replay uses H1–H7, and its sharpness claim concerns dimension five.
