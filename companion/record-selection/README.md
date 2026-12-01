# Record-selection companion

Read [When Does Requiring One More Success Change Earlier Records?](../../record-selection.pdf) for the sampling rule, the distributional proof, and the written reduction from binary to joint word laws. These scripts reproduce examples and check selected identities for a single real or complex Haar draw shared within each block. The law conditions on success at every scheduled trial. The [archive guide](../../README.md#verify-the-files-and-run-the-python-checks) explains how to replay the checks together and links to the sharp rank-three and rank-four proofs and the growth argument. The steps below run the individual certificates.

## R1. Exact examples and model boundaries

Run from this directory with Python assertions enabled.

```sh
for name in spectral_horizon notebook_spectrum_challenge overlap_counterexample fable_overlap_horizon consistency_delay; do
  python3 -B "phase3/$name.py" || exit
done
python3 -B check_selection.py
python3 -B check_selection_boundaries.py
```

The first two scripts check disjoint spectra. The next two certify individual fourth- and fifth-success counterexamples. The delay script tests more general hidden laws. The last pair checks silent padding, a shared versus resampled draw, and the distinction between marginal independence and consistency of the full word.

## R2. Symbolic spherical moment checks

Install the versions in [requirements.txt](requirements.txt) in a Python environment. Run from the same directory.

```sh
for name in overlap_three complex_record_selection qubit_overlap_horizon; do
  python -B "phase3/$name.py" || exit
done
```

These calculations check the noncommuting three-dimensional example, the complex realification, and the exact two-level moment obstruction. The distributional classification itself uses the written proof.

## R3. Four Lean certificates

Use Lean 4.24.0 and mathlib v4.24.0 with built dependencies. Set `companion_root` to the absolute path of this directory and run the following in the prepared mathlib checkout.

```sh
lean --version
for name in NotebookSpectrum OverlapEndpoint QubitOverlapHorizon FixedDimensionHorizon; do
  lake env lean -DwarningAsError=true "$companion_root/phase3/$name.lean" || exit
done
```

- [NotebookSpectrum](phase3/NotebookSpectrum.lean) checks the disjoint-spectrum variance identity and algebraic implication.
- [OverlapEndpoint](phase3/OverlapEndpoint.lean) checks the compressed-rank contradiction, uniqueness of the real tail exponent, and exact arithmetic for the given fourth-record moments.
- [QubitOverlapHorizon](phase3/QubitOverlapHorizon.lean) checks the cleared two-level obstruction and rational differences.
- [FixedDimensionHorizon](phase3/FixedDimensionHorizon.lean) checks finite ideal generation for the polynomial-test argument.

The written analysis supplies the measure-theoretic reductions, Gaussian and spherical laws, the eigenspace limit and beta-tail estimates, and the identification of the selected-word integrals with polynomial tests. The Lean files take the indicated analytic inputs as hypotheses.
