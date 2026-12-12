# Spherical record selection and sharp finite horizons

## Revised preprints · 12 December 2026

These preprints update the layout, AI contributions and verification statements. The papers have not been peer reviewed.

**Seven Successes Suffice in Five Dimensions** · v1.0.1

[PDF](editions/five-dimensional-horizon-v1.0.1/five-dimensional-horizon.pdf) · [Source](editions/five-dimensional-horizon-v1.0.1/paper-source.zip) · [Changes](editions/five-dimensional-horizon-v1.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/record-selection/releases/tag/five-dimensional-horizon-v1.0.1) · [Paper page](https://ernopirinen.com/research/five-dimensional-horizon/) · [Zenodo](https://doi.org/10.5281/zenodo.25127632)

**When Does Requiring One More Success Change Earlier Records?** · v1.0.1

[PDF](editions/record-selection-v1.0.1/record-selection.pdf) · [Source](editions/record-selection-v1.0.1/paper-source.zip) · [Changes](editions/record-selection-v1.0.1/EDITION-NOTES.md) · [GitHub release](https://github.com/eprnn/record-selection/releases/tag/record-selection-v1.0.1) · [Paper page](https://ernopirinen.com/research/record-selection/) · [Zenodo](https://doi.org/10.5281/zenodo.25127629)

## Research and earlier materials

Erno Pirinen · 1 December 2026

This verification archive accompanies two linked papers.

- [When Does Requiring One More Success Change Earlier Records?](record-selection.pdf) classifies when a label share is independent of total success for real and complex spherical quadratic forms. It proves sharp horizons of 3, 4 and 6 in dimensions two, three and four, and an unbounded lower bound across dimensions. The [record-selection companion](companion/record-selection/README.md) maps the examples and Lean certificates to the paper. [Cite version 1.0.0](https://doi.org/10.5281/zenodo.24730805).
- [Seven Successes Suffice in Five Dimensions](five-dimensional-horizon.pdf) proves the sharp horizon of 7 in both fields using a written reduction and exact computer algebra. The [five-dimensional companion](companion/five-dimensions/README.md) maps the proof and replay. [Cite version 1.0.0](https://doi.org/10.5281/zenodo.24730807).

Both papers concern population word laws with a single Haar direction reused within a block and selection on success at every scheduled trial. The finite horizons specify how many adjacent law comparisons suffice to force consistency at all lengths. Each PDF links to the companion’s version 1.0.0 DOI. Each paper gives its own contribution disclosure and discusses the scope of its priority claims.

[Source and release files on GitHub](https://github.com/eprnn/record-selection/releases/tag/v1.0.0).

## Verify the files and run the Python checks

From the extracted archive root, use CPython with assertions enabled. The full pinned Python suite has been replayed on CPython 3.12.14 and 3.13.15. The standard-library checks have also been replayed on CPython 3.14.10.

```sh
python3 -B verify.py --hash-only
python3 -B verify.py --stdlib
```

The first command checks the supplied SHA-256 manifest. The second runs the standard-library arithmetic and witness checks in a temporary copy. For the full Python replay use the four [pinned dependencies](companion/five-dimensions/requirements.txt).

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r companion/five-dimensions/requirements.txt
.venv/bin/python -B verify.py
```

For offline installation, obtain compatible wheels in advance and add `--no-index --find-links /path/to/wheels` to the install command. Wheel compatibility depends on the Python version and platform. The verifier runs the scripts in a temporary copy and compares selected output with the supplied reference text. The dimension-five replay includes exact identities and root counts as well as separate numerical cross-checks. The written proof explains why the exact computations establish the exclusions.

## Optional Lean replay

Prepare the root of a mathlib v4.24.0 Lake checkout with its dependencies built or fetched from the mathlib cache. Use Lean 4.24.0 and put `lake` on PATH. The path passed to `--mathlib` must let `lake env lean` find both Mathlib and its dependencies. From the archive root run:

```sh
python3 -B verify.py --stdlib --mathlib /path/to/prepared/mathlib
```

This checks the four Lean certificates alongside the standard-library Python checks. Use `.venv/bin/python -B verify.py --mathlib /path/to/prepared/mathlib` to include the full Python suite. The [Lean proof map](companion/record-selection/README.md#r3-four-lean-certificates) identifies the algebraic statements and the analytic hypotheses supplied by the paper.

## Proof files included with the papers

- [Rank three](rank-three/README.md) includes the TeX proof, exact binary witnesses and a standard-library checker using rational arithmetic. The README records the underlying proof and verifier digests.
- [Rank four](rank-four/PROOF.md) maps the TeX proof and exact binary witnesses to the [standard-library replay](rank-four/replay.py) and its [expected output](rank-four/replay.txt).
- [Growth bound](growth/growth.tex) gives the all-rank proof from a projector construction by Anthropic Claude Fable 5.2 and a unified proof for both fields by Google Gemini 4 Neon. The [SymPy check](growth/check.py) checks Taylor recurrences and Sturm counts at the sample orders in the [expected output](growth/CHECK.txt). The written argument covers all orders.
- [Worked lift](lift/worked-lift.tex) illustrates the dimension-five projection and lifting. The [input digest](lift/SOURCE.sha256) identifies the supplied `five_regular_cad.py`; the [replay](lift/replay.py) prints the [fiber tally and isolating intervals](lift/RESULT.txt).

Technical notes, proof files and checker filenames retain their source identifiers so that citations and checksums remain traceable.

## Rebuild the PDFs

From the archive root, use Tectonic 0.17.0 and its prepared TeX bundle cache. The rebuild uses the supplied TeX sources and shared style and writes to a separate directory.

```sh
mkdir -p rebuilt
SOURCE_DATE_EPOCH=1796155200 tectonic --only-cached --outdir rebuilt record-selection.tex
SOURCE_DATE_EPOCH=1796155200 tectonic --only-cached --outdir rebuilt five-dimensional-horizon.tex
cmp record-selection.pdf rebuilt/record-selection.pdf
cmp five-dimensional-horizon.pdf rebuilt/five-dimensional-horizon.pdf
```

Byte-for-byte comparison depends on the engine, TeX bundle, font resources and build epoch. The cache must include Latin Modern Mono (`lmmono10-regular.otf`). Omit `--only-cached` if Tectonic needs to fetch missing bundle resources. Python wheels, the Lean toolchain and mathlib checkout, and the TeX cache are external prerequisites.
