# Projection dimensions

**Apollo Huang** · [apollo@gradprop.org](mailto:apollo@gradprop.org) · [ORCID 0009-0005-3161-8756](https://orcid.org/0009-0005-3161-8756)

[Software v1.0.0](https://github.com/apolloh0/projection-dimensions/releases/tag/v1.0.0) · [Zenodo DOI 10.5281/zenodo.25822552](https://doi.org/10.5281/zenodo.25822552)

Eight Python programs reproduce finite calculations for two related preprints.

- **Projection dimensions of tensor powers over field extensions** uses the six programs in [checks/main](checks/main/). The [calculation guide](checks/main/README.md) explains the systems and the specialization tests.
- **Projection dimensions on curves and the refined slope theorem** uses the two programs in [checks/curves](checks/curves/) for the examples and rank thresholds in Section 5.

## Reproduce the eight calculations

From the repository root, use Python 3.10 or newer with assertions enabled.

    python3 -I -B verify.py

The verifier checks its own file and the calculation files against SHA256SUMS. It launches each of the eight programs separately, compares standard output with the five saved records and reports the first difference. It normalizes Windows line endings. No network access or third-party Python modules are required. For an integrity check alone, run this instead.

    python3 -I -B verify.py --hashes-only

| Programs in run order | Saved record | Scope |
| --- | --- | --- |
| check_mixed, check_projections, check_low_twists, check_sharpness | [Combined output](checks/main/results.txt) | Mixed dimensions, flags, specializations, small twists and sharp examples |
| check_complements | [Complements](checks/main/complements.txt) | Discarded directions, finite fields and split families |
| check_coefficients | [Coefficients](checks/main/coefficients.txt) | Signed Euler values in (B.2) |
| check_refined_slopes | [Sparse family](checks/curves/refined-checks.txt) | Exponent counts, rank cutoffs and a cubic example |
| check_slope_examples | [Slope examples](checks/curves/slope-results.txt) | Coordinate minima and an illustration of the half-rank limit |

The [main calculation guide](checks/main/README.md) explains the test systems, specialization certificates and limitations. For curves, the first [program](checks/curves/check_refined_slopes.py) counts exponent sums and compares them with the loss formulas. The [second](checks/curves/check_slope_examples.py) computes minima in split presentations directly. Neither calculation establishes descent or the line-map lemma. Some printed ratios and limit comparisons use floating-point arithmetic.

## Verification scope

The manifest covers the verifier, eight programs, five output records and the main calculation guide. The repository description and citation metadata can be updated separately. Python 3.12.14 was used to check this distribution. Successful execution reproduces finite computations. The general mathematical statements require proofs.

## Contributions and citation

Apollo Huang directed the project and read the results. OpenAI Codex, including GPT-6.3 Astra, developed substantial parts of the mathematics, text and Python calculations. Anthropic Claude Fable 5.2 generated the pre-submission critiques and additional tests. Huang has not personally checked every proof. The papers have not received independent human peer review or formal verification.

See [CITATION.cff](CITATION.cff) for software citation metadata. Cite the release you actually used alongside the relevant preprint.

## License

Apollo Huang licenses the Python code under the [Apache License, Version 2.0](LICENSE). The original text and figures are licensed under [Creative Commons Attribution 4.0 International](LICENSES/CC-BY-4.0.txt). When reusing the text or figures, credit Apollo Huang, link to [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and indicate any changes. These licenses do not extend to material credited to third parties.
