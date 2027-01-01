# Projection dimensions

Ten Python programs reproduce finite calculations for two related preprints.

- [**Projection dimensions of tensor powers over field extensions**](https://hexagonmath.org/2612.12989v2) uses the seven programs in [checks/main](checks/main/). The [calculation guide](checks/main/README.md) explains the systems, the specialization tests and the normalization calculation added for the revision.
- [**Projection dimensions on curves and the refined slope theorem**](https://hexagonmath.org/2701.00026) has three programs in [checks/curves](checks/curves/). Two cover Sections 5.1–5.4. The third accompanies the revised proof of Proposition 3.2 and the examples in Sections 5.2 and 5.5 of v2.

## Reproduce the ten calculations

From the repository root, use Python 3.10 or newer with assertions enabled.

    python3 -I -B verify.py

The verifier checks its own file and the calculation files against SHA256SUMS. It launches each of the ten programs separately, compares standard output with the seven saved records and reports the first difference. It normalizes Windows line endings. No network access or third-party Python modules are required. For an integrity check alone, run this instead.

    python3 -I -B verify.py --hashes-only

| Programs in run order | Saved record | Scope |
| --- | --- | --- |
| check_mixed, check_projections, check_low_twists, check_sharpness | [Combined output](checks/main/results.txt) | Mixed dimensions, flags, specializations, small twists and sharp examples |
| check_complements | [Complements](checks/main/complements.txt) | Discarded directions, finite fields and split families |
| check_coefficients | [Coefficients](checks/main/coefficients.txt) | Signed Euler values in (B.2) |
| check_normalization | [Normalization](checks/main/normalization-results.txt) | Exact loss on the cuspidal cubic, including non-coordinate quotients |
| check_refined_slopes | [Sparse family](checks/curves/refined-checks.txt) | Exponent counts, rank cutoffs and a cubic example |
| check_slope_examples | [Slope examples](checks/curves/slope-results.txt) | Coordinate minima and an illustration of the half-rank limit |
| check_curve_revision | [Additional curve checks](checks/curves/revision-results.txt) | Nonreduced fibre, sparse counts and the seven-column cubic example |

The [main calculation guide](checks/main/README.md) explains the test systems, specialization certificates and limitations. For curves, the first [program](checks/curves/check_refined_slopes.py) counts exponent sums and compares them with the loss formulas. The [second](checks/curves/check_slope_examples.py) computes minima in split presentations directly. Some printed ratios and limit comparisons use floating-point arithmetic.

The [third program](checks/curves/check_curve_revision.py) checks growth in a nonreduced fibre algebra and compares sparse counts with the missing-section bound. For the seven-column example it checks the displayed projection through length 12 with `c^3 = 0`. A separate specialization sets `c = 0` and scans the 40 constant kernel lines over the three-element field at length two. This finite scan cannot establish optimality over the function field. See the proof of Proposition 5.3 for that step.

## Verification scope

The manifest covers the verifier, ten programs, seven output records and the main calculation guide. The repository description and citation metadata can be updated separately. Python 3.12.14 was used to check this distribution. Successful execution reproduces finite computations. The general mathematical statements require proofs.

## Contributions and citation

The sole human contributor directed the project and read the results, without personally checking every proof. OpenAI Codex, including GPT-6.3 Astra, developed substantial parts of the mathematics, text and Python calculations. Anthropic Claude Fable 5.2 generated the initial critiques and additional tests. OpenAI Codex (GPT-6 family) assisted with the revised proofs, additional curve checks and editing. The papers have not received independent human peer review or formal verification.

See [CITATION.cff](CITATION.cff) for software citation metadata. Cite the release you actually used alongside the relevant preprint.

## License

- Python code — [Apache License 2.0](LICENSE)
- Original text and figures — [Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSES/CC-BY-4.0.txt)
