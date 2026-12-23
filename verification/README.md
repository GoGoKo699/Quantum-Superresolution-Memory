# Reproducing the checks

Run from the repository root with Python 3.11 or later. The gap and budget scripts need only the standard library. The receiver and its tests use NumPy (1.24 or later). No data download is needed.

```sh
python verification/verify_gap.py
python verification/budget.py
python verification/receiver.py 8 0.375
python verification/test_receiver.py -v
```

## What to expect

- [verify_gap.py](verify_gap.py) encloses the coherent overlap by alternating Taylor sums, verifies the polynomial identity, then checks all coefficients on six intervals with exact fractions. The thresholds are 0.871139174 for one-way success from above, 0.875485178 for joint success from below and 0.004346004 for their difference from below. See the [derivation](../science/certificate.md).
- [budget.py](budget.py) evaluates the lower-bound formula for powers 6, 12, 18 and 24. The last column rounds to 0.71240385, 0.86104201, 0.87403554 and 0.87534016. This is high-precision arithmetic with rounded output. The [uniform finite comparison](../science/finite.md) uses separate analytic inequalities.
- [receiver.py](receiver.py) prints an ideal success of 0.863558823086 for eight hits at slope 0.375 and simulates one decision. The inputs are a count of accepted hits and the positive slope of the two side rays. These are downstream of centering and filtering. A random trial is an illustration.
- [test_receiver.py](test_receiver.py) runs four test groups. It explores every branch for one to six hits at four slopes, checking orthogonality, gate unitarity, total probability and agreement within 3e−12 with the trace norm of the full tensor density matrices. It also compares redrawn and shared signs, exercises a 2,048-hit trajectory and checks invalid inputs.

The executable receiver uses floating point. Individual gate choices can differ with the numerical linear algebra library. The proof allows ideal precision. These tests do not bound accumulated rounding, detector losses, gate noise or experimental overhead.

## A flagged erasure between halves

For the [two-half test](../science/flagged-erasure.md), keep Python assertions enabled. The first command needs only the standard library and runs both the classical bound and the [sharp fallback certificate](../science/fallback-certificate.md). The second requires NumPy.

```sh
python verification/erasure_witness.py
python verification/erasure_direct.py
```

- [erasure_endpoint.py](erasure_endpoint.py) can also run on its own. It encloses the plane and its contacts by contraction, checks minima near the contacts and covers the remaining domain by Bernstein subdivision. Expect 519 terminal rectangles, maximum depth 77 and five rectangles inside the local boxes. It verifies positive attaining weights, a fallback of 0.843142646022296 to 15 decimal places and a rotation derivative between 0.10607546 and 0.10607547.
- [erasure_witness.py](erasure_witness.py) uses outward-rounded intervals to bracket the positive eigenvalues from three-column Gram matrices. At 90% survival the original five rows give 0.87290569621447 and the variant with odd entries ±37/4 gives 0.87291169746625. The script checks both affine comparisons at survival probabilities 0.81 and 0.95. The argument closer to one uses the rotation in the two-half analysis.
- [erasure_direct.py](erasure_direct.py) independently forms the product-space matrices, traces out the memory, reconstructs the four-record endpoint from rounded contacts and estimates the rotation derivative. A different classical measurement reports all five rows separately and gives 0.86252235523148 with either flag. This script is a floating-point diagnostic.

These checks concern one erasure at a specified cut. The optimal score over all noisy instruments remains open.
