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
