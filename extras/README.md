# Extras

Side results from the source document (the original research notes that the paper came from). The paper's algorithm and its proofs do not use anything in this folder. It is kept because these results were checked during the verification; see the [verification report](../VERIFICATION_REPORT.md).

## Lean

[`lean/Order4.lean`](lean/Order4.lean) proves a closed formula for the number of pairs (π, G) with π⁴ = id and π an automorphism of G. It builds as the `Extras` library of the Lean project in [`../GraphProof/`](../GraphProof/), so `lake build` there checks it too. It uses only Lean's three standard axioms.

## Python

| Test | Claim checked |
|---|---|
| `test2_hessenberg.py` | A Hessenberg-determinant identity and log-normal moments |
| `test4_hypercontractive.py` | A hypercontractive inequality between Burnside sums |
| `test5_gram.py` | Gram positivity of two kernels, and a total-positivity conjecture |
| `test6_poles.py` | A pole tower and residue expansion of a generating function |
| `test7_order4.py` | The π⁴ = id formula, also proved in `lean/Order4.lean` |

```bash
pip install sympy mpmath
python extras/verification/run_all.py
```

Logs are in [`verification/results/`](verification/results/). Test 5 reports two failures on purpose: they are counterexamples showing that the total-positivity conjecture is false (a 6×6 minor of B(2) equals −4535420).
