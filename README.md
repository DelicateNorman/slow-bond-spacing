# Diminishing returns from separating two slow bonds

In a half-filled periodic TASEP with two equal slow bonds, does the gain in current from adding one site of separation always decrease strictly up to opposite bonds? The [research note](proof.pdf) proves the claim for all sizes when r ≤ 1/(100n²), and at every rate between zero and one through 12 sites. It also gives a separate sufficient condition at a fixed separation, independent of system size.

![Diagram of the half-filled ring and the incremental currents for three different rates](spacing.png)

## Reproduction

Use Python 3.12.3 and python-flint 0.9.0. From this directory run

```sh
sh run.sh > results.txt
diff -u output.txt results.txt
```

- [verify.py](verify.py) calls [pencil.py](pencil.py) to reconstruct 20 pairs of integer polynomials. It checks their coefficients, the homogeneous current, both terms in the small-rate expansion and 15 transformed comparison polynomials. Its size range is fixed.
- [current.json](current.json) is a list of records [n, d, U, D] in lexicographic order. Each coefficient list is in ascending powers of r. The current is rU/(2D). The unreduced determinants can share powers of r. Regenerate with `python3 -B verify.py --build > new.json` and check with `python3 -B verify.py new.json`.
- [independent.py](independent.py) uses the full binary configurations, solves fast first-step equations and compares stationary currents at three rates. These independent comparisons are consistency checks.
- [controls.py](controls.py) supplies 27 malformed or altered records and files.
- [figure.py](figure.py) uses NumPy 2.5.5 and Matplotlib 3.11.2. The plot uses rational evaluation of the saved currents before conversion to plotting coordinates. Compile [proof.tex](proof.tex) with latexmk and TeX Live including newtx.

See the [audit](audit.md), [development record](log.md) and [timestamped actions](actions.jsonl). The sign test proves the finite comparisons. The analytical bounds for arbitrary sizes require review.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, computation, verification, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
