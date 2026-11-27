# A two-frequency bound for the second moment of the Erdős–Hooley Delta-function

LaTeX source for the paper. Let Δ(n) be the largest number of divisors of n in an interval of logarithmic length one. The paper proves

* Σ_{n≤x} Δ(n)² ≍ x log x;
* Σ_{n≤x} ρ(n)Δ(n)² ≍ x (log x)^{4z−3} for multiplicative weights ρ of prime mean z > 8/9 (the de la Bretèche–Tenenbaum class M_z), with an extra log log x factor in the upper bound at z = 8/9;
* the same upper bounds in short intervals (x, x+y] with x^ε ≤ y ≤ x, and a divisor-pair corollary.

The key input is Proposition 3.3, a two-frequency bound for the harmonic sum of |τ(n,θ)τ(n,φ)|. It decays like (1+|θ−φ| log x)^{−z/4}, and the decay comes from an explicit degree-three trigonometric minorant (Lemma 3.1).

## Files

| File | Contents |
|---|---|
| `delta_second_moment.tex` / `.pdf` | Manuscript |
| `scripts/verify_minorant.py` | Numerical check of Lemma 3.1 and its closed-form identity (the lemma itself has a short algebraic proof) |
| `scripts/lp_minorant.py` | Linear programme behind Remark 6.1 (higher-degree minorants; numerical only) |
| `scripts/heuristic_constants.py` | Resonance constants and the generic exponent 2 − 16/π² of Remark 6.2 |

Build: `pdflatex delta_second_moment.tex`, run twice. The scripts need `numpy` and `scipy`.

## History

The first version used the degree-two inequality (A−B)² ≥ (cos a − cos b)²/16. That gave the decay exponent z/8 and the threshold 16/17. The current version uses the degree-three minorant, which gives z/4 and 8/9. The lower bound and the transference step are now cited one-sidedly, matching what de la Bretèche–Tenenbaum's Lemma 3.1 and (1.3) actually provide.
