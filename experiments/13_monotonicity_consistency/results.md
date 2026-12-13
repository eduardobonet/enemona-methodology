# Experiment 13 — Dominance Monotonicity / Consistency Audit

**Property Tested:** If scoresheet $X$ answered correctly **every** question that scoresheet $Y$ answered correctly, plus one or more additional questions ($X \supsetneq Y$), then $\text{Score}(X) > \text{Score}(Y)$ strictly.

**Script:** [`run.py`](run.py) | **Raw metrics:** [`metrics.json`](metrics.json) | **Runtime:** `11.1s`

---

## Theoretical Guarantee (Why 3PL Satisfies Strict Dominance Monotonicity)

For any 3PL item with strictly positive discrimination $a_j > 0$ and pseudo-guessing $0 \le c_j < 1$, the item characteristic curve $P_j(\theta) = c_j + (1 - c_j)\sigma(D a_j(\theta - b_j))$ is strictly increasing in $\theta$, so the likelihood ratio $P_j(\theta) / (1 - P_j(\theta))$ satisfies the **Strict Monotone Likelihood Ratio Property (MLRP)**. By Chebyshev's inequality / Karlin's theorem, flipping any observed item from `0 -> 1` strictly increases the unrounded EAP posterior mean:

$$\hat{\theta}_{\text{EAP}}(X) - \hat{\theta}_{\text{EAP}}(Y) = \frac{\operatorname{Cov}_{W(\cdot \mid Y)}\!\big(\theta,\; P_j(\theta)/Q_j(\theta)\big)}{\mathbb{E}_{W(\cdot \mid Y)}\!\big[P_j(\theta)/Q_j(\theta)\big]} > 0$$

Because `enemona` enforces $a_j \ge 0.05 > 0$ (`bounds_a = (0.05, 5.0)`), strictly monotone unwarping $\phi'(b) \ge 0.10$, and exact log-space `log_icc_3pl` without tail clipping, strict unrounded dominance holds mathematically across the entire score spectrum. The only practical caveat is **1-decimal rounding (`0.1 pt`)** when a low-scoring student flips a very hard, high-guessing item (yielding a real gain of `+0.01 to +0.04 pts` that rounds to a tie — which happens in **official INEP scores too**).

---

## Part 1: Exhaustive Single-Bit Flip Audit (`575,627` Pairs Across All 4 Areas of ENEM 2021)

Every missed observed item across `5,000` real 2021 students per area was flipped `0 -> 1` and scored under **Official INEP 2021**, **Enemona `M2` Blind** (severe bias + 15% poison), and **Naive `M0` Blind** (severe bias + 15% poison):

| 2021 Area | Total 1-Bit Flips | Raw Float64 Inversions (`Off` / `M2` / `M0`) | 1-Decimal Ties (`Off` / `M2` / `M0`) | `M2` Min Raw Gain | Median +1 Gain (`Off` / `M2`) |
| :---: | ---: | :---: | :---: | ---: | :---: |
| **MT** | `155,808` | **`0` / `0`** / `0` | `1.07%` / `3.14%` / `8.61%` | `+0.0038 pt` | `+10.8` / `+7.2 pt` |
| **CN** | `152,237` | **`0` / `0`** / `0` | `0.20%` / `1.62%` / `12.81%` | `+0.0063 pt` | `+6.0` / `+3.1 pt` |
| **CH** | `136,867` | **`0` / `0`** / **`4`** | `0.01%` / `0.60%` / `6.78%` | `+0.0046 pt` | `+7.1` / `+7.3 pt` |
| **LC** | `130,715` | **`0` / `0`** / **`6`** | `0.83%` / `3.23%` / `16.89%` | `+0.0001 pt` | `+6.9` / `+7.4 pt` |
| **Total** | **`575,627`** | **`0` / `0`** / **`10`** | `0.01–1.07%` / `0.60–3.23%` / `6.78–16.89%` | **`> 0` everywhere** | — |

- **Enemona `M2` Blind** achieves **`0` raw inversions and `0` raw ties across all `575,627` dominance flips (`100.0000%` strict)** — matching Official INEP (`0 / 575,627`), while cutting 1-decimal rounding ties **3×–8×** relative to Naive `M0` (which also suffers `10` raw float64 inversions under poison-induced parameter distortion on `CH`/`LC`).

---

## Part 2: `10,000` Real Student Dominance Pairs Mined Directly from ENEM 2021 `MT`

We mined `10,000` real pairs of distinct students $(X, Y)$ directly from ENEM 2021 `MT` microdata where $X$ answered correctly every item $Y$ got right plus $1$ to $37$ extra items (median `+25` items):
- **Published Official `NU_NOTA_MT`:** **`0` inversions, `0` 1-decimal ties (`100.00%` strictly better)**.
- **Enemona `M2` Blind:** **`0` raw inversions, `0` raw ties, `0` 1-decimal ties (`100.00%` strictly better)**, with **`r = 0.9576`** correlation between `M2`'s predicted gain $\Delta_{\text{M2}}(X, Y)$ and INEP's official gain $\Delta_{\text{INEP}}(X, Y)$.

![Dominance Consistency Audit on ENEM 2021 MT](fig_consistency_monotonicity.png)
