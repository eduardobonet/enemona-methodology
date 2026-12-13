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

## Part 3: Exhaustive Scan of **All `4.77M` Real Published ENEM 2020 & 2021 Scores** (Exact `k = 1` Real Student Pairs)

To verify against **real INEP `NU_NOTA` scores directly (zero model involved)**, we scanned every student in ENEM `2020` and `2021` across all 4 areas (`4,767,830` total student rows) via exact bitmask hashing to find **every** pair of real students $(X, Y)$ whose response sheets were identical on all questions except **exactly `k = 1` extra correct answer**:

| Edition & Area | Real Students ($N$) | Duplicate Score Mismatches | Exact `k = 1` Real Pairs | Official `NU_NOTA` Inversions (`X < Y`) | Official 1-Dec Ties (`X == Y`) | Real `+1` Gain (P05 / Median / Max) | Example Floor Tie (`X == Y`, $k_X$) |
| :---: | ---: | ---: | ---: | :---: | :---: | :---: | :---: |
| **2020 MT** | `624,507` | `0` | `40,583` | **`0`** (`0.0000%`) | `2,882` (`7.10%`) | `+0.0` / `+5.7` / `+73.5 pt` | `335.2` ($k_X = 3$) |
| **2020 CN** | `624,559` | `0` | `9,465` | **`0`** (`0.0000%`) | `62` (`0.66%`) | `+0.1` / `+6.7` / `+52.7 pt` | `348.4` ($k_X = 5$) |
| **2020 CH** | `662,454` | `0` | `9,484` | **`0`** (`0.0000%`) | `143` (`1.51%`) | `+0.2` / `+10.4` / `+72.2 pt` | `372.7` ($k_X = 7$) |
| **2020 LC** | `663,103` | `0` | `982` | **`0`** (`0.0000%`) | `11` (`1.12%`) | `+0.1` / `+5.8` / `+53.0 pt` | `325.9` ($k_X = 4$) |
| **2021 MT** | `533,833` | `0` | `34,508` | **`0`** (`0.0000%`) | `666` (`1.93%`) | `+0.7` / `+8.1` / `+68.2 pt` | `365.1` ($k_X = 2$) |
| **2021 CN** | `533,837` | `0` | `8,185` | **`0`** (`0.0000%`) | `87` (`1.06%`) | `+0.2` / `+4.5` / `+59.7 pt` | `345.2` ($k_X = 4$) |
| **2021 CH** | `562,486` | `0` | `12,249` | **`0`** (`0.0000%`) | `20` (`0.16%`) | `+1.1` / `+11.8` / `+57.4 pt` | `332.9` ($k_X = 2$) |
| **2021 LC** | `563,051` | `0` | `4,810` | **`0`** (`0.0000%`) | `35` (`0.73%`) | `+0.4` / `+7.6` / `+52.3 pt` | `383.8` ($k_X = 5$) |
| **Total** | **`4,767,830`** | **`0`** | **`120,266`** | **`0` (`0.0000%`)** | **`3,906` (`3.25%`)** | — | — |

**Conclusion on Real Official Scores:**
- Across **all `120,266` real single-question dominance pairs** in ENEM 2020 & 2021, INEP's published `NU_NOTA` has **zero inversions (`0 / 120,266`)** and **zero duplicate-response discrepancies (`0 / 4.77M`)**.
- **Strict inequality (`X > Y`) holds in `92.9%–99.84%`** of real `k = 1` pairs at INEP's published 1-decimal precision; the remaining `0.16%–7.10%` are exact `0.0 pt` rounding ties exclusively near the floor (`k_X = 2..7`, `325–384 pts`) where 1 extra hit on a hard item adds `< 0.05 pts`.

![Dominance Consistency Audit on ENEM 2021 MT](fig_consistency_monotonicity.png)
