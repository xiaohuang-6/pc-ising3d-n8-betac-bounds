# `pc-ising3d-n8-betac-bounds` — Certified $\beta_c$ Interval for the 3D Simple Cubic Ising Model (`N8`)

Self-contained, Checker-verifiable proofs and `python-flint` (`arb` + exact `Fraction`/big-int) certificates for rigorous two-sided bounds on the critical inverse temperature $\beta_c(\mathbb{Z}^3)$ of the nearest-neighbor ferromagnetic Ising model $H(\sigma) = -\beta\sum_{\langle x,y\rangle}\sigma_x\sigma_y$ ($\sigma_x \in \{-1, +1\}$).

## Certified Result

$$
\frac{10841}{50000} = 0.216820 \;\le\; \beta_c(\mathbb{Z}^3) \;\le\; 0.230706 = \frac{115353}{500000}
$$

- **Width:** `0.013886` (**$2.68\times$ narrower** than `N7` + FSS 1976 width `0.0372035`).
- **Upper bound (Theorem 1, 100% self-contained analytical):** $\beta_c(\mathbb{Z}^3) \le \frac{1}{4}\ln(1 + W_3) = 0.230705942175\ldots < 0.230706$, derived from rotation-matrix reflection positivity $M(\phi) = M_0^{1/2} U R(\phi) U^T M_0^{1/2}$ yielding $\hat{G}_L(k) \le (\coth(2\beta) - u_L)/E(k)$ and exact elimination of $u_L$. Beats FSS 1976 ($W_3/6 = 0.2527310$) by $-0.022025$ ($3.43\times$ closer to Monte Carlo `0.221654626(5)`).
- **Lower bound (Theorem 2, random-timestamp GKS-2 + exact vertex discharging):**
  - Primary (using accepted `N7` input $\mu_3 \le 4.7114$, MacDonald et al. 2000): **$\beta_c(\mathbb{Z}^3) \ge \frac{10841}{50000} = 0.216820$** (beats `N7` `0.2155275` by $+0.0012925$ and Qiu 2026 `0.2164203` by $+0.0003997$).
  - With Pönitz–Tittmann (2000) $\mu_3 \le 4.7387$: $\beta_c(\mathbb{Z}^3) \ge \frac{431}{2000} = 0.21550$.
  - Zero-external-table (using our own `verify.py`-certified 3,083-state $L_{\max}=10$ Collatz–Wielandt bound $\mu_3 \le 4759839/1000000$): $\beta_c(\mathbb{Z}^3) \ge \frac{10727}{50000} = 0.214540$ (beats PT-2000 `0.21425`).

## Files

- `proof.md` — Complete proofs of Theorems 1 and 2, lemmas, comparison table, and verified references.
- `verify.py` — 160-bit `python-flint` `arb` outward-rounded interval verification, exact `Fraction` discharging over all $2^6 = 64$ neighbor masks, exact DFS cycle enumeration, exact $2^9$-state `arb` transfer matrix, exact big-int Collatz–Wielandt certificate, 12 tamper tests, and privacy scan.
- `verify.sh` — Single-command deterministic runner (`PYTHONDONTWRITEBYTECODE=1 python3 verify.py`).
- `candidate.json` — Machine-readable summary and exact rational endpoints.
- `check_output.txt` — Captured deterministic stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
- `log.md` — Concise derivation and verification log.

## Reproducing

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Requires Python 3 with `numpy` and `python-flint`. Runs in under 10 seconds with byte-identical output across repeated runs.
