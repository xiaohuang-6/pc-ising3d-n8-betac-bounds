# Derivation & Verification Log

1. **Upper bound (Theorem 1):**
   - Formulated the rotation-matrix bond perturbation $M(\phi) = M_0^{1/2} U R(\phi) U^T M_0^{1/2}$ on periodic even tori $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$.
   - Verified orthogonality $\|U R(\phi) U^T\|_{\mathrm{op}} = 1$, symmetry $M(\phi)^T = M(-\phi)$, and exact Taylor expansion $\ln M(\phi) = \beta\sigma\sigma' + \alpha(\sigma-\sigma')\phi - \frac{1}{2}[1 + 2\alpha^2(1-\sigma\sigma')]\phi^2 + O(\phi^3)$ with $2\alpha^2 = (e^{4\beta}-1)/2$.
   - Derived the sharp nearest-neighbor infrared bound $\hat{G}_L(k) \le (\coth(2\beta) - u_L)/E(k)$ and verified it exhaustively on exact 1D ($L=8$) and 2D ($4\times 4$) Ising tori.
   - Eliminated $u_L$ via $3(1 - u_L) \le \coth(2\beta) - u_L \implies 1 - u_L \le 1/(e^{4\beta}-1)$, giving $\beta_c(\mathbb{Z}^3) \le \frac{1}{4}\ln(1 + W_3) < 115353/500000 = 0.230706$.
   - Cross-checked Watson's triple integral $W_3$ to $< 10^{-45}$ between Glasser–Zucker (1977) Gamma product and Watson (1939) AGM elliptic-integral formula in 160-bit `python-flint` `arb`.

2. **Lower bound (Theorem 2):**
   - Started from Fisher's shortest-path high-temperature bound with induced chord set $F(\gamma) = E_{\mathrm{ind}}(V(\gamma))$.
   - Proved the random-timestamp GKS-2 inequality $\ln(Z_\Lambda^{\mathrm{even}}/Z_{\Lambda\setminus F}^{\mathrm{even}}) \ge c_4(t) N_4(F) + c_6(t) N_6^{\mathrm{cube}}(F)$ on the $2 \times 3 \times 3$ box $H_e \setminus \{e\}$.
   - Proved the exact $\alpha = 3/8$ plaquette discharging ($N_4 \ge \frac{5}{2}n + \frac{1}{2}$, straight $\ge 3$, turn $\ge 5/2$, $d=1 \ge 3/2$) over all 64 neighbor masks in exact `Fraction` arithmetic.
   - Enumerated all 4 unit 4-cycles and 32 bounding-box-$(1,1,1)$ 6-cycles per edge, verified containment in $H_e$ for every edge of every cycle, and proved $N_6^{\mathrm{cube}} \ge \frac{28}{3}n + \frac{4}{3}$ (straight $\ge 32/3$, turn $\ge 28/3$).
   - Evaluated $Z_{H_e\setminus\{e\}}^{\mathrm{even}}$ and $x_{\max} = \langle\sigma_e\rangle_{H_e\setminus\{e\}}$ via exact 512-state layer transfer matrix in 160-bit `arb`.
   - Certified $\beta_c \ge 10841/50000 = 0.216820$ (with accepted `N7` input $\mu_3 \le 4.7114$), $\beta_c \ge 431/2000 = 0.21550$ (with PT-2000 $\mu_3 \le 4.7387$), and zero-external-table $\beta_c \ge 10727/50000 = 0.214540$ (via exact 3,083-state $L_{\max}=10$ big-int Collatz–Wielandt).

3. **Caught and fixed during verification:**
   - Caught `Fraction.numerator` reduction mismatch against fixed `w_den = 10**9` and wrong rounding direction (`floor` instead of `ceil`) on $e^{-g}$ weights in the self-contained Collatz–Wielandt check; fixed with `arb_ceil_num`. (Negative tamper test `T8` independently flagged the issue.)
   - Removed wall-clock timing from stdout for byte-identical repeated runs.
   - Updated `candidate.json` to exact reduced rational strings.
