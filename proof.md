# Certified Two-Sided Bounds on the Critical Coupling $\beta_c$ of the 3D Simple Cubic Ising Model

**Block:** `ising-3d` / `N8` (*Narrower certified $\beta_c$ interval*)  
**Model:** Nearest-neighbor ferromagnetic Ising model on the simple cubic lattice $\mathbb{Z}^3$, with Hamiltonian
$$
H(\sigma) = -\beta \sum_{\{x,y\} \in E(\mathbb{Z}^3)} \sigma_x \sigma_y, \qquad \sigma_x \in \{-1, +1\}, \quad \beta > 0.
$$

## Main Results

1. **Theorem 1 (Upper bound, 100% self-contained analytical + `arb`):**
   $$
   \beta_c(\mathbb{Z}^3) \le \frac{1}{4}\ln\!\big(1 + W_3\big) = 0.230705942175\ldots < \frac{115353}{500000} = 0.230706,
   $$
   where $W_3 = \frac{1}{\pi^3}\int_{[0,\pi]^3} \frac{3\,dk}{3 - \cos k_1 - \cos k_2 - \cos k_3} = 1.516386059151978\ldots$ is Watson's triple integral. This improves on the classical Fröhlich–Simon–Spencer (1976) infrared upper bound $W_3 / 6 = 0.2527310099\ldots$ by $-0.022025$ (a $3.43\times$ reduction in distance to the Monte Carlo estimate $\beta_c = 0.221654626(5)$ of Ferrenberg–Xu–Landau 2018).

2. **Theorem 2 (Lower bound, random-timestamp GKS-2 + exact vertex discharging):**
   Let $t = \tanh\beta$, and define the certified finite-volume coefficients $c_4(t), c_6(t) > 0$ from the $2 \times 3 \times 3$ box $H_e \setminus \{e\}$ (18 vertices, 32 edges) and
   $$
   g(t) := \frac{5}{2}\,c_4(t) + \frac{28}{3}\,c_6(t), \qquad g_{\mathrm{str}}(t) := 3\,c_4(t) + \frac{32}{3}\,c_6(t).
   $$
   Then for every $\beta > 0$ satisfying $t\,e^{-g(t)}\,\mu_3 < 1$ (where $\mu_3$ is the connective constant of self-avoiding walks on $\mathbb{Z}^3$), the susceptibility $\chi(\beta)$ is finite and hence $\beta \le \beta_c(\mathbb{Z}^3)$.
   - **Primary certified lower bound** (combining our self-contained `arb`-certified $g(t)$ with the already-accepted `N7` rigorous connective-constant bound $\mu_3 \le 4.7114$ of MacDonald et al. 2000):
     $$
     \beta_c(\mathbb{Z}^3) \ge \frac{10841}{50000} = 0.216820.
     $$
     This beats `N7` ($0.2155275$) by $+0.0012925$ and Qiu (2026, `arXiv:2611.31872`, $0.2164203058$) by $+0.0003997$.
   - **With Pönitz–Tittmann (2000)** ($\mu_3 \le 4.7387$): $\beta_c(\mathbb{Z}^3) \ge \frac{431}{2000} = 0.21550$.
   - **Zero-external-table lower bound** (using only our own `verify.py`-certified 3,083-state $L_{\max}=10$ Collatz–Wielandt certificate $\mu_3 \le 4759839/1000000$ and the exact straight/turn weighting $(g_{\mathrm{str}}, g)$):
     $$
     \beta_c(\mathbb{Z}^3) \ge \frac{10727}{50000} = 0.214540,
     $$
     which beats the classical Pönitz–Tittmann (2000) Fisher bound $\operatorname{atanh}(1/4.7387) \approx 0.21425$ with zero external numerical tables.

Combining Theorems 1 and 2 gives the certified interval:
$$
\frac{10841}{50000} = 0.216820 \;\le\; \beta_c(\mathbb{Z}^3) \;\le\; 0.230706 = \frac{115353}{500000},
$$
of width $0.013886$ ($2.68\times$ narrower than `N7` + FSS 1976, width $0.0372035$).

---

## Proof of Theorem 1 (Upper Bound)

### Lemma 1.1 (Rotation-matrix modified Gaussian domination)

Let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^3$ with $L \ge 4$ even. The standard Boltzmann bond matrix is
$$
M_0 = \begin{pmatrix} e^\beta & e^{-\beta} \\ e^{-\beta} & e^\beta \end{pmatrix},
$$
which is real symmetric positive definite with eigenvalues $\lambda_0 = 2\cosh\beta > 0$ (eigenvector $e_0 = \frac{1}{\sqrt{2}}(1,1)^T$) and $\lambda_1 = 2\sinh\beta > 0$ (eigenvector $e_1 = \frac{1}{\sqrt{2}}(1,-1)^T$). Let $\gamma := \sqrt{\lambda_0 \lambda_1} = \sqrt{2\sinh(2\beta)}$.

For each $\phi \in \mathbb{R}$, define the $2\pi$-periodic matrix
$$
M(\phi) := M_0^{1/2}\,U R(\phi) U^T\,M_0^{1/2},
\qquad
U = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix},
\qquad
R(\phi) = \begin{pmatrix} \cos\phi & -\sin\phi \\ \sin\phi & \cos\phi \end{pmatrix}.
$$
In the spin basis $\{+1, -1\}$:
$$
M(\phi) = \begin{pmatrix}
e^\beta \cos\phi & e^{-\beta}\cos\phi + \gamma\sin\phi \\
e^{-\beta}\cos\phi - \gamma\sin\phi & e^\beta \cos\phi
\end{pmatrix}.
$$
Notice $M(\phi)^T = M(-\phi)$ and $M(0) = M_0$. Thus for any field $h : \Lambda_L \to \mathbb{R}$, the edge weight $M(h_y - h_x)(\sigma_x, \sigma_y)$ does not depend on the orientation of the edge $\{x, y\}$. Define
$$
Z_L(h) := \sum_{\sigma \in \{-1,+1\}^{\Lambda_L}} \prod_{\{x,y\} \in E(\Lambda_L)} M(h_y - h_x)(\sigma_x, \sigma_y).
$$

**Claim:** $Z_L(h) \le Z_L(0)$ for every $h : \Lambda_L \to \mathbb{R}$.

*Proof.* Since $M(\phi)$ is continuous and $2\pi$-periodic, $Z_L(h)$ is continuous on the compact torus $(\mathbb{R}/2\pi\mathbb{Z})^{\Lambda_L}$ and attains a global maximum $Z^* \ge Z_L(0) > 0$. Among all global maximizers, choose $h^*$ minimizing
$$
m(h) := \#\bigl\{\{x,y\} \in E(\Lambda_L) : h_y - h_x \not\equiv 0 \pmod{2\pi}\bigr\}.
$$
Suppose for contradiction that $m(h^*) > 0$. Choose an edge $e_0 = \{x_0, y_0\}$ with $h^*_{y_0} - h^*_{x_0} \not\equiv 0 \pmod{2\pi}$, and let $\Pi_1, \Pi_2$ be the pair of parallel reflection planes orthogonal to $e_0$ such that $\Pi_1$ bisects $e_0$ and $\Pi_2$ lies at distance $L/2$. These planes partition $\Lambda_L = \Lambda_- \sqcup \Lambda_+$ into two halves swapped by the reflection $\theta$, and partition $E(\Lambda_L) = E_- \sqcup E_+ \sqcup E_\Pi$, where $E_\Pi$ consists of the edges crossing $\Pi_1 \cup \Pi_2$ (so $e_0 \in E_\Pi$).

For every $e = \{x, \theta x\} \in E_\Pi$ with $x \in \Lambda_-$, set $\phi_e := h^*_{\theta x} - h^*_x$. Let $F_-(\sigma_-)$ and $F_+(\theta\sigma_-)$ be the products of bond weights over $E_-$ and $E_+$, respectively. Writing $T := \bigotimes_{e \in E_\Pi} M_0 \succ 0$ and $A := \bigotimes_{e \in E_\Pi} (U R(\phi_e) U^T)$ (where $T$ and $A$ act on the boundary spins of $\Lambda_-$ and trivially on interior spins), we have
$$
Z_L(h^*) = \bigl\langle T^{1/2} F_-,\; A\,T^{1/2} F_+ \bigr\rangle.
$$
Because $U R(\phi_e) U^T$ is orthogonal for every $\phi_e \in \mathbb{R}$, we have $\|A\|_{\mathrm{op}} = 1$. By Cauchy–Schwarz,
$$
Z_L(h^*) \le \|T^{1/2} F_-\|\,\|T^{1/2} F_+\| = Z_L(h^*_-, \theta h^*_-)^{1/2}\,Z_L(\theta h^*_+, h^*_+)^{1/2},
$$
where both factors are nonnegative since $T \succ 0$. In $(h^*_-, \theta h^*_-)$, every bond in $E_\Pi$ has field difference $h^*_x - h^*_x = 0$, every bond in $E_-$ has the same field difference as in $h^*$, and by $M(\phi)^T = M(-\phi)$ every reflected bond in $E_+$ has the reflected weight of its counterpart in $E_-$. Writing $m_\pm := \#\{e \in E_\pm : h^*_y - h^*_x \not\equiv 0\}$ and $m_\Pi := \#\{e \in E_\Pi : \phi_e \not\equiv 0\} \ge 1$, we have $m_- + m_+ + m_\Pi = m(h^*)$. Assuming without loss of generality that $m_- \le m_+$,
$$
m(h^*_-, \theta h^*_-) = 2 m_- \le m_- + m_+ = m(h^*) - m_\Pi < m(h^*).
$$
By minimality of $m(h^*)$, we have $Z_L(h^*_-, \theta h^*_-) < Z^*$, while $Z_L(\theta h^*_+, h^*_+) \le Z^*$. Hence $Z^* = Z_L(h^*) < Z^*$, a contradiction. Therefore $m(h^*) = 0$, so $Z_L(h) \le Z^* = Z_L(0)$. $\square$

### Lemma 1.2 (Sharp nearest-neighbor infrared bound)

Expand $\ln M(\phi)(\sigma, \sigma')$ around $\phi = 0$:
- For $\sigma = \sigma'$: $\ln M(\phi) = \beta + \ln\cos\phi = \beta - \frac{1}{2}\phi^2 + O(\phi^4)$.
- For $\sigma = -\sigma'$: $\ln M(\phi) = -\beta + \ln(\cos\phi + \gamma e^\beta \sigma \sin\phi) = -\beta + \gamma e^\beta \sigma\phi - \frac{1}{2}(1 + \gamma^2 e^{2\beta})\phi^2 + O(\phi^3)$.

Combining both cases with $\alpha := \frac{1}{2}\gamma e^\beta$, so that
$$
2\alpha^2 = \frac{1}{2}\gamma^2 e^{2\beta} = \sinh(2\beta)\,e^{2\beta} = \frac{e^{4\beta} - 1}{2},
$$
we obtain
$$
\ln M(\phi)(\sigma, \sigma') = \beta\sigma\sigma' + \alpha(\sigma - \sigma')\phi - \frac{1}{2}\!\left[1 + 2\alpha^2(1 - \sigma\sigma')\right]\phi^2 + O(\phi^3).
$$
For any nonzero momentum $k \in \Lambda_L^* \setminus \{0\}$, set $h(x) = \cos(k \cdot x)$ and $E(k) := \sum_{\mu=1}^3 (1 - \cos k_\mu) > 0$. By Lemma 1.1, $s \mapsto \ln Z_L(sh)$ is maximized at $s = 0$, so $\left.\frac{d^2}{ds^2}\ln Z_L(sh)\right|_{s=0} \le 0$. Using $\sum_{\{x,y\}} (\sigma_x - \sigma_y)(h_y - h_x) = -2 E(k)\sum_x h_x\sigma_x$, $\sum_{\{x,y\}} (h_y - h_x)^2 = 2 E(k)\sum_x h_x^2$, spin-flip symmetry $\langle \sum_x h_x \sigma_x \rangle = 0$, and lattice symmetry $\langle \sigma_x \sigma_y \rangle_{\Lambda_L, \beta} = u_L$ for every edge $\{x,y\}$, this yields
$$
4\alpha^2 E(k)^2 \left\langle \left(\sum_x h_x \sigma_x\right)^2 \right\rangle - \bigl[1 + 2\alpha^2(1 - u_L)\bigr] 2 E(k) \sum_x h_x^2 \le 0.
$$
Dividing by $4\alpha^2 E(k)\sum_x h_x^2 > 0$ and noting $\frac{\langle(\sum_x h_x \sigma_x)^2\rangle}{\sum_x h_x^2} = \hat{G}_L(k) := \sum_{x \in \Lambda_L} e^{-ik\cdot x}\langle \sigma_0 \sigma_x \rangle_{\Lambda_L, \beta}$ (valid for all $k \in \Lambda_L^* \setminus \{0\}$, including $2k \equiv 0$) gives
$$
\hat{G}_L(k) \le \frac{\frac{1}{2\alpha^2} + 1 - u_L}{E(k)} = \frac{\frac{2}{e^{4\beta} - 1} + 1 - u_L}{E(k)} = \frac{\coth(2\beta) - u_L}{E(k)}.
$$
*(Remark: as $\beta \to 0$, $\coth(2\beta) \sim \frac{1}{2\beta}$, recovering Fröhlich–Simon–Spencer 1976. In $d=1$ where $u = \tanh\beta$, $\coth(2\beta) - \tanh\beta = 1/\sinh(2\beta)$, matching the exact 1D propagator denominator.)*

### Completion of Proof of Theorem 1

Multiply the bound of Lemma 1.2 by $E(k)$ and average over all $k \in \Lambda_L^*$:
$$
3(1 - u_L) = \frac{1}{|\Lambda_L|}\sum_{k \neq 0} E(k)\hat{G}_L(k) \le \frac{|\Lambda_L| - 1}{|\Lambda_L|}\left(\frac{2}{e^{4\beta}-1} + 1 - u_L\right) < \frac{2}{e^{4\beta}-1} + 1 - u_L,
$$
which rearranges to
$$
1 - u_L \le \frac{1}{e^{4\beta} - 1}.
$$
Substituting this back into the sum rule $1 = \frac{1}{|\Lambda_L|}\sum_{k \in \Lambda_L^*} \hat{G}_L(k)$ gives
$$
1 - \frac{\hat{G}_L(0)}{|\Lambda_L|} = \frac{1}{|\Lambda_L|}\sum_{k \neq 0} \hat{G}_L(k) \le \left(\frac{2}{e^{4\beta}-1} + 1 - u_L\right) I_{3,L} \le \frac{3 I_{3,L}}{e^{4\beta} - 1},
$$
where $I_{3,L} := \frac{1}{|\Lambda_L|}\sum_{k \in \Lambda_L^* \setminus \{0\}} \frac{1}{E(k)} \to I_3 = W_3 / 3$ as $L \to \infty$ (the singularity $E(k)^{-1} \sim 2/|k|^2$ is integrable in $d=3$).

Now suppose $\beta > \frac{1}{4}\ln(1 + W_3)$. Then
$$
\liminf_{L \to \infty} \frac{\chi_L(\beta)}{|\Lambda_L|} = \liminf_{L \to \infty} \frac{\hat{G}_L(0)}{|\Lambda_L|} \ge 1 - \frac{W_3}{e^{4\beta} - 1} > 0.
$$
On the other hand, if $\beta < \beta_c(\mathbb{Z}^3)$, then by sharpness of the phase transition (Duminil-Copin–Tassion 2016) there is a finite set $S \ni 0$ with $\varphi_\beta(S) < 1$; for all $L$ larger than the diameter of $S$, the same finite-volume Lieb/Simon inequality embeds into $\Lambda_L$, giving the uniform bound $\chi_L(\beta) \le |S|/(1 - \varphi_\beta(S)) < \infty$ and hence $\chi_L(\beta)/|\Lambda_L| \to 0$, a contradiction. Therefore $\beta_c(\mathbb{Z}^3) \le \frac{1}{4}\ln(1 + W_3)$.

In `verify.py`, $W_3$ is certified at 160-bit precision in `python-flint` `arb` via two independent exact representations that overlap to $< 10^{-45}$:
- **Glasser–Zucker (1977):** $W_3 = \frac{\sqrt{6}}{32\pi^3}\Gamma\!\left(\tfrac{1}{24}\right)\Gamma\!\left(\tfrac{5}{24}\right)\Gamma\!\left(\tfrac{7}{24}\right)\Gamma\!\left(\tfrac{11}{24}\right)$,
- **Watson (1939):** $W_3 = 3\left(\frac{2 K(k_0^2)}{\pi}\right)^2\bigl(18 + 12\sqrt{2} - 10\sqrt{3} - 7\sqrt{6}\bigr)$ with $k_0 = (2-\sqrt{3})(\sqrt{3}-\sqrt{2})$ and $K(k_0^2)$ enclosed via the AGM interval iteration.

Outward-rounded `fmpz` ceiling yields $\beta_c(\mathbb{Z}^3) \le \frac{115353}{500000} = 0.230706$. $\square$

---

## Proof of Theorem 2 (Lower Bound)

### Lemma 2.1 (Shortest-path high-temperature bound)

Let $\Lambda \subset \mathbb{Z}^3$ be finite, $t = \tanh\beta \in (0, 1)$, and $z \in \Lambda \setminus \{0\}$. In the high-temperature expansion,
$$
\langle \sigma_0 \sigma_z \rangle_{\Lambda, \beta} = \frac{\sum_{A \subset E(\Lambda) : \partial A = \{0, z\}} t^{|A|}}{Z_\Lambda^{\mathrm{even}}(t)},
\qquad
Z_\Lambda^{\mathrm{even}}(t) := \sum_{B \subset E(\Lambda) : \partial B = \emptyset} t^{|B|},
$$
where $\partial A$ is the set of odd-degree vertices of $A$. Every $A$ with $\partial A = \{0, z\}$ contains a shortest path $\gamma$ from $0$ to $z$ inside $A$. Because $\gamma$ is shortest in $A$, it is a self-avoiding walk (SAW) and no chord $e \in C(\gamma)$ (an edge of $\mathbb{Z}^3$ between two vertices of $\gamma$ at path distance $\ge 2$) belongs to $A$. Setting $F(\gamma) := E_{\mathrm{ind}}(V(\gamma)) = \gamma \cup C(\gamma)$, the complement $A \setminus \gamma$ is an even subgraph of $\Lambda \setminus F(\gamma)$. Summing over all SAWs $\gamma : 0 \to z$ gives
$$
\langle \sigma_0 \sigma_z \rangle_{\Lambda, \beta} \le \sum_{\gamma : 0 \to z \text{ SAW}} t^{|\gamma|}\,\frac{Z_{\Lambda \setminus F(\gamma)}^{\mathrm{even}}(t)}{Z_\Lambda^{\mathrm{even}}(t)}.
$$

### Lemma 2.2 (Random-timestamp GKS-2 cycle bound)

Fix a finite set $F \subset E(\Lambda)$. For each edge $e = \{u, v\} \in F$ along axis $a$, let $H_e$ be the induced subgraph of $\mathbb{Z}^3$ on the $2 \times 3 \times 3$ box
$$
V(H_e) := \{p \in \mathbb{Z}^3 : p_a \in \{\min(u_a, v_a), \max(u_a, v_a)\},\; |p_b - u_b| \le 1 \text{ for } b \neq a\},
$$
having $18$ vertices and $32$ edges in $H_e \setminus \{e\}$. Take $\Lambda$ large enough to contain $\bigcup_{e \in F} H_e$. Let $\mathcal{C}_4$ be all unit 4-cycles in $\mathbb{Z}^3$, and $\mathcal{C}_6^{\mathrm{cube}}$ be all simple 6-cycles in $\mathbb{Z}^3$ whose vertex bounding box has side lengths $(1, 1, 1)$. Every $Q \in \mathcal{C}_4$ satisfies $Q \subset H_e$ for all $4$ of its edges, and every $C \in \mathcal{C}_6^{\mathrm{cube}}$ satisfies $C \subset H_e$ for all $6$ of its edges.

Assign i.i.d. timestamps $U_e \sim \mathrm{Uniform}[0, 1]$ to $e \in F$. With probability $1$ they define a total order $e_1 \prec \cdots \prec e_m$. Letting $G_j := (\Lambda \setminus F) \cup \{e_1, \dots, e_j\}$, we have the exact identity
$$
\frac{Z_{G_j}^{\mathrm{even}}(t)}{Z_{G_{j-1}}^{\mathrm{even}}(t)} = 1 + t\,\langle \sigma_{e_j} \rangle_{G_{j-1}}.
$$
Taking logarithms, telescoping, and taking the expectation over $U$ (substituting $s = 1 - u$) gives
$$
\ln\frac{Z_\Lambda^{\mathrm{even}}(t)}{Z_{\Lambda \setminus F}^{\mathrm{even}}(t)} = \sum_{e \in F} \int_0^1 \mathbb{E}\!\left[\ln\!\bigl(1 + t\,\langle \sigma_e \rangle_{G(u)}\bigr)\right] du,
$$
where $G(u)$ contains every edge of $E(\Lambda) \setminus F$ deterministically and every edge of $F \setminus \{e\}$ independently with probability $1 - u$ (omitting $e$). Setting $H_e(u) := H_e \cap G(u) \subset G(u)$, Griffiths' second inequality (Griffiths 1967; Kelly–Sherman 1968) implies
$$
0 \le \langle \sigma_e \rangle_{H_e(u)} \le \langle \sigma_e \rangle_{G(u)}
\qquad\text{and}\qquad
\langle \sigma_e \rangle_{H_e(u)} \le \langle \sigma_e \rangle_{H_e \setminus \{e\}} =: x_{\max}(t).
$$
By concavity of $x \mapsto \ln(1 + tx)$ on $[0, x_{\max}(t)]$, writing $\kappa(t) := \frac{\ln(1 + t x_{\max}(t))}{x_{\max}(t)}$,
$$
\ln\!\bigl(1 + t\,\langle \sigma_e \rangle_{H_e(u)}\bigr) \ge \kappa(t)\,\langle \sigma_e \rangle_{H_e(u)}.
$$
In the high-temperature expansion of $H_e(u)$, keeping only the distinct length-3 paths $\{Q \setminus \{e\} : Q \in \mathcal{C}_4,\, e \in Q\}$ and length-5 paths $\{C \setminus \{e\} : C \in \mathcal{C}_6^{\mathrm{cube}},\, e \in C\}$ in the numerator and bounding the denominator by $Z_{H_e(u)}^{\mathrm{even}}(t) \le Z_{H_e \setminus \{e\}}^{\mathrm{even}}(t)$ gives
$$
\langle \sigma_e \rangle_{H_e(u)} \ge \frac{t^3 \sum_{Q \in \mathcal{C}_4,\, e \in Q} \mathbf{1}_{Q \setminus \{e\} \subset H_e(u)} + t^5 \sum_{C \in \mathcal{C}_6^{\mathrm{cube}},\, e \in C} \mathbf{1}_{C \setminus \{e\} \subset H_e(u)}}{Z_{H_e \setminus \{e\}}^{\mathrm{even}}(t)}.
$$
For any cycle $C \in \mathcal{C}_4 \cup \mathcal{C}_6^{\mathrm{cube}}$ with $C \cap F \neq \emptyset$ and any $e \in C \cap F$,
$$
\int_0^1 \mathbb{P}\!\bigl(C \setminus \{e\} \subset H_e(u)\bigr)\,du = \int_0^1 (1 - u)^{|C \cap F| - 1}\,du = \frac{1}{|C \cap F|}.
$$
Summing over all $e \in C \cap F$ yields exactly $1$ per cycle! Defining
$$
c_4(t) := \frac{\kappa(t)\,t^3}{Z_{H_e \setminus \{e\}}^{\mathrm{even}}(t)},
\qquad
c_6(t) := \frac{\kappa(t)\,t^5}{Z_{H_e \setminus \{e\}}^{\mathrm{even}}(t)},
$$
we conclude
$$
\ln\frac{Z_\Lambda^{\mathrm{even}}(t)}{Z_{\Lambda \setminus F}^{\mathrm{even}}(t)} \ge c_4(t)\,N_4(F) + c_6(t)\,N_6^{\mathrm{cube}}(F),
$$
where $N_4(F) := \#\{Q \in \mathcal{C}_4 : Q \cap F \neq \emptyset\}$ and $N_6^{\mathrm{cube}}(F) := \#\{C \in \mathcal{C}_6^{\mathrm{cube}} : C \cap F \neq \emptyset\}$. $\square$

### Lemma 2.3 (Exact vertex-charging lower bounds on $N_4(F)$ and $N_6^{\mathrm{cube}}(F)$)

Let $S = V(\gamma)$ be the $n + 1$ vertices of any SAW $\gamma$ of length $n \ge 1$, and $F = E_{\mathrm{ind}}(S)$.

1. **$\alpha = \frac{3}{8}$ plaquette discharging for $N_4(F)$:** For each $Q \in \mathcal{C}_4$ hitting $F$ (so $|Q \cap S| \in \{2, 3, 4\}$), distribute total charge $1$ among $Q \cap S$ as follows:
   - $|Q \cap S| = 4$: $\frac{1}{4}$ to each of the $4$ vertices.
   - $|Q \cap S| = 3$: $1 - 2\alpha = \frac{1}{4}$ to the middle vertex (degree $2$ in $Q \cap F$) and $\alpha = \frac{3}{8}$ to each of the $2$ end vertices (degree $1$ in $Q \cap F$).
   - $|Q \cap S| = 2$ (adjacent): $\frac{1}{2}$ to each of the $2$ vertices.

   For any vertex $v \in S$ and any square $Q = (v, a, c, b)$ containing $v$, if both $a, b \in S$ then $Q$ contributes $\frac{1}{4}$ regardless of $c$; if exactly one of $a, b$ lies in $S$ then $Q$ contributes $\min(\frac{3}{8}, \frac{1}{2}) = \frac{3}{8}$ regardless of $c$. Exhaustive verification over all $2^6 = 64$ neighbor masks in exact `Fraction` arithmetic confirms:
   - $d_F(v) \ge 1 \implies \mathrm{ch}_4(v) \ge \frac{3}{2}$,
   - $d_F(v) \ge 2 \implies \mathrm{ch}_4(v) \ge \frac{5}{2}$,
   - $d_F(v) \ge 3$ or straight interior vertex ($v$ has opposite neighbors in $S$) $\implies \mathrm{ch}_4(v) \ge 3$.

   Summing over all $n + 1$ vertices (2 endpoints with $d_F \ge 1$ and $n - 1$ interior vertices with $d_F \ge 2$) gives
   $$
   N_4(F) \ge \frac{5}{2}(n - 1) + 3 = \frac{5}{2} n + \frac{1}{2} > \frac{5}{2} n,
   $$
   and more sharply $N_4(F) \ge 3\,\#\{\text{straight interior vertices}\} + \frac{5}{2}\,\#\{\text{turn interior vertices}\} + 3$.

2. **Uniform $\frac{1}{|C \cap S|} \ge \frac{1}{6}$ charging for $N_6^{\mathrm{cube}}(F)$:** Assign charge $\frac{1}{|C \cap S|} \ge \frac{1}{6}$ to each $v \in C \cap S$ for every $C \in \mathcal{C}_6^{\mathrm{cube}}$ hitting $F$. Direct enumeration verified in `verify.py` shows:
   - Every edge $e$ lies in $32$ cycles of $\mathcal{C}_6^{\mathrm{cube}}$ (8 in each of the 4 unit cubes sharing $e$), so any $v$ with $d_F(v) \ge 1$ has $\mathrm{ch}_6(v) \ge \frac{32}{6} = \frac{16}{3}$.
   - Any orthogonal pair $\{e_1, e_2\}$ at $v$ satisfies $|\mathcal{C}_6^{\mathrm{cube}}(e_1) \cup \mathcal{C}_6^{\mathrm{cube}}(e_2)| = 56$, giving $\mathrm{ch}_6(v) \ge \frac{56}{6} = \frac{28}{3}$.
   - Any opposite pair $\{e_1, -e_1\}$ at $v$ satisfies $|\mathcal{C}_6^{\mathrm{cube}}(e_1) \cup \mathcal{C}_6^{\mathrm{cube}}(-e_1)| = 64$, giving $\mathrm{ch}_6(v) \ge \frac{64}{6} = \frac{32}{3}$.

   Hence $N_6^{\mathrm{cube}}(F) \ge \frac{28}{3}(n - 1) + \frac{32}{3} = \frac{28}{3} n + \frac{4}{3} > \frac{28}{3} n$, and more sharply $N_6^{\mathrm{cube}}(F) \ge \frac{32}{3}\,\#\{\text{straight interior}\} + \frac{28}{3}\,\#\{\text{turn interior}\} + \frac{32}{3}$. $\square$

### Completion of Proof of Theorem 2

Combining Lemmas 2.1–2.3 and summing over $z \in \Lambda$ yields, uniformly in $\Lambda$,
$$
\chi_\Lambda(\beta) = \sum_{z \in \Lambda} \langle \sigma_0 \sigma_z \rangle_{\Lambda, \beta} \le \sum_{n=0}^{\infty} c_n\,\bigl(t\,e^{-g(t)}\bigr)^n,
\qquad g(t) := \frac{5}{2} c_4(t) + \frac{28}{3} c_6(t),
$$
where $c_n$ counts $n$-step SAWs on $\mathbb{Z}^3$ starting at $0$. Since $\lim_{n\to\infty} c_n^{1/n} = \mu_3$, whenever $t\,e^{-g(t)}\,\mu_3 < 1$ we obtain $\chi(\beta) < \infty$ (and by GKS-2 monotonicity of $\chi(\beta)$, $\chi(\beta') \le \chi(\beta) < \infty$ for all $\beta' \le \beta$), so $\beta \le \beta_c(\mathbb{Z}^3)$.

In `verify.py`, $Z_{H_e \setminus \{e\}}^{\mathrm{even}}(t)$ and $x_{\max}(t)$ are computed exactly by a $2^9 = 512$-state layer transfer matrix in 160-bit outward-rounded `flint.arb` interval arithmetic:
- At $\beta_{\mathrm{lo}} = \frac{10841}{50000} = 0.216820$: $t\,e^{-g(t)} \cdot \frac{47114}{10000} \in [0.999982141585, 0.999982141587] < 1$. Using the accepted `N7` bound $\mu_3 \le 4.7114$ (MacDonald et al. 2000), $\beta_c(\mathbb{Z}^3) \ge \frac{10841}{50000}$.
- For the zero-external-table bound, `verify.py` constructs the exact 3,083-state Pönitz–Tittmann (2000) automaton forbidding all cycles of length $\le 10$ (modded by $O_h$), verifies an exact big-integer Collatz–Wielandt inequality $A_w v \le \rho_{\mathrm{CW}}\,v$ with outward-rounded `fmpz`-ceiling weights for $(e^{-g_{\mathrm{str}}}, e^{-g})$ at $\beta = \frac{10727}{50000} = 0.214540$, yielding $\rho_{\mathrm{CW}} \le \frac{473243}{100000} \le \lfloor 1/t \rfloor_{10^{-6}}$. Since for every $n \ge 1$, $\sum_{|\gamma|=n} t^n e^{-g(\gamma)} \le 6 t^n (e_{s_0}^T A_w^{n-1} \mathbf{1}) \le 6 t^n \frac{v_{s_0}}{\min_u v_u} \rho_{\mathrm{CW}}^{n-1}$, this proves $\beta_c(\mathbb{Z}^3) \ge \frac{10727}{50000}$ with zero external numerical tables. $\square$

---

## Comparison Table

| Source | Lower bound | Upper bound | Width | Distance to MC (`0.221654626(5)`) |
|---|---|---|---|---|
| Classical: `N7` (MacDonald et al. 2000) + FSS (1976) | `0.2155275` | `0.2527310` | `0.0372035` | `[-0.006127, +0.031076]` |
| Pönitz–Tittmann (2000) Fisher bound | `0.21425` | — | — | `[-0.00741, —]` |
| Qiu (2026), `arXiv:2611.31872` | `0.2164203` | `0.2293910` | `0.0129707` | `[-0.005234, +0.007736]` |
| **This work (primary, with `N7` $\mu_3 \le 4.7114$)** | **`0.216820`** | **`0.230706`** | **`0.013886`** | **`[-0.004835, +0.009051]`** |
| This work (with PT-2000 $\mu_3 \le 4.7387$) | `0.21550` | `0.230706` | `0.015206` | `[-0.00615, +0.009051]` |
| This work (zero external tables, $L_{\max}=10$) | `0.214540` | `0.230706` | `0.016166` | `[-0.007115, +0.009051]` |

---

## References

1. M. E. Fisher, *Critical temperatures of anisotropic Ising lattices. II. General upper bounds*, *Phys. Rev.* **162**, 480–485 (1967), [`doi:10.1103/PhysRev.162.480`](https://doi.org/10.1103/PhysRev.162.480).
2. J. Fröhlich, B. Simon, and T. Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, *Commun. Math. Phys.* **50**, 79–95 (1976), [`doi:10.1007/BF01608557`](https://doi.org/10.1007/BF01608557).
3. R. B. Griffiths, *Correlations in Ising ferromagnets. I*, *J. Math. Phys.* **8**, 478–483 (1967), [`doi:10.1063/1.1705219`](https://doi.org/10.1063/1.1705219).
4. D. G. Kelly and S. Sherman, *General Griffiths' inequalities on correlations in Ising ferromagnets*, *J. Math. Phys.* **9**, 466–484 (1968), [`doi:10.1063/1.1664600`](https://doi.org/10.1063/1.1664600).
5. G. N. Watson, *Three triple integrals*, *Quart. J. Math.* **os-10**, 266–276 (1939), [`doi:10.1093/qmath/os-10.1.266`](https://doi.org/10.1093/qmath/os-10.1.266).
6. M. L. Glasser and I. J. Zucker, *Extended Watson integrals for the cubic lattices*, *Proc. Natl. Acad. Sci. USA* **74**, 1800–1801 (1977), [`doi:10.1073/pnas.74.5.1800`](https://doi.org/10.1073/pnas.74.5.1800).
7. D. MacDonald, S. Joseph, D. L. Hunter, L. L. Moseley, N. Jan, and A. J. Guttmann, *Self-avoiding walks on the simple cubic lattice*, *J. Phys. A: Math. Gen.* **33**, 5973–5983 (2000), [`doi:10.1088/0305-4470/33/34/303`](https://doi.org/10.1088/0305-4470/33/34/303).
8. A. Pönitz and P. Tittmann, *Improved upper bounds for self-avoiding walks in $\mathbb{Z}^d$*, *Electron. J. Combin.* **7**, R21 (2000), [`doi:10.37236/1499`](https://doi.org/10.37236/1499).
9. H. Duminil-Copin and V. Tassion, *A new proof of the sharpness of the phase transition for Bernoulli percolation and the Ising model*, *Commun. Math. Phys.* **343**, 725–745 (2016), [`doi:10.1007/s00220-015-2480-z`](https://doi.org/10.1007/s00220-015-2480-z), [`arXiv:1502.03050`](https://arxiv.org/abs/1502.03050).
10. A. M. Ferrenberg, J. Xu, and D. P. Landau, *Pushing the limits of Monte Carlo simulations for the three-dimensional Ising model*, *Phys. Rev. E* **97**, 043301 (2018), [`doi:10.1103/PhysRevE.97.043301`](https://doi.org/10.1103/PhysRevE.97.043301).
11. Z. Qiu, *Upper and lower bounds for the critical point of the three-dimensional Ising model*, [`arXiv:2611.31872`](https://arxiv.org/abs/2611.31872) (2026).
