# PC-1877 Proof, Forensic Audit, and Fixed Production Analysis

## 1. Problem Context

**PC-1877** (*Systematic finite-dimensional corrections to exact infinite-dimensional hard-sphere liquid dynamics*) asks for calculable finite-dimensional corrections to the exact $d \to \infty$ dynamical mean-field theory (DMFT) equations for equilibrium supercooled hard-sphere liquids, whose mean-field dynamical arrest lies at the rescaled packing fraction $\widehat{\varphi}_{\mathrm{d}} = 2^d \varphi_{\mathrm{d}} / d \simeq 4.807$ ([Maimbourg, Kurchan, and Zamponi 2016](https://arxiv.org/abs/1507.03421); [Manacorda, Schehr, and Zamponi 2020](https://arxiv.org/abs/2002.09216); [Charbonneau et al. 2017](https://arxiv.org/abs/1605.03008)).

This repository provides a **partial result**: a complete forensic code-and-data audit of all 4 original production shards (512 replicas, $d = 3\text{–}6$), discovery and exact-seed proof of a severe quench-aging preparation artifact (plus a misplaced $d=6$ density grid), a differentially verified fixed Monte Carlo solver (`data/solve_fixed.cpp.gz`), a new **two-window stationarity-audited, overlap-free** dataset of 148 hard-sphere trajectories across $d = 3\text{–}6$ (`data/fixed_equilibrated_prod.json.gz`, filename retained from initial archive), and an exact-seed **continuation audit** (`data/continuation_audit.json.gz`, 10 replicas, 240,000–260,000 further sweeps) confirming crystallization at the two densest points ($d=3, \widehat{\varphi}=1.500$ and $d=4, \widehat{\varphi}=1.580$) and directly measuring $\tau_{q=0.5}$ and $\tau_{q=1/e}$ on the slow supercooled points. It does **not** derive an analytic $1/d$ loop expansion for the memory kernel or determine asymptotic $t \to \infty$ arrest densities.

> **Revision-1 / Revision-2 status summary (addressing review on issue #7340):**
> - The global label "equilibrated" is **withdrawn** for the densest points. Of the **37 state points (148 replicas)**: **25** (100 replicas) are relaxed liquids with $\tau_{q=0.5} \le 13{,}366$ measured directly inside each window and $\mathrm{eq}/\tau_{q=0.5} \in [3.67, 27.55]$; **8** (32 replicas) are slow non-crystallizing supercooled points with $q(13{,}366) \in [0.546, 0.770]$ (continuation relaxation times reported explicitly below); and **4** (16 replicas: $d=3, \widehat{\varphi}=1.500$ and $d=4, \widehat{\varphi}=1.580$, each at both $N=192, 384$) are **relabeled metastable / crystallizing** and **excluded** from all fits, the cross-dimensional speedup ratio (previous $7.96\times$ withdrawn), and the matched-pressure comparison.
> - The stored production window length is corrected from $20{,}000$ to **$13{,}366$ sweeps per window** ($26{,}732$ total across $W_1 + W_2$).
> - **Revision 2 ($d=3$ withdrawal):** The standalone $d=3$ MCT arrest fit ($\widehat{\varphi}_{\mathrm{d}} = 1.615$ / $\varphi \approx 0.606$ at $\gamma=2.2$, $1.640$ / $\varphi \approx 0.615$ free $\gamma=2.40$) is **withdrawn**, compared explicitly against Table 1 of [Charbonneau et al. 2011 (`arXiv:1107.4666`)](https://arxiv.org/abs/1107.4666) ($\varphi_{\mathrm{d}} = 0.571$, or $\widehat{\varphi}_{\mathrm{d}} = 1.523$; Table 2: $2^3\varphi_{\mathrm{d}} = 4.57(6)$, rescaled $1.523(20)$), where it overshoots by $+0.092$ to $+0.117$ in $\widehat{\varphi}$ ($+0.035$ to $+0.044$ in $\varphi$). No new simulations were run.
> - **Revision 1 ($d=4$ withdrawal):** The standalone $d=4$ MCT fit ($\widehat{\varphi}_{\mathrm{d}} = 1.71$ at $\gamma=2.2$, $1.85$ free) is **withdrawn**, compared explicitly against all four $d=4$ values in Table II of [Charbonneau et al. 2022 (`arXiv:2111.13749`)](https://arxiv.org/abs/2111.13749), and explained. The $d=6$ benchmark $1.838$ ($1.8379(11)$) is correctly attributed to [Charbonneau et al. 2014 (`PNAS 111, 15025`)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4210276/), while Charbonneau et al. 2022's own value is $1.829(5)$.

---

## 2. Exact Source-Code Audit (`data/solve.cpp.gz`)

Every routine of the archived solver `solve.cpp` (byte-identical across the shared family `PC-1877`, `PC-3240`, `PC-3570`, `PC-1342`, `PC-9742`, and `PC-11089`) was audited line by line:

1. **Hypersphere volume and periodic box (`Box::set`, lines 47–52):**
   Uses $V_d(r/2) = (r/2)^d \pi^{d/2}/\Gamma(d/2+1)$ and $L = (N V_d/\varphi)^{1/d}$. Verified exact for $d = 3,4,5,6$. Across all original $(d, N, \varphi)$ states, the minimum half-box length is $L/2 = 1.2028 > 1.2 = \sigma + 0.2$ (at $d=6, N=512, \varphi=0.213281$), so no particle can overlap its own periodic image and the neighbor cutoff never wraps.
2. **Minimum-image distance (`Box::dist`, lines 53–58):**
   For `PC-1877`, `shear == 0` identically, so `dist()` reduces to the exact cubic-torus minimum image. For the sibling sheared soft-sphere branch (`pc==11089`, `shear != 0`), coordinates are consistently stored in the tilted basis $\mathbf{x}_{\mathrm{lab}} = (x_0 + \gamma x_1, x_1, \dots)$ (matching the remap `v[0] += v[1]` when `shear -= 1` and updates `dx[0] -= shear * dx[1]`). However, wrapping `r[1]` and then `r[0]` neglects neighboring $n_1 = \pm 1$ oblique lattice images in the box corners: at $L = 4.0, \gamma = 0.5$, `dist((0,0,0), (1.0, 1.96, 0))` returns `2.786037` vs exact lattice minimum `2.040098`. Because the discrepancy only occurs for $r \ge L/2$, it is harmless for `pc==11089` in $d = 3, N \ge 192$ ($L/2 > 2.75 \gg 1.2$).
3. **Hard-core MC kernel (`Box::mc`, lines 92–104):**
   Uniform proposals on $[-\Delta/2, \Delta/2]^d$ (fixed $\Delta = 0.12/d$ during dynamics) with hard-core rejection and unwrapped positions satisfy exact detailed balance; the unused `swaps=true` branch exchanges diameters symmetrically without changing the multiset of sizes (no Jacobian needed). Verified numerically below.
4. **Fourth-order axial Fourier diagnostic (`s4`, lines 268–271):**
   Computes the axial average of $N^{-1}\left|\sum_i (\Delta r_i^2 - \langle \Delta r^2\rangle) e^{i q_\alpha x_{i,\alpha}(0)}\right|^2$ for $q_\alpha = 2\pi k/L$, $k = 1..4$. Note this is an unnormalized squared-displacement structure factor (dimensions $\text{length}^4$), not normalized by the overlap susceptibility $\chi_4$.
5. **Critical protocol defect #1 — Quench-aging preparation (`prep`, lines 164–168):**
   `b.set(phi+0.002); b.descend(24000); b.set(phi); b.eval();` compresses a random cloud to $\varphi + 0.002$, performs harmonic soft-core descent, decompresses by only $\Delta\varphi = 0.002$ (radial gap $\Delta r/r \approx 0.002/(d\varphi) \sim 10^{-3}$), and applies only $5000$ short fixed-step MC sweeps (`h = 0.0002, 0.001, 0.005, 0.02, 0.04`). For dense states in $d = 4, 5, 6$, this leaves the system jammed/over-compressed at $2\times\text{–}3.3\times$ the equilibrium contact pressure. Subsequent dynamics at $t \in [1, 58352]$ then undergo an irreversible **quench-relaxation avalanche** (superdiffusive MSD slope $b = 1.4\text{–}2.5$, $4\times\text{–}21\times$ jump in acceptance rate, non-monotonic effective $D(t)/D_0$) that mimics cage escape in raw MSD curves.
6. **Critical protocol defect #2 — Misplaced $d=6$ density grid (line 154):**
   `hat = 1.12 + 0.28*(d-3) + 0.045*((idx/2)%8)` places $d = 6$ at $\widehat{\varphi} \in [1.960, 2.275]$ ($\varphi \in [0.18375, 0.21328]$), lying **entirely above** the literature dynamical crossover estimates in Table II of [Charbonneau et al. 2022 (`arXiv:2111.13749`)](https://arxiv.org/abs/2111.13749): $\widehat{\varphi}_{\mathrm{d}}(d=6) = 1.829(5)$ (Charbonneau et al. 2022), $1.8379(11)$ ([Charbonneau et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4210276/)), and $1.83(5)$ ([Charbonneau et al. 2011](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.107.185702)), and extending past $\varphi_{\mathrm{MRJ}}(d=6) \approx 0.20$ ([Skoge et al. 2006](https://arxiv.org/abs/cond-mat/0608362)). Consequently $122/128$ replicas fail `prep()` ($0/112$ prepare for $\widehat{\varphi} \ge 2.005$), and the 6 survivors are completely frozen.

---

## 3. Original 4-Shard Audit Summary

All 4 original shards (`data/original_results_shard{0..3}.json.gz`) are complete (128/128 targets each, 512 total replicas), free of `NaN`/`Inf`, pass all bounds ($0 \le \mathrm{acc}, q \le 1$, $\mathrm{MSD} \ge 0$, $s_4 \ge 0$), and satisfy Cauchy–Schwarz ($\langle \Delta r^4 \rangle \ge \langle \Delta r^2 \rangle^2$) with zero violations:

| Shard | $d$ | $N$ | $\widehat{\varphi}$ range | $\varphi$ range | Prepared | Key pathology |
|---|---:|---|---|---|---:|---|
| 0 | 3 | 192, 384 | 1.120–1.435 | 0.4200–0.5381 | 128/128 | Below $\widehat{\varphi}_{\mathrm{d}}$; $+10\%$ upward `acc` drift at $\widehat{\varphi}=1.435$ |
| 1 | 4 | 192, 384 | 1.400–1.715 | 0.3500–0.4288 | 124/128 | Mean `acc` jumps $8.32\times$ ($N=192$, mean of replica ratios $15.9\times$) / $8.55\times$ ($N=384$) at $\widehat{\varphi}=1.625$; trapped at $\ge 1.670$ |
| 2 | 5 | 192, 384 | 1.680–1.995 | 0.2625–0.3117 | 62/128 | $0/64$ prepare at $\widehat{\varphi}\ge 1.860$; mean `acc` jumps $10.46\times\text{–}21.7\times$ at $1.680, 1.725$ |
| 3 | 6 | 512, 1024 | 1.960–2.275 | 0.1838–0.2133 | 6/128 | $0/112$ prepare at $\widehat{\varphi}\ge 2.005$; 6 survivors frozen ($\mathrm{acc}\le 0.0012$, $\mathrm{MSD}<10^{-4}$) |

### Exact-Seed Replay Proof of Crunch Aging (`data/orig_replay_audit.json.gz`)

Replaying exact `solve.cpp` seeds and tracking the extrapolated contact compressibility factor $Z = 1 + 2^{d-1}\varphi\, g(1^+)$ (using linear extrapolation of shells $[1.000, 1.015)$ and $[1.015, 1.030)$) directly proves the quench-aging mechanism (with $0$ overlaps at both start and end, and $q_6 = 0$ in 3D, ruling out crystallization):

| $d$ | $N$ | $\widehat{\varphi}$ | $\varphi$ | $Z_{\mathrm{start}}$ | $Z(t=58352)$ | $Z_{\mathrm{start}}/Z_{\mathrm{end}}$ | $\mathrm{acc}(1 \to 58352)$ | $S_{\max}/N$ (end) |
|---:|---:|---:|---:|---:|---:|---:|---|---:|
| 3 | 384 | 1.435 | 0.53812 | 20.1 | 16.7 | $1.20\times$ | $0.594 \to 0.631$ | 0.000 |
| 4 | 192 | 1.580 | 0.39500 | 62.5 | 26.5 | **$2.36\times$** | $0.172 \to 0.507$ | 0.058 |
| 4 | 192 | 1.625 | 0.40625 | 67.4 | 30.4 | **$2.22\times$** | $0.156 \to 0.442$ | 0.111 |
| 4 | 192 | 1.670 | 0.41750 | 104.7 | 102.4 | $1.02\times$ | $0.010 \to 0.008$ | 0.049 |
| 5 | 192 | 1.680 | 0.26250 | 88.1 | 26.7 | **$3.30\times$** | $0.047 \to 0.445$ | 0.062 |
| 5 | 192 | 1.725 | 0.26953 | 98.4 | 32.8 | **$3.00\times$** | $0.010 \to 0.395$ | 0.063 |
| 5 | 192 | 1.770 | 0.27656 | 106.2 | 102.8 | $1.03\times$ | $0.005 \to 0.006$ | 0.043 |
| 6 | 512 | 1.960 | 0.18375 | 115.9 | 115.7 ($t=10849$) | $1.00\times$ | $0.004 \to 0.001$ | 0.018 |

Note on $S_{\max}/N$: in a disordered fluid of $N$ particles, $S(\mathbf{k}) \sim \mathrm{Exp}(S(k^*))$, so the extreme value over $M \sim 10^3$ low-$|\mathbf{m}|$ modes scales as $S(k^*)\ln M / N \sim 0.05\text{–}0.12$ at $N = 192$, **not** an $O(1)$ crystalline Bragg peak. Separate control checks at dilute density ($\varphi = 0.197$ in $d = 4$) confirm $S_{\max} \approx 8.05$ purely from Gumbel statistics; smooth pair correlations $g(r)$ without $\sqrt{2}$ Bragg spikes and $q_6 = 0$ in 3D confirm the aging avalanche is amorphous un-jamming, not crystallization.

---

## 4. Differential Verification of `data/solve_fixed.cpp.gz` (`data/verification_checks.json.gz`)

1. **Exact neighbor-list vs brute-force MC parity (80 sweeps, identical RNG seeds):**
   `acc_fast == acc_orig`, `max_dx == 0`, and `ov == 0` in all four dimensions ($d = 3$: 2926, $d = 4$: 2561, $d = 5$: 2607, $d = 6$: 3237 accepted moves).
2. **Exact low-density virial EOS check ($Z_{\mathrm{vir3}} = 1 + B_2\rho + B_3\rho^2$, with $B_2/V_1 = 2^{d-1}$ and exact $B_3/B_2^2 = 2\,I_{3/4}((d+1)/2, 1/2)$):**
   - $d=3$ ($\varphi=0.06$, $B_3/B_2^2 = 5/8 = 0.625$): $Z_{\mathrm{vir3}} = 1.2760$, $Z_{\mathrm{MC}} = 1.2795 \pm 0.0165$ ($+0.21\sigma$).
   - $d=4$ ($\varphi=0.04$, $B_3/B_2^2 = 0.506340$): $Z_{\mathrm{vir3}} = 1.3718$, $Z_{\mathrm{MC}} = 1.3680 \pm 0.0156$ ($-0.24\sigma$).
   - $d=5$ ($\varphi=0.025$, $B_3/B_2^2 = 53/128 = 0.4140625$): $Z_{\mathrm{vir3}} = 1.4663$, $Z_{\mathrm{MC}} = 1.4728 \pm 0.0141$ ($+0.46\sigma$).
   - $d=6$ ($\varphi=0.015$, $B_3/B_2^2 = 0.340941$): $Z_{\mathrm{vir3}} = 1.5586$, $Z_{\mathrm{MC}} = 1.5438 \pm 0.0139$ ($-1.06\sigma$).
3. **Symmetric diameter-swap detailed balance ($N=4$, $a=\{0.8,0.8,1.2,1.2\}$, $1.2\times 10^5$ sweeps):**
   $P(a_0 = 1.2) = 0.5018$ ($d=3$) and $0.5034$ ($d=4$) vs exact $0.500$, with $0$ overlaps.
4. **Lees–Edwards `dist()` audit ($L=4.0, \gamma=0.5$):**
   `periodic_y_dist = 0`, interior point `inside_halfL_orig = 1.0 == exact`, corner point `corner_orig = 2.786037` vs `corner_exact = 2.040098` (both $> L/2 = 2.0$).

---

## 5. Fixed Stationarity-Audited Dataset (`data/fixed_equilibrated_prod.json.gz`) & Continuation Audit (`data/continuation_audit.json.gz`)

To reduce quench aging while preserving the exact `solve.cpp` MC clock ($\Delta = 0.12/d$, so free-particle diffusivity obeys $2 d D_0 = d\Delta^2/12 = 0.0012/d$), `solve_fixed.cpp` runs adaptive-extension equilibration (20,000–120,000 sweeps until $|\Delta\mathrm{acc}| < 0.015$ and $|\Delta Z|/Z < 0.08$) followed by **two consecutive equal production windows** $W_1, W_2$.

- **Window-length correction:** `solve_fixed.cpp` declares an unused `t_prod = 20000` variable and calls `make_lags(20000)` (`t = 1 + int(1.55 * t)` while `t <= 20000`), which generates 21 logarithmic lags ending at **`t = 13,366` sweeps** (next lag `20,718 > 20,000`). Every stored window $W_1, W_2$ across all 148 replicas therefore spans **$13{,}366$ sweeps** (**$26{,}732$ sweeps total** across $W_1 + W_2$), not $20{,}000$ / $40{,}000$. Both `data/solve_fixed.cpp.gz` and `data/fixed_equilibrated_prod.json.gz` are preserved unmodified to maintain archival SHA-256 provenance; `verify.py` now enforces `W[-1][0] == 13366`.
- **Note on archived source comment:** `data/solve_fixed.cpp.gz` line 11 contains the comment `hat_phi_d(d=6) ~ 1.838`; as corrected below, $1.8379(11)$ is from Charbonneau et al. (2014) whereas Charbonneau et al. (2022)'s own value is $1.829(5)$.
- **148/148 replicas prepared**, **0 overlaps**, **37/37 state points pass two-window stationarity** ($\max|\Delta\mathrm{acc}| = 0.0129$, $\max|\Delta Z|/Z = 0.061$, $\max|\Delta\mathrm{MSD}|/\mathrm{MSD} = 0.145$).
- **Short-window crystallinity check** (insufficient on its own for metastable high densities, see continuation audit below): within the initial $\mathrm{eq} + 26{,}732$ sweeps, 3D $q_6 \le 0.078$ everywhere ($q_6 \le 0.047$ at $N=384$) and high-$d$ $S_{\max}/N$ matches disordered-liquid Gumbel statistics. (At $d=4, N=384$, the original cutoff $|\mathbf{m}|^2 \le 20$ ends near $k \approx 6.3\text{–}6.75$, slightly below $k^* \approx 7$; our continuation audit adds an extended cutoff $|\mathbf{m}|^2 \le 36$, `maxm=4`, 2400 samples for $d=4, N=384$.)
- **3D Carnahan–Starling EOS check ($N=384$):** $Z_{\mathrm{MC}}$ matches $Z_{\mathrm{CS}} = (1+\varphi+\varphi^2-\varphi^3)/(1-\varphi)^3$ within $0.9\text{–}4.2\%$ across all five densities (e.g., $\varphi=0.4200$: $7.73\pm 0.13$ vs $7.80$; $\varphi=0.4706$: $10.60\pm 0.12$ vs $10.70$; $\varphi=0.5381$: $16.62\pm 0.10$ vs $16.97$; $\varphi=0.5625$: $20.51\pm 0.11$ vs $20.30$).
- **Finite-size comparison ($N=192$ vs $384$ for $d=3,4,5$; $N=256$ vs $512$ for $d=6$):** across all 17 matched pairs, $\max|\Delta Z|/\sigma = 3.54$ and $\max|\Delta D_{\mathrm{eff}}|/\sigma = 2.37$.

### Exact-Seed Continuation Audit (`data/continuation_audit.json.gz`)

Reproducing `solve_fixed.cpp` bit-for-bit ($\max|\Delta| = 0.0$ across `W1_acc`, `W2_acc`, `W1_Z`, `W2_Z`, `sk_over_N`, and `q6` for all 10 replicas) and continuing from the end of $W_2$ for $240{,}000\text{–}260{,}000$ further sweeps with zero overlaps throughout yields:

| $d$ | $N$ | $\widehat{\varphi}$ | rep | $\mathrm{eq}$ | cont. | $Z_{W_2} \to Z_{\mathrm{end}}$ (min) | $q_6$: $W_2 \to \mathrm{end}$ (max) | $S_{\max}/N$: $W_2 \to \mathrm{end}$ (max) | $\tau_{q=0.5}$ (meas) | $\mathrm{eq}/\tau_{q=0.5}$ | $\tau_{q=1/e}$ (meas) | Verdict |
|---:|---:|---:|---:|---:|---:|---|---|---|---:|---:|---:|---|
| 3 | 384 | 1.435 | 0 | 50,000 | 260,000 | $16.07 \to 15.26$ (14.96) | $0.000 \to 0.003$ (0.008) | $0.001 \to 0.000$ (0.001) | 8,066 | **6.20** | 12,471 | Relaxed, steady |
| 3 | 384 | **1.500** | 0 | 40,000 | 240,000 | $20.58 \to 14.53$ (13.15) | $0.044 \to \mathbf{0.760}$ (**0.818**) | $0.000 \to 0.001$ (0.001) | 35,186 | 1.14 | 51,646 | **Crystallized — withdrawn** |
| 4 | 384 | 1.535 | 0 | 60,000 | 260,000 | $20.93 \to 22.31$ (19.22) | — | $0.078^* \to 0.037^*$ ($0.087^*$) | 38,467 | 1.56 | 44,111 | Steady; short eq ($\sim 1.6\tau_{0.5}$) |
| 4 | 192 | **1.580** | 0 | 70,000 | 260,000 | $24.78 \to 22.94$ (20.80) | — | $0.075 \to 0.066$ (0.105) | 55,893 | 1.25 | 70,033 | Steady (rep 0) |
| 4 | 192 | **1.580** | 1 | 60,000 | 260,000 | $24.05 \to \mathbf{11.29}$ (11.29) | — | $0.072 \to \mathbf{0.819}$ (**0.831**) | 40,590 | 1.48 | 52,055 | **Crystallized — withdrawn** |
| 4 | 192 | **1.580** | 2 | 60,000 | 260,000 | $24.78 \to 22.46$ (22.20) | — | $0.066 \to 0.149$ (0.149) | 75,798 | 0.79 | 83,744 | Steady (rep 2) |
| 4 | 384 | **1.580** | 0 | 60,000 | 260,000 | $24.71 \to 23.72$ (20.43) | — | $0.060^* \to 0.037^*$ ($0.088^*$) | 51,346 | 1.17 | 93,383 | Withdrawn w/ $d=4, 1.580$ |
| 5 | 384 | 1.560 | 0 | 60,000 | 260,000 | $21.09 \to 20.66$ (19.26) | — | $0.030 \to 0.035$ (0.049) | 14,637 | **4.10** | 19,338 | Relaxed, steady |
| 5 | 384 | 1.620 | 0 | 60,000 | 260,000 | $23.62 \to 20.28$ (20.28) | — | $0.026 \to 0.028$ (0.053) | 51,577 | 1.16 | 65,097 | Steady; marginal eq ($\sim 1.2\tau_{0.5}$) |
| 6 | 512 | 1.653 | 0 | 60,000 | 260,000 | $22.67 \to 21.31$ (21.31) | — | $0.027 \to 0.021$ (0.027) | 15,601 | **3.85** | 26,627 | Steady; $\mathrm{eq} \approx 3.9\tau_{0.5}$ |

$^*$ Extended cutoff $|\mathbf{m}|^2 \le 36$, `maxm=4`, 2400 samples for $d=4, N=384$ so $k$ spans past the first peak $k^* \approx 7$.

Key takeaways:
- Our exact-seed continuations **independently reproduce** the reviewer's finding: monodisperse $d=3, \widehat{\varphi}=1.500$ ($\varphi=0.5625 > \varphi_m \approx 0.545$, [Finken et al. 2002](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.65.016108)) nucleates by $t=60{,}000$ ($q_6: 0.044 \to 0.760$, peak $0.818$; $Z: 20.58 \to 14.53$; `acc`: $0.563 \to 0.665$), and $d=4, \widehat{\varphi}=1.580$ ($N=192$, rep 1; $\varphi=0.3950 > \varphi_f \approx 0.308$) nucleates between $t=60{,}000$ and $80{,}000$ ($S_{\max}/N: 0.072 \to 0.819$, peak $0.831$; $Z: 24.05 \to 11.29$; `acc`: $0.521 \to 0.710$). Both points (at $N=192$ and $N=384$, 4 state points / 16 replicas) are **withdrawn from all equilibrated claims, ratios, and fits**.
- At $d=5, \widehat{\varphi}=1.620$ ($N=384$, rep 0), $S_{\max}/N$ stayed disordered ($\le 0.053$) and $Z$ remained in $[20.28, 24.46]$; directly measured $\tau_{q=0.5} = 51{,}577$ gives $\mathrm{eq}/\tau_{q=0.5} = 1.16$ ($\tau_{q=1/e} = 65{,}097$, $\mathrm{eq}/\tau_{q=1/e} = 0.92$), compared with the replica-averaged KWW estimate $\tau_{q=0.5}^{\mathrm{KWW}} \approx 29{,}480$ ($\mathrm{eq}/\tau_{q=0.5}^{\mathrm{KWW}} \approx 2.04$). Thus it is **not** deeply equilibrated and is flagged as marginal.
- At $d=6, \widehat{\varphi}=1.653$ ($N=512$, rep 0), $S_{\max}/N$ stayed disordered ($\le 0.027$) and $Z$ remained in $[21.31, 24.92]$; directly measured $\tau_{q=0.5} = 15{,}601$ gives $\mathrm{eq}/\tau_{q=0.5} = 3.85$ ($\tau_{q=1/e} = 26{,}627$, $\mathrm{eq}/\tau_{q=1/e} = 2.25$), consistent with the replica-averaged KWW estimate $\tau_{q=0.5}^{\mathrm{KWW}} \approx 17{,}631$ ($\mathrm{eq}/\tau_{q=0.5}^{\mathrm{KWW}} \approx 3.40$).
- At $d=4, \widehat{\varphi}=1.535$ ($N=384$, rep 0), $S_{\max}/N$ (extended) stayed disordered ($\le 0.087$), with $\tau_{q=0.5} = 38{,}467$ ($\mathrm{eq}/\tau_{q=0.5} = 1.56$, KWW $26{,}053$, ratio $2.30$); at $d=5, \widehat{\varphi}=1.560$ ($N=384$, rep 0), $\tau_{q=0.5} = 14{,}637$ ($\mathrm{eq}/\tau_{q=0.5} = 4.10$, KWW $15{,}063$, ratio $3.98$).

### Large-$N$ Summary ($N=384$ for $d=3\text{–}5$; $N=512$ for $d=6$; stored window $t_{\max} = 13{,}366$)

Here $D_{\mathrm{eff}}/D_0$ is the late-window slope $(\mathrm{MSD}(t_{\max})-\mathrm{MSD}(t_{\max-2})) / (2dD_0 \Delta t)$, $\alpha_2^* = \max_t [d\langle\Delta r^4\rangle/((d+2)\langle\Delta r^2\rangle^2) - 1]$, $b_{\min}, b_{\mathrm{end}}$ are the minimum and final log-log slopes $d\ln\mathrm{MSD}/d\ln t$, and $\tau_{q=0.5}$ is the directly measured mean-$q(t)$ half-life (or `>13,366`, with KWW extrapolation in parentheses):

| $d$ | $\widehat{\varphi}$ | $\varphi$ | $\mathrm{acc}$ | $Z \pm \mathrm{SE}$ | $D_{\mathrm{eff}}/D_0 \pm \mathrm{SE}$ | $b_{\min}$ | $b_{\mathrm{end}}$ | $q_{\mathrm{end}}$ | $\mathrm{eq}/\tau_{q=0.5}$ | Status |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 3 | 1.120 | 0.4200 | 0.823 | $7.73 \pm 0.13$ | $0.2190 \pm 0.0060$ | 0.72 | 0.96 | 0.036 | 27.55 | Relaxed |
| 3 | 1.255 | 0.4706 | 0.759 | $10.60 \pm 0.12$ | $0.1092 \pm 0.0052$ | 0.63 | 0.90 | 0.069 | 14.11 | Relaxed |
| 3 | 1.345 | 0.5044 | 0.703 | $12.84 \pm 0.33$ | $0.0558 \pm 0.0040$ | 0.54 | 0.89 | 0.161 | 12.74 | Relaxed |
| 3 | 1.435 | 0.5381 | 0.636 | $16.62 \pm 0.10$ | $0.0239 \pm 0.0014$ | 0.42 | 0.72 | 0.419 | 4.15 | Relaxed |
| 3 | **1.500** | 0.5625 | 0.567 | $20.51 \pm 0.11$ | $0.0079 \pm 0.0014$ | 0.37 | 0.50 | 0.738 | 1.14$^\dagger$ (KWW 1.17) | **Metastable (crystallizes)** |
| 4 | 1.200 | 0.3000 | 0.760 | $10.67 \pm 0.09$ | $0.1563 \pm 0.0055$ | 0.66 | 0.94 | 0.037 | 15.09 | Relaxed |
| 4 | 1.350 | 0.3375 | 0.684 | $14.25 \pm 0.07$ | $0.0663 \pm 0.0035$ | 0.55 | 0.85 | 0.149 | 8.72 | Relaxed |
| 4 | 1.450 | 0.3625 | 0.623 | $17.71 \pm 0.28$ | $0.0261 \pm 0.0018$ | 0.44 | 0.58 | 0.420 | 3.67 | Relaxed |
| 4 | 1.535 | 0.3838 | 0.559 | $21.31 \pm 0.40$ | $0.0108 \pm 0.0016$ | 0.36 | 0.44 | 0.711 | 1.56$^\dagger$ (KWW 2.30) | Slow, short eq |
| 4 | **1.580** | 0.3950 | 0.507 | $24.92 \pm 0.35$ | $0.0079 \pm 0.0008$ | 0.25 | 0.35 | 0.836 | 1.17$^\dagger$ (KWW 1.47) | **Metastable (crystallizes)** |
| 5 | 1.200 | 0.1875 | 0.748 | $11.13 \pm 0.11$ | $0.1660 \pm 0.0039$ | 0.68 | 0.94 | 0.028 | 16.40 | Relaxed |
| 5 | 1.350 | 0.2109 | 0.680 | $14.50 \pm 0.07$ | $0.0896 \pm 0.0031$ | 0.57 | 0.83 | 0.090 | 9.42 | Relaxed |
| 5 | 1.480 | 0.2313 | 0.610 | $18.47 \pm 0.22$ | $0.0394 \pm 0.0015$ | 0.51 | 0.71 | 0.311 | 3.93 | Relaxed |
| 5 | 1.560 | 0.2438 | 0.564 | $21.29 \pm 0.12$ | $0.0190 \pm 0.0015$ | 0.45 | 0.58 | 0.590 | 4.10$^\dagger$ (KWW 3.98) | Slow, steady |
| 5 | 1.620 | 0.2531 | 0.522 | $24.08 \pm 0.14$ | $0.0115 \pm 0.0013$ | 0.39 | 0.50 | 0.770 | 1.16$^\dagger$ (KWW 2.04) | Slow, marginal eq |
| 6 | 1.200 | 0.1125 | 0.739 | $11.53 \pm 0.07$ | $0.1944 \pm 0.0044$ | 0.75 | 0.94 | 0.019 | 15.74 | Relaxed |
| 6 | 1.360 | 0.1275 | 0.676 | $14.83 \pm 0.08$ | $0.1096 \pm 0.0045$ | 0.67 | 0.85 | 0.069 | 10.19 | Relaxed |
| 6 | 1.493 | 0.1400 | 0.619 | $17.97 \pm 0.07$ | $0.0628 \pm 0.0014$ | 0.58 | 0.74 | 0.199 | 5.21 | Relaxed |
| 6 | 1.580 | 0.1481 | 0.579 | $20.06 \pm 0.15$ | $0.0341 \pm 0.0022$ | 0.51 | 0.66 | 0.430 | 5.59 | Relaxed |
| 6 | 1.653 | 0.1550 | 0.537 | $22.85 \pm 0.07$ | $0.0185 \pm 0.0013$ | 0.44 | 0.47 | 0.643 | 3.85$^\dagger$ (KWW 3.40) | Slow, steady |

$^\dagger$ From the single-replica exact-seed continuation `rep=0` in `data/continuation_audit.json.gz` (all other `eq/tau_q_half` values are directly measured from the replica-averaged $W_1, W_2$ curves).

### Key Physics Observations & Complete Table II Literature Comparison

1. **Speedup across relaxed points (previous $7.96\times$ ratio withdrawn):**
   Removing metastable $d=3, \widehat{\varphi}=1.500$ and $d=4, \widehat{\varphi}=1.580$, across the nearest relaxed points ($\mathrm{eq}/\tau_{q=0.5} \ge 3.67$, $q_{\mathrm{end}} \le 0.42$): $D_{\mathrm{eff}}/D_0$ increases **$2.63\times$** even as $\widehat{\varphi}$ *increases* from $1.435$ to $1.493$: $0.0239 \pm 0.0014$ ($d=3, \widehat{\varphi}=1.435$) $\to$ $0.0261 \pm 0.0018$ ($d=4, 1.450$) $\to$ $0.0394 \pm 0.0015$ ($d=5, 1.480$) $\to$ $0.0628 \pm 0.0014$ ($d=6, 1.493$). Log-linearly interpolating the relaxed brackets (`[1.35,1.45]`, `[1.35,1.48]`, `[1.36,1.493]`) to exact $\widehat{\varphi} = 1.435$ gives $0.0239$ ($d=3$, meas.) $\to$ $0.0301$ ($d=4$) $\to$ $0.0523$ ($d=5$) $\to$ $0.0800$ ($d=6$), a **$3.35\times$** speedup.
2. **Shift at matched pressure $Z \approx 16.6\text{–}18.5$ (all 4 dimensions relaxed, replacing $Z \approx 20.1\text{–}21.3$):**
   Across all four dimensions using only relaxed points ($q_{\mathrm{end}} \le 0.42$, $\mathrm{eq}/\tau_{q=0.5} \ge 3.67$): $d=3$ ($\widehat{\varphi}=1.435, Z=16.62\pm 0.10, D_{\mathrm{eff}}/D_0=0.0239\pm 0.0014$) $\to$ $d=4$ ($1.450, 17.71\pm 0.28, 0.0261\pm 0.0018$) $\to$ $d=5$ ($1.480, 18.47\pm 0.22, 0.0394\pm 0.0015$) $\to$ $d=6$ ($1.493, 17.97\pm 0.07, 0.0628\pm 0.0014$) — higher $d$ remains both faster and at higher $\widehat{\varphi}$ even at comparable or higher $Z$. (In $d=4\text{–}6$ alone, excluding metastable $d=3, 1.500$, the $Z \approx 20.1\text{–}21.3$ slice shows the same ordering: $d=4, 1.535$ [$21.31, 0.0108$, short eq] $\to$ $d=5, 1.560$ [$21.29, 0.0190$] $\to$ $d=6, 1.580$ [$20.06, 0.0341$].)
3. **Complete literature comparison (`arXiv:1107.4666` Table 1 & Table 2 for $d=3$; `arXiv:2111.13749` Table II for $d=4\text{–}6$; LaTeX sources verified):**
   For $d=3$, Table 1 (`tab:I`) of [Charbonneau, Ikeda, Parisi, & Zamponi, *Phys. Rev. Lett.* 107, 185702 (2011) (`arXiv:1107.4666`)](https://arxiv.org/abs/1107.4666) reports $\varphi_{\mathrm{d}} = 0.571$ (uncertainty on the last reported digit; alongside $\varphi_{\mathrm{K}} = 0.618$, $\varphi_{\mathrm{GCP}} = 0.684$, $\varphi_{\mathrm{MCT}} = 0.516$), which in our rescaled units $\widehat{\varphi} = 2^d \varphi / d = 8\varphi/3$ is $\widehat{\varphi}_{\mathrm{d}} = 1.5227 \approx \mathbf{1.523}$. Consistently, Table 2 (`tab:II`) of `arXiv:1107.4666` lists $2^3 \varphi_{\mathrm{d}} = 4.57(6)$, giving $\widehat{\varphi}_{\mathrm{d}} = 1.523(20)$ ($\varphi_{\mathrm{d}} = 0.571(8)$). For $d=4\text{–}6$, values from Table II of [Charbonneau, Hu, Kundu, & Morse, *J. Chem. Phys.* 156, 134502 (2022) (`arXiv:2111.13749`)](https://arxiv.org/abs/2111.13749) (note publisher's note *J. Chem. Phys.* 156, 179902 (2022)) are:

   | $d$ | $\widehat{\varphi}_{\mathrm{d}}$ | $\gamma$ | Original reference |
   |---:|---|---|---|
   | 3 | **$1.523$** ($\varphi_{\mathrm{d}} = 0.571$; Table 2: $2^3\varphi_{\mathrm{d}} = 4.57(6)$, i.e. $1.523(20)$) | — | [Charbonneau, Ikeda, Parisi, & Zamponi, *Phys. Rev. Lett.* 107, 185702 (2011) (`arXiv:1107.4666`)](https://arxiv.org/abs/1107.4666) |
   | 4 | $1.624$ | $2.4(3)$ | [Charbonneau, Ikeda, van Meel, & Miyazaki, *Phys. Rev. E* 81, 040501 (2010)](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.81.040501) |
   | 4 | $1.60(2)$ | — | [Charbonneau, Ikeda, Parisi, & Zamponi, *Phys. Rev. Lett.* 107, 185702 (2011)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.107.185702) |
   | 4 | $1.6144(8)$ | $1.92(3)$ | [Charbonneau, Jin, Parisi, & Zamponi, *PNAS* 111, 15025 (2014)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4210276/) |
   | 4 | **$1.597(7)$** | **$1.70(11)$** | [Charbonneau, Hu, Kundu, & Morse, *J. Chem. Phys.* 156, 134502 (2022)](https://arxiv.org/abs/2111.13749) |
   | 5 | $1.71(3)$ | — | [Charbonneau et al. (2011)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.107.185702) |
   | 5 | $1.7171(6)$ | $1.95(3)$ | [Charbonneau et al. (2014)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4210276/) |
   | 5 | **$1.706(7)$** | **$1.87(10)$** | [Charbonneau et al. (2022)](https://arxiv.org/abs/2111.13749) |
   | 6 | $1.83(5)$ | — | [Charbonneau et al. (2011)](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.107.185702) |
   | 6 | $1.8379(11)$ | $2.00(3)$ | [Charbonneau et al. (2014)](https://pmc.ncbi.nlm.nih.gov/articles/PMC4210276/) |
   | 6 | **$1.829(5)$** | **$1.96(8)$** | [Charbonneau et al. (2022)](https://arxiv.org/abs/2111.13749) |

   **Note on $d=6$ attribution:** the previously quoted $1.838$ is $1.8379(11)$ from Charbonneau et al. (2014), *not* the 2022 paper's own value, which is **$1.829(5)$**.

4. **Exploratory power-law MCT fits $D_{\mathrm{eff}}/D_0 = A(\widehat{\varphi}_{\mathrm{d}} - \widehat{\varphi})^\gamma$ (metastable points removed; both $d=3$ and $d=4$ fits withdrawn):**
   - **$d=3$ — WITHDRAWN:** Our 4-point relaxed fit ($1.120\text{–}1.435$; metastable $1.500$ removed) yielded $\widehat{\varphi}_{\mathrm{d}} = 1.615$ ($\varphi_{\mathrm{d}} = 0.6056 \approx 0.606$, $\gamma=2.2$, rms log $=0.0170$) and $\widehat{\varphi}_{\mathrm{d}} = 1.640$ ($\varphi_{\mathrm{d}} = 0.6150 \approx 0.615$, free $\gamma=2.40$, rms log $=0.0130$). Both lie clearly **above** Table 1 of [`arXiv:1107.4666`](https://arxiv.org/abs/1107.4666) ($\varphi_{\mathrm{d}} = 0.571$, rescaled $\widehat{\varphi}_{\mathrm{d}} = 1.523$; Table 2: $2^3\varphi_{\mathrm{d}} = 4.57(6)$, rescaled $1.523(20)$), by **$+0.092$** in $\widehat{\varphi}$ ($+0.035$ in $\varphi$) at $\gamma=2.2$ and **$+0.117$** in $\widehat{\varphi}$ ($+0.044$ in $\varphi$) with free $\gamma=2.40$ — placing the free fit nearly at Table 1's static Kauzmann estimate $\varphi_{\mathrm{K}} = 0.618$. As with the withdrawn $d=4$ fit, we **withdraw** any standalone $d=3$ arrest estimate (no new simulations run; diagnostic fits are retained in `summary.json` solely for transparency). Likely contributing limitations include: (i) the 4 relaxed points span less than one decade in $D_{\mathrm{eff}}/D_0$ ($0.2190 \to 0.0239$, $9.18\times$), extending down to $\varphi = 0.4200$ ($\epsilon = (\varphi_{\mathrm{d}}-\varphi)/\varphi_{\mathrm{d}} \in [0.058, 0.264]$ relative to $0.571$), far from the asymptotic supercooled regime; (ii) at $\widehat{\varphi}=1.435$, the stored $13{,}366$-sweep window remains slightly subdiffusive ($b_{\mathrm{end}} = 0.723, q_{\mathrm{end}} = 0.419$), so the late-window slope can slightly overestimate asymptotic $D/D_0$ and bias $\widehat{\varphi}_{\mathrm{d}}$ upward; and (iii) monodisperse 3D crystallization above $\varphi_f = 0.494$ (with $1.500$ crystallizing in the continuation) blocks access to higher densities, while fixing $\widehat{\varphi}_{\mathrm{d}} = 1.5227$ across the same 4 points yields an effective exponent $\gamma = 1.450$ with a much poorer fit (rms log $= 0.0750$).
   - **$d=4$ — WITHDRAWN:** Our original 5-point fit ($\widehat{\varphi}_{\mathrm{d}} = 1.71$ at $\gamma=2.2$, rms $=0.146$; $1.85$ free at the old $\gamma \le 3.5$ cap, rms $=0.085$) lay **above all four Table II values** ($1.597(7)$, $1.60(2)$, $1.6144(8)$, $1.624$). Two effects cause this overshoot: (i) at metastable $1.580$ ($b_{\mathrm{end}}=0.346, q_{\mathrm{end}}=0.836$) and short-eq $1.535$ ($b_{\mathrm{end}}=0.440, q_{\mathrm{end}}=0.711$), the $13{,}366$-sweep slope $D_{\mathrm{eff}}/D_0$ is strongly biased upward as a pre-asymptotic upper bound, bending the curve outward and inflating both $\widehat{\varphi}_{\mathrm{d}}$ and $\gamma$ (large rms log $= 0.146$); and (ii) fixing $\gamma = 2.2$ (near $d\to\infty$ $\gamma = 2.33786$) instead of the empirical $d=4$ exponent $\gamma = 1.70(11)$ pushes $\widehat{\varphi}_{\mathrm{d}}$ up by $\approx +0.06$. Removing metastable $1.580$ alone still leaves $1.535$ dominating: 4-point diagnostic gives $1.770$ (free $\gamma=3.05$, rms $=0.038$), $1.675$ ($\gamma=2.2$, rms $=0.063$), $1.625$ ($\gamma=1.70$, rms $=0.108$). Removing both $1.535$ and $1.580$ leaves only **3 relaxed points** ($1.200\text{–}1.450$, zero dof for a 3-parameter fit), so we **withdraw** any standalone $d=4$ crossover estimate (consistency check only: $\gamma=1.70$ gives $1.585$, rms $=0.007$; free gives $1.610, \gamma=1.90$, rms $=0.004$; $\gamma=2.2$ gives $1.650$, rms $=0.018$).
   - **$d=5$ (4 points, $1.200\text{–}1.560$; marginal $1.620$ removed):** $\widehat{\varphi}_{\mathrm{d}} = 1.720$ (free $\gamma=1.85$, rms $=0.009$); $1.725$ ($\gamma=1.87$ from Table II, rms $=0.009$); $1.770$ ($\gamma=2.2$, rms $=0.021$) — closely aligned with Table II ($1.706(7)$, $1.71(3)$, $1.7171(6)$).
   - **$d=6$ (5 points / 4 relaxed points $1.200\text{–}1.580$):** 5-point free $\widehat{\varphi}_{\mathrm{d}} = 1.838$ ($\gamma=1.90$, rms $=0.022$), $\gamma=1.96$ (Table II): $1.848$ (rms $=0.023$), $\gamma=2.2$: $1.888$ (rms $=0.033$); 4-point relaxed free: $1.795$ ($\gamma=1.70$, rms $=0.023$), $\gamma=1.96$: $1.850$ (rms $=0.026$), $\gamma=2.2$: $1.900$ (rms $=0.031$) — consistent with Table II ($1.829(5)$ in Charbonneau et al. 2022; $1.8379(11)$ in Charbonneau et al. 2014; $1.83(5)$ in Charbonneau et al. 2011).
   - All finite-dimensional estimates remain below $40\%$ of the exact $d \to \infty$ DMFT arrest value $\widehat{\varphi}_{\mathrm{d}}(\infty) \simeq 4.807$ ([Maimbourg, Kurchan, and Zamponi 2016](https://arxiv.org/abs/1507.03421); [Manacorda, Schehr, and Zamponi 2020](https://arxiv.org/abs/2002.09216)).

---

## 6. Limitations (What Remains Open)

1. This submission does **not** derive an analytic finite-$d$ loop expansion for the DMFT memory kernel or displacement equation, nor does it account analytically for activated hopping below $\widehat{\varphi}_{\mathrm{d}}(\infty)$.
2. Stored production windows end at **$t_{\max} = 13{,}366$ MC sweeps** per origin (**$26{,}732$ total** across $W_1 + W_2$), so at the slowest points $b_{\mathrm{end}} \in [0.44, 0.58]$ and $q_{\mathrm{end}} \in [0.55, 0.77]$; extracting true asymptotic $D/D_0$, $\tau_\alpha$, and precision $\widehat{\varphi}_{\mathrm{d}}(d)$ requires event-driven MD or $10^6\text{–}10^7$ MC sweeps (and larger $N$ in $d=4\text{–}6$, plus polydispersity to suppress crystallization at $d=3, \widehat{\varphi}\ge 1.50$ and $d=4, \widehat{\varphi}\ge 1.58$).
3. The $d=4, N=384$ structure-factor check in `fixed_equilibrated_prod.json.gz` sampled $|\mathbf{m}|^2 \le 20$ ($k \lesssim 6.75$); the continuation audit extended this to $|\mathbf{m}|^2 \le 36$ for the two continued $d=4, N=384$ replicas.
4. Only one replica each at $d=5, \widehat{\varphi}=1.620$ and $d=6, \widehat{\varphi}=1.653$ (and $d=4, 1.535$) was continued for 260,000 sweeps; rare nucleation at longer times cannot be ruled out for monodisperse hard spheres above $\varphi_f$.
5. For the sibling sheared family code `pc==11089`, fixing the oblique-lattice $n_1 = \pm 1$ corner images in `Box::dist` is recommended whenever $r \ge L/2$.
