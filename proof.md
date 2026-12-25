# PC-1877 Proof, Forensic Audit, and Fixed Production Analysis

## 1. Problem Context

**PC-1877** (*Systematic finite-dimensional corrections to exact infinite-dimensional hard-sphere liquid dynamics*) asks for calculable finite-dimensional corrections to the exact $d \to \infty$ dynamical mean-field theory (DMFT) equations for equilibrium supercooled hard-sphere liquids, whose mean-field dynamical arrest lies at the rescaled packing fraction $\widehat{\varphi}_{\mathrm{d}} = 2^d \varphi_{\mathrm{d}} / d \simeq 4.807$ ([Maimbourg, Kurchan, and Zamponi 2016](https://arxiv.org/abs/1507.03421); [Manacorda, Schehr, and Zamponi 2020](https://arxiv.org/abs/2002.09216); [Charbonneau et al. 2017](https://arxiv.org/abs/1605.03008)).

This repository provides a **partial result**: a complete forensic code-and-data audit of all 4 original production shards (512 replicas, $d = 3\text{–}6$), discovery and exact-seed proof of a severe quench-aging preparation artifact (plus a misplaced $d=6$ density grid), a verified fixed Monte Carlo solver (`data/solve_fixed.cpp.gz`), and a new stationarity-audited, overlap-free, crystal-checked dataset of 148 equilibrium hard-sphere trajectories across $d = 3\text{–}6$. It does **not** derive an analytic $1/d$ loop expansion for the memory kernel or determine asymptotic $t \to \infty$ arrest densities.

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
   `hat = 1.12 + 0.28*(d-3) + 0.045*((idx/2)%8)` places $d = 6$ at $\widehat{\varphi} \in [1.960, 2.275]$ ($\varphi \in [0.18375, 0.21328]$), lying **entirely above** the literature dynamical crossover $\widehat{\varphi}_{\mathrm{d}}(d=6) \approx 1.838$ ([Charbonneau et al. 2022, Table II](https://arxiv.org/abs/2111.13749)) and extending past $\varphi_{\mathrm{MRJ}}(d=6) \approx 0.20$ ([Skoge et al. 2006](https://arxiv.org/abs/cond-mat/0608362)). Consequently $122/128$ replicas fail `prep()` ($0/112$ prepare for $\widehat{\varphi} \ge 2.005$), and the 6 survivors are completely frozen.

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

## 5. Fixed Equilibrated Production Dataset (`data/fixed_equilibrated_prod.json.gz`)

To restore equilibrium while preserving the exact `solve.cpp` MC clock ($\Delta = 0.12/d$, so free-particle diffusivity obeys $2 d D_0 = d\Delta^2/12 = 0.0012/d$), `solve_fixed.cpp` runs adaptive-extension equilibration (20,000–120,000 sweeps until $|\Delta\mathrm{acc}| < 0.015$ and $|\Delta Z|/Z < 0.08$) followed by **two consecutive equal production windows** $W_1, W_2$ of $T_{\mathrm{prod}} = 20{,}000$ sweeps each. We also reposition the $d = 6$ grid into the equilibrium supercooled liquid ($\widehat{\varphi} \in [1.200, 1.653]$).

- **148/148 replicas prepared** (vs 320/512 originally; 100% in $d = 6$ vs 4.7% originally).
- **0 overlaps** across all 148 replicas.
- **37/37 state points pass strict stationarity**: $\max|\Delta\mathrm{acc}| = 0.0129$, $\max|\Delta Z|/Z = 0.061$, $\max|\Delta\mathrm{MSD}|/\mathrm{MSD} = 0.145$.
- **Crystal-free**: 3D $q_6 \le 0.08$ everywhere ($q_6 \le 0.05$ at $N=384$); high-$d$ $S_{\max}/N$ matches disordered-liquid Gumbel statistics. (Note: at $d=4, N=384$, the sampled cutoff $|\mathbf{m}|^2 \le 20$ ends near $k \approx 6.3\text{–}6.75$, slightly below/at the first peak $k^* \approx 7$, whereas $N=192$ samples past $k^*$ and gives $S_{\max}/N \in [0.06, 0.12]$ with identical $Z$ and $D_{\mathrm{eff}}$.)
- **3D Carnahan–Starling EOS check ($N=384$):** $Z_{\mathrm{MC}}$ matches $Z_{\mathrm{CS}} = (1+\varphi+\varphi^2-\varphi^3)/(1-\varphi)^3$ within $0.9\text{–}4.2\%$ across all five densities (e.g., $\varphi=0.4200$: $7.73\pm 0.13$ vs $7.80$; $\varphi=0.4706$: $10.60\pm 0.12$ vs $10.70$; $\varphi=0.5381$: $16.62\pm 0.10$ vs $16.97$; $\varphi=0.5625$: $20.51\pm 0.11$ vs $20.30$).
- **Finite-size comparison ($N=192$ vs $384$ for $d=3,4,5$; $N=256$ vs $512$ for $d=6$):** across all 17 matched pairs, $\max|\Delta Z|/\sigma = 3.54$ and $\max|\Delta D_{\mathrm{eff}}|/\sigma = 2.37$.

### Large-$N$ Equilibrated Summary ($N=384$ for $d=3\text{–}5$; $N=512$ for $d=6$)

Here $D_{\mathrm{eff}}/D_0$ is the late-window slope $(\mathrm{MSD}(t_{\max})-\mathrm{MSD}(t_{\max-2})) / (2dD_0 \Delta t)$, $\alpha_2^* = \max_t [d\langle\Delta r^4\rangle/((d+2)\langle\Delta r^2\rangle^2) - 1]$, and $b_{\min}, b_{\mathrm{end}}$ are the minimum and final log-log slopes $d\ln\mathrm{MSD}/d\ln t$:

| $d$ | $\widehat{\varphi}$ | $\varphi$ | $\mathrm{acc}$ | $Z \pm \mathrm{SE}$ | $D_{\mathrm{eff}}/D_0 \pm \mathrm{SE}$ | $b_{\min}$ | $b_{\mathrm{end}}$ | $\alpha_2^*$ | $q_{\mathrm{end}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1.120 | 0.4200 | 0.823 | $7.73 \pm 0.13$ | $0.2190 \pm 0.0060$ | 0.72 | 0.96 | 0.95 | 0.036 |
| 3 | 1.255 | 0.4706 | 0.759 | $10.60 \pm 0.12$ | $0.1092 \pm 0.0052$ | 0.63 | 0.90 | 1.03 | 0.069 |
| 3 | 1.345 | 0.5044 | 0.703 | $12.84 \pm 0.33$ | $0.0558 \pm 0.0040$ | 0.54 | 0.89 | 0.99 | 0.161 |
| 3 | 1.435 | 0.5381 | 0.636 | $16.62 \pm 0.10$ | $0.0239 \pm 0.0014$ | 0.42 | 0.72 | 1.34 | 0.419 |
| 3 | 1.500 | 0.5625 | 0.567 | $20.51 \pm 0.11$ | $0.0079 \pm 0.0014$ | 0.37 | 0.50 | 1.48 | 0.738 |
| 4 | 1.200 | 0.3000 | 0.760 | $10.67 \pm 0.09$ | $0.1563 \pm 0.0055$ | 0.66 | 0.94 | 1.18 | 0.037 |
| 4 | 1.350 | 0.3375 | 0.684 | $14.25 \pm 0.07$ | $0.0663 \pm 0.0035$ | 0.55 | 0.85 | 1.30 | 0.149 |
| 4 | 1.450 | 0.3625 | 0.623 | $17.71 \pm 0.28$ | $0.0261 \pm 0.0018$ | 0.44 | 0.58 | 1.38 | 0.420 |
| 4 | 1.535 | 0.3838 | 0.559 | $21.31 \pm 0.40$ | $0.0108 \pm 0.0016$ | 0.36 | 0.44 | 1.61 | 0.711 |
| 4 | 1.580 | 0.3950 | 0.507 | $24.92 \pm 0.35$ | $0.0079 \pm 0.0008$ | 0.25 | 0.35 | 1.80 | 0.836 |
| 5 | 1.200 | 0.1875 | 0.748 | $11.13 \pm 0.11$ | $0.1660 \pm 0.0039$ | 0.68 | 0.94 | 1.17 | 0.028 |
| 5 | 1.350 | 0.2109 | 0.680 | $14.50 \pm 0.07$ | $0.0896 \pm 0.0031$ | 0.57 | 0.83 | 1.31 | 0.090 |
| 5 | 1.480 | 0.2313 | 0.610 | $18.47 \pm 0.22$ | $0.0394 \pm 0.0015$ | 0.51 | 0.71 | 1.49 | 0.311 |
| 5 | 1.560 | 0.2438 | 0.564 | $21.29 \pm 0.12$ | $0.0190 \pm 0.0015$ | 0.45 | 0.58 | 1.56 | 0.590 |
| 5 | 1.620 | 0.2531 | 0.522 | $24.08 \pm 0.14$ | $0.0115 \pm 0.0013$ | 0.39 | 0.50 | 1.63 | 0.770 |
| 6 | 1.200 | 0.1125 | 0.739 | $11.53 \pm 0.07$ | $0.1944 \pm 0.0044$ | 0.75 | 0.94 | 1.18 | 0.019 |
| 6 | 1.360 | 0.1275 | 0.676 | $14.83 \pm 0.08$ | $0.1096 \pm 0.0045$ | 0.67 | 0.85 | 1.30 | 0.069 |
| 6 | 1.493 | 0.1400 | 0.619 | $17.97 \pm 0.07$ | $0.0628 \pm 0.0014$ | 0.58 | 0.74 | 1.40 | 0.199 |
| 6 | 1.580 | 0.1481 | 0.579 | $20.06 \pm 0.15$ | $0.0341 \pm 0.0022$ | 0.51 | 0.66 | 1.59 | 0.430 |
| 6 | 1.653 | 0.1550 | 0.537 | $22.85 \pm 0.07$ | $0.0185 \pm 0.0013$ | 0.44 | 0.47 | 1.84 | 0.643 |

### Key Physics Observations & Literature Comparison

1. **Speedup at matched scaled packing fraction ($\widehat{\varphi} \approx 1.49$):**
   $D_{\mathrm{eff}}/D_0$ increases roughly $8\times$ from $d=3$ to $d=6$: $0.0079(14)$ ($d=3, \widehat{\varphi}=1.500$) $\to$ $0.0261(18)$ / $0.0108(16)$ ($d=4, \widehat{\varphi}=1.450/1.535$) $\to$ $0.0394(15)$ ($d=5, \widehat{\varphi}=1.480$) $\to$ $0.0628(14)$ ($d=6, \widehat{\varphi}=1.493$).
2. **Shift at matched pressure ($Z \approx 20.1\text{–}21.3$):**
   Arrest shifts monotonically upward in $\widehat{\varphi}$: $\widehat{\varphi} = 1.500$ ($d=3, D_{\mathrm{eff}}/D_0=0.0079$) $\to$ $1.535$ ($d=4, 0.0108$) $\to$ $1.560$ ($d=5, 0.0190$) $\to$ $1.580$ ($d=6, 0.0341$).
3. **Exploratory power-law MCT fits $D_{\mathrm{eff}}/D_0 = A(\widehat{\varphi}_{\mathrm{d}} - \widehat{\varphi})^\gamma$:**
   Because $b_{\mathrm{end}} = 0.35\text{–}0.50$ at the highest density of each dimension (short-window pre-asymptotic upper bound on $D$), these fits are strictly exploratory:
   - $d=3$: $\widehat{\varphi}_{\mathrm{d}} \approx 1.60$ (free $\gamma=2.1$, rms log $=0.023$); $1.61$ ($\gamma=2.2$).
   - $d=4$: $\widehat{\varphi}_{\mathrm{d}} \approx 1.85$ (free $\gamma=3.5$, poorly constrained, rms log $=0.085$); $1.71$ ($\gamma=2.2$).
   - $d=5$: $\widehat{\varphi}_{\mathrm{d}} \approx 1.86$ (free $\gamma=2.7$, rms log $=0.044$); $1.79$ ($\gamma=2.2$) — slightly above the literature value $\widehat{\varphi}_{\mathrm{d}} = 1.706$ ([Charbonneau et al. 2022, Table II](https://arxiv.org/abs/2111.13749)), as expected when $D_{\mathrm{eff}}(t_{\max})$ is still an upper bound on asymptotic $D$.
   - $d=6$: $\widehat{\varphi}_{\mathrm{d}} \approx 1.82$ (free $\gamma=1.8$, rms log $=0.023$); $1.89$ ($\gamma=2.2$) — brackets the literature value $\widehat{\varphi}_{\mathrm{d}} = 1.838$ ([Charbonneau et al. 2022, Table II](https://arxiv.org/abs/2111.13749)).
   - All four finite-dimensional estimates lie below $40\%$ of the exact $d \to \infty$ DMFT arrest value $\widehat{\varphi}_{\mathrm{d}}(\infty) \simeq 4.807$ ([Maimbourg, Kurchan, and Zamponi 2016](https://arxiv.org/abs/1507.03421); [Manacorda, Schehr, and Zamponi 2020](https://arxiv.org/abs/2002.09216)).

---

## 6. Limitations (What Remains Open)

1. This submission does **not** derive an analytic finite-$d$ loop expansion for the DMFT memory kernel or displacement equation, nor does it account analytically for activated hopping below $\widehat{\varphi}_{\mathrm{d}}(\infty)$.
2. Production windows are $T_{\mathrm{prod}} = 20{,}000$ MC sweeps per origin ($40{,}000$ total per replica), so at the highest density of each dimension the log-log MSD slope has not yet returned to $1.0$ ($b_{\mathrm{end}} \in [0.35, 0.50]$); extracting true asymptotic $D/D_0$, $\tau_\alpha$, and precise $\widehat{\varphi}_{\mathrm{d}}(d)$ values requires event-driven MD or $10^6\text{–}10^7$ MC sweeps (and larger $N$ in $d=4\text{–}6$).
3. The $d=4$ $N=384$ structure-factor check sampled $|\mathbf{m}|^2 \le 20$ ($k \lesssim 6.75$); extending the wavevector cutoff past $k^* \approx 7\text{–}8$ is recommended for future runs.
4. For the sibling sheared family code `pc==11089`, fixing the oblique-lattice $n_1 = \pm 1$ corner images in `Box::dist` is recommended whenever $r \ge L/2$.
