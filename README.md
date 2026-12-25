# PC-1877 (Partial Result): Quench-Aging Audit & Stationarity-Audited $d=3\text{–}6$ Hard-Sphere Liquid Dynamics

This repository documents a **partial result** for **PC-1877** (*Systematic finite-dimensional corrections to exact infinite-dimensional hard-sphere liquid dynamics*):

1. **Forensic audit of all 4 original production shards** (512 replicas, $d = 3\text{–}6$, `data/original_results_shard{0..3}.json.gz`, `data/solve.cpp.gz`):
   - Structural sanity passes everywhere: 0 `NaN`/`Inf`, 0 Cauchy–Schwarz ($\langle\Delta r^4\rangle \ge \langle\Delta r^2\rangle^2$) violations, valid bounds ($0 \le \mathrm{acc}, q \le 1$), minimum-image $L/2 \ge 1.2028 > 1.2$ across all $(d, N, \varphi)$.
   - **Protocol defect #1 (quench aging):** `prep()` crunches a random cloud at $\varphi + 0.002$, decompresses by only $0.002$, and runs only $5000$ short fixed-step MC sweeps. Exact-seed replays (`data/orig_replay_audit.json.gz`) prove this leaves dense $d = 4, 5, 6$ configurations jammed at **$2.2\times\text{–}3.3\times$ their equilibrium contact pressure** ($Z_{\mathrm{start}} = 62.5, 67.4, 88.1, 98.4, 115.9$). During production, $d=4$ ($\widehat{\varphi}=1.625$) and $d=5$ ($\widehat{\varphi}=1.680, 1.725$) undergo an **irreversible amorphous un-jamming avalanche** (mean `acc` jumps $8.32\times\text{–}21.7\times$, superdiffusive MSD slope $b = 1.4\text{–}2.5$) — **not** equilibrium cage escape.
   - **Protocol defect #2 (misplaced $d=6$ window):** The grid $\widehat{\varphi} = 1.12 + 0.28(d-3) + 0.045k$ places $d = 6$ at $\widehat{\varphi} \in [1.960, 2.275]$ (entirely above literature crossover estimates in `arXiv:2111.13749` Table II: $1.829(5)$ in Charbonneau et al. 2022 and $1.8379(11)$ in Charbonneau et al. 2014), causing **122/128 preparation failures** ($0/112$ for $\widehat{\varphi} \ge 2.005$) and leaving the 6 survivors frozen.
   - **Shared-family (`fam30`) note:** `solve.cpp` is byte-identical across `PC-1877`, `PC-3240`, `PC-3570`, `PC-1342`, `PC-9742`, and `PC-11089`. `Box::dist()` is exact for `shear == 0` (`PC-1877`), and accurate for $r < L/2$ when `shear != 0`, but omits $n_1 = \pm 1$ oblique-lattice corner images for $r \ge L/2$ (verified: `2.786037` vs exact `2.040098` at $L=4, \gamma=0.5$).
2. **Differential verification of `data/solve_fixed.cpp.gz` (`data/verification_checks.json.gz`):**
   - Exact neighbor-list vs brute-force MC parity: `acc_fast == acc_orig`, `max_dx == 0`, `ov == 0` in $d = 3, 4, 5, 6$.
   - Exact low-density virial EOS $Z_{\mathrm{vir3}} = 1 + B_2\rho + B_3\rho^2$ agreed within $0.21\sigma\text{–}1.06\sigma$ in $d = 3, 4, 5, 6$.
   - Symmetric diameter-swap detailed balance verified: $P(a_0 = 1.2) = 0.5018$ ($d=3$), $0.5034$ ($d=4$) vs exact $0.500$.
3. **New stationarity-audited $d = 3\text{–}6$ dataset (`data/fixed_equilibrated_prod.json.gz`) and exact-seed continuation audit (`data/continuation_audit.json.gz`):**
   - **148/148 prepared**, **0 overlaps**, **37/37 state points pass two-window stationarity** ($\max|\Delta\mathrm{acc}| = 0.0129$, $\max|\Delta Z|/Z = 0.061$, $\max|\Delta\mathrm{MSD}|/\mathrm{MSD} = 0.145$); stored windows $W_1, W_2$ end at **`13,366` sweeps each** (`26,732` total; correcting the earlier text's `20,000` / `40,000`, since `make_lags(20000)` stops at `13,366`).
   - **Revision-1 equilibration classification (global "equilibrated" label withdrawn at densest points):** **25** relaxed state points ($\tau_{q=0.5} \le 13{,}366$, $\mathrm{eq}/\tau_{q=0.5} \ge 3.67$), **8** slow non-crystallizing points ($q(13{,}366) \in [0.546, 0.770]$; continued single-replica checks steady with $\mathrm{eq}/\tau_{q=0.5} = 1.16$ at $d=5, 1.620$ and $3.85$ at $d=6, 1.653$), and **4 metastable / crystallizing points withdrawn** ($d=3, \widehat{\varphi}=1.500$, $q_6: 0.044 \to 0.760$ [peak $0.818$], $Z: 20.58 \to 14.53$ in 240k sweeps; $d=4, \widehat{\varphi}=1.580$, $N=192$ rep 1, $S_{\max}/N: 0.072 \to 0.819$ [peak $0.831$], $Z: 24.05 \to 11.29$ in 260k sweeps).
   - 3D $N=384$ contact pressures agree with Carnahan–Starling $Z_{\mathrm{CS}}$ within $0.9\text{–}4.2\%$ across all five densities.
   - Across relaxed points (previous $7.96\times$ ratio withdrawn), $D_{\mathrm{eff}}/D_0$ rises **$2.63\times$** from $d=3$ ($\widehat{\varphi}=1.435, 0.0239\pm 0.0014$) to $d=6$ ($\widehat{\varphi}=1.493, 0.0628\pm 0.0014$), or **$3.35\times$** when log-linearly interpolated to exact $\widehat{\varphi}=1.435$; matched pressure $Z \approx 16.6\text{–}18.5$ shows the same upward shift across all four dimensions.
   - **Exploratory MCT fits & Table II comparison (`arXiv:2111.13749`):** the original $d=4$ fit ($\widehat{\varphi}_{\mathrm{d}} = 1.71$ at $\gamma=2.2$, $1.85$ free) is **withdrawn** because it lies above all four Table II values ($1.597(7)$, $1.60(2)$, $1.6144(8)$, $1.624$) due to pre-asymptotic bias at $\widehat{\varphi}=1.535, 1.580$ and fixed $\gamma=2.2$. Removing metastable/marginal points gives $\widehat{\varphi}_{\mathrm{d}} \approx 1.62\text{–}1.64$ ($d=3$), $1.72\text{–}1.73$ ($d=5$, vs $1.706(7)$ in Charbonneau et al. 2022), $1.80\text{–}1.90$ ($d=6$, vs $1.829(5)$ in Charbonneau et al. 2022 and $1.8379(11)$ in Charbonneau et al. 2014).
4. **What this does not resolve:** It does not derive an analytic $1/d$ loop expansion for the memory kernel or determine asymptotic $t\to\infty$ arrest densities.

## Verification

Run the pure-stdlib verifier (SHA-256 digests across 10 `data/` files, archived source signatures including `make_lags(20000)`, all 4 original shards, differential checks, exact-seed replays, 148-replica production audit with `t_max = 13,366`, 10-replica exact-parity continuation audit, `summary.json` cross-checks, and 10 fail-closed tamper tests):

```bash
bash verify.sh
```

See [proof.md](proof.md) for the complete mathematical audit, tables, Table II literature comparison, and limitations, and [summary.json](summary.json) for machine-readable results.
