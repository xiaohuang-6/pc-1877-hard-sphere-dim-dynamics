# PC-1877 (Partial Result): Quench-Aging Audit & Equilibrated $d=3\text{–}6$ Hard-Sphere Liquid Dynamics

This repository documents a **partial result** for **PC-1877** (*Systematic finite-dimensional corrections to exact infinite-dimensional hard-sphere liquid dynamics*):

1. **Forensic audit of all 4 original production shards** (512 replicas, $d = 3\text{–}6$, `data/original_results_shard{0..3}.json.gz`, `data/solve.cpp.gz`):
   - Structural sanity passes everywhere: 0 `NaN`/`Inf`, 0 Cauchy–Schwarz ($\langle\Delta r^4\rangle \ge \langle\Delta r^2\rangle^2$) violations, valid bounds ($0 \le \mathrm{acc}, q \le 1$), minimum-image $L/2 \ge 1.2028 > 1.2$ across all $(d, N, \varphi)$.
   - **Protocol defect #1 (quench aging):** `prep()` crunches a random cloud at $\varphi + 0.002$, decompresses by only $0.002$, and runs only $5000$ short fixed-step MC sweeps. Exact-seed replays (`data/orig_replay_audit.json.gz`) prove this leaves dense $d = 4, 5, 6$ configurations jammed at **$2.2\times\text{–}3.3\times$ their equilibrium contact pressure** ($Z_{\mathrm{start}} = 62.5, 67.4, 88.1, 98.4, 115.9$). During production, $d=4$ ($\widehat{\varphi}=1.625$) and $d=5$ ($\widehat{\varphi}=1.680, 1.725$) undergo an **irreversible amorphous un-jamming avalanche** (mean `acc` jumps $8.32\times\text{–}21.7\times$, superdiffusive MSD slope $b = 1.4\text{–}2.5$) — **not** equilibrium cage escape.
   - **Protocol defect #2 (misplaced $d=6$ window):** The grid $\widehat{\varphi} = 1.12 + 0.28(d-3) + 0.045k$ places $d = 6$ at $\widehat{\varphi} \in [1.960, 2.275]$ (entirely above $\widehat{\varphi}_{\mathrm{d}}(d=6) \approx 1.838$, Charbonneau et al. 2022), causing **122/128 preparation failures** ($0/112$ for $\widehat{\varphi} \ge 2.005$) and leaving the 6 survivors frozen.
   - **Shared-family (`fam30`) note:** `solve.cpp` is byte-identical across `PC-1877`, `PC-3240`, `PC-3570`, `PC-1342`, `PC-9742`, and `PC-11089`. `Box::dist()` is exact for `shear == 0` (`PC-1877`), and accurate for $r < L/2$ when `shear != 0`, but omits $n_1 = \pm 1$ oblique-lattice corner images for $r \ge L/2$ (verified: `2.786037` vs exact `2.040098` at $L=4, \gamma=0.5$).
2. **Differential verification of `data/solve_fixed.cpp.gz` (`data/verification_checks.json.gz`):**
   - Exact neighbor-list vs brute-force MC parity: `acc_fast == acc_orig`, `max_dx == 0`, `ov == 0` in $d = 3, 4, 5, 6$.
   - Exact low-density virial EOS $Z_{\mathrm{vir3}} = 1 + B_2\rho + B_3\rho^2$ agreed within $0.21\sigma\text{–}1.06\sigma$ in $d = 3, 4, 5, 6$.
   - Symmetric diameter-swap detailed balance verified: $P(a_0 = 1.2) = 0.5018$ ($d=3$), $0.5034$ ($d=4$) vs exact $0.500$.
3. **New equilibrated, stationarity-audited $d = 3\text{–}6$ dataset (`data/fixed_equilibrated_prod.json.gz`):**
   - **148/148 prepared**, **0 overlaps**, **37/37 state points pass two-window stationarity** ($\max|\Delta\mathrm{acc}| = 0.0129$, $\max|\Delta Z|/Z = 0.061$, $\max|\Delta\mathrm{MSD}|/\mathrm{MSD} = 0.145$), crystal-free (3D $q_6 \le 0.08$, disordered-fluid $S_{\max}/N$).
   - 3D $N=384$ contact pressures agree with Carnahan–Starling $Z_{\mathrm{CS}}$ within $0.9\text{–}4.2\%$ across all five densities.
   - At matched $\widehat{\varphi} \approx 1.49$, effective diffusivity $D_{\mathrm{eff}}/D_0$ increases roughly $8\times$ from $d=3$ ($0.0079\pm 0.0014$ at $\widehat{\varphi}=1.500$) to $d=6$ ($0.0628\pm 0.0014$ at $\widehat{\varphi}=1.493$).
   - Exploratory power-law fits $D_{\mathrm{eff}}/D_0 \propto (\widehat{\varphi}_{\mathrm{d}} - \widehat{\varphi})^\gamma$ yield $\widehat{\varphi}_{\mathrm{d}} \approx 1.61$ ($d=3$), $1.71$ ($d=4$), $1.79$ ($d=5$, vs 1.706 in Charbonneau et al. 2022), $1.89$ ($d=6$, vs 1.838), all below $40\%$ of the exact $d\to\infty$ DMFT limit $\widehat{\varphi}_{\mathrm{d}}(\infty) \simeq 4.807$.
4. **What this does not resolve:** It does not derive an analytic $1/d$ loop expansion for the memory kernel or determine asymptotic $t\to\infty$ arrest densities (at the highest density of each dimension, $b_{\mathrm{end}} \in [0.35, 0.50]$, so $D_{\mathrm{eff}}$ is a pre-asymptotic upper bound).

## Verification

Run the pure-stdlib verifier (SHA-256 digests, archived source signatures, all 4 original shards, differential checks, exact-seed replays, 148-replica fixed production audit, `summary.json` cross-checks, and 8 fail-closed tamper tests):

```bash
bash verify.sh
```

See [proof.md](proof.md) for the complete mathematical audit, tables, literature comparison, and limitations, and [summary.json](summary.json) for machine-readable results.
