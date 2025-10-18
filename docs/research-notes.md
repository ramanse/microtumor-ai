# Research Notes

## Literature Log
- Date | Source | Key Findings | Parameters captured
- 2025-10-08 | PMC7732186 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7732186), mathematical model of tumor evolution and ctDNA shedding | Annual ctDNA screening can lower median lung tumor detection diameter to 2.0–2.3 cm (~40% smaller than current 3.5 cm); monthly relapse monitoring predicts 0.83 cm detection and ~140 day lead over imaging | Shed fraction per tumor cell death = 0.014%; detection diameters (annual = 2.0–2.3 cm, monthly relapse = 0.83 cm); relapse lead-time ≈ 140 days

## Parameter Bank
- Blood flow rate (mL/min): TBD
- ctDNA half-life (minutes): 30 (range explored: 20-120)
- ctDNA elimination rate epsilon (per day): 33.3
- Tumor volume doubling time (days): 181
- Tumor net growth rate r (per day): 0.004 (ln2 / 181)
- Cell birth rate b (per day): 0.14
- Cell death rate d (per day): 0.136
- Exosome concentration baseline (particles/mL): TBD
- ctDNA shed fraction per tumor cell death (unitless): 0.00014
- Median detection diameter using annual ctDNA screening (cm): 2.1
- Median detection diameter using monthly relapse ctDNA testing (cm): 0.83

## Modeling Pipeline Sketch
- Tumor growth model (mathematical core) → Simulated ctDNA blood signals → Apply biological noise + dilution → Synthesize labeled datasets → Run weak-signal AI detection.
- Immediate focus: ground the growth/shedding stage in Avanzini et al. while extending downstream steps to capture regional gradients and multi-modal features.

## Avanzini Model Study Plan
- Extract governing equations: tumor growth dynamics, ctDNA shedding per cell death, bloodstream turnover.
- Note reported parameter values (e.g., 0.014% shed fraction, sampling cadences) and uncertainty ranges.
- Identify assumptions we may need to relax (spatial homogeneity, single biomarker).
- Map equations to simulation module interfaces (state variables, timesteps, outputs).
- Outline validation targets: reproduce reported detection diameters (2.0–2.3 cm annual, 0.83 cm monthly relapse) before extending toward microtumor regimes.

## Avanzini Model Highlights
- Governing equation for expected circulating ctDNA hGE at tumor size M cells: C = M * d * q_d / (epsilon + r), assuming M >> 1 and d * q_d << 1.
- Generalized shedding rate lambda combines apoptosis, necrosis, and proliferation contributions: lambda = d * q_d + q_n + b * q_b, leading to C = M * lambda / (epsilon + r).
- Baseline parameterization (lung cancer cohort): r = 0.4% per day, b = 0.14 per day, d = 0.136 per day, ctDNA half-life = 30 minutes → epsilon ≈ 33 per day.
- Predicted ctDNA burden at 1 cm^3 (~1e9 cells): mean 572 hGE in bloodstream, ~1.7 hGE in a 15 mL draw.
- Detection scenarios: annual uninformed screening median diameter 2.0–2.3 cm; informed monthly relapse testing median diameter 0.83 cm with ~140 day lead vs imaging.
- Representative growth trace: ~12-year trajectory to reach 1e9 cells (2.19 cm diameter) corresponds to ~4924 days elapsed; bloodstream load ≈ 3.0e3 hGE (tumor fraction 0.1135%) and ≈9 hGE captured in a 15 mL draw at detection threshold.

## Simulation Extension Specification
- **Transport (regional → peripheral)**  
  - Two compartments: region `R` near tumor and peripheral `P`. Shedding source injects into `R` first.  
  - State variables: `C_R(t)`, `C_P(t)` in hGE per mL. Shedding source `S(t)` from Avanzini death rate scaled by regional volume.  
  - Clearance constant `k_clr = ln(2) / t_half`. Exchange flow `Q` (mL/hr) with volumes `V_R`, `V_P`.  
  - ODEs:  
    - dC_R/dt = S(t)/V_R - k_clr * C_R - (Q/V_R) * (C_R - C_P)  
    - dC_P/dt = -k_clr * C_P + (Q/V_P) * (C_R - C_P)  
  - Steady-state enrichment ≈ 1 + (S/V_R) / (k_clr * C_P + Q/V_R).  
  - Config defaults (placeholders): `V_R_ml=200`, `V_P_ml=3000`, `Q_ml_per_hr=3000`, `t_half_hr=0.5`, initial concentrations zero, toggle `use_two_compartment`.

- **Noise and assay models**  
  - Fragment counts: Negative Binomial `NegBin(r, r/(r + lambda(t)))` with `lambda(t)` from transport + sampling volume. Config: `sampling_plasma_ml=15`, `overdispersion_r=50`.  
  - Sequencing background: for `K` sites at depth `D`, background `Binomial(K * D, p_error_after_umi)`. Config: `panel_sites_K=50`, `mean_depth_per_site=30000`, `p_error_after_umi=1e-6`, `dedup_factor=8`.  
  - Fragmentomics proxy: multivariate normal features with tumor-size dependent mean shift (`mean_shift_per_mm=0.02`, `n_features=16`, `shared_cov_sd=1.0`, `enabled` flag).  
  - Exosome proxy: lognormal counts with longer half-life (`t_half_hr=6`, `log_mu_per_mm=-2.5`, `log_sd=0.7`, toggle).

- **Patient variability priors**  
  - Shedding probability spike-and-slab: log10(mu) = -3.85 (~1.4e-4), log10 sigma = 0.5, zero-shedder probability 0.1.  
  - Birth/death rates from gamma distributions (shape=30, scale=0.0047/0.0045) with correlation 0.6 to stay near Avanzini net growth.  
  - ctDNA half-life lognormal (`mu_hr=0.5`, `sigma_hr=0.25`), blood volume mean 5 L (sd 0.8).  
  - Sequencing panel site choices [16, 32, 50, 100] with probabilities [0.2, 0.3, 0.3, 0.2].

- **Detection logic**  
  - ctDNA channel: detect if fragments ≥ `k` and distinct sites ≥ `m` while meeting FPR target (default `k=3`, `m=2`).  
  - Multi-channel fusion: linear score `w1*z_ctdna + w2*z_frag + w3*z_exo`, threshold tuned to achieve target specificity (default weights [1.0, 0.4, 0.3], `fpr_target=0.001`).

- **Regression parity tests (Avanzini)**  
  - Closed-form expectation match for 1 cm^3 tumor (0.21 hGE/mL) with tolerance.  
  - Monotonicity of `E[C_P]` vs tumor size and sample volume.  
  - Half-life scaling sanity (doubling t_half doubles steady-state C).  
  - Sampling proportionality (15 mL vs 10 mL).  
  - Stochastic variance check (Poisson vs NB).  
  - Test toggles: disable two-compartment, set overdispersion → ∞, disable proxies to recover baseline.

- **Code skeleton**  
  - Config dataclasses per module (`TransportConfig`, `AssayConfig`, etc.) aggregated by `SimulationConfig`.  
  - `AvanziniBaseline` for growth/shedding and closed-form expectation.  
  - `TwoCompartmentTransport` stepping ODEs.  
  - `AssaySimulator` for ctDNA counts, fragmentomics, exosomes.  
  - `DecisionEngine` for thresholds/fusion.  
  - `simulate_patient` orchestrator drawing from priors and returning observables.

- **Detectability curve workflow**  
  - Evaluate tumor diameters 2–10 mm across Monte Carlo cohorts (N≥1000).  
  - Simulate per patient, apply detection rules, estimate detectability with confidence intervals.  
  - Compare ctDNA-only vs multi-channel fusion.

## Detectability Implementation Notes
- `CohortSimulator` samples patient-specific Avanzini parameters from the configured priors and computes detection rates across requested tumor diameters.
- Detection rule presently uses ctDNA fragment counts vs `decision.min_fragments_k`; background-aware fusion remains a TODO as weak-signal AI work progresses.
- `analysis/detectability_curve.py` wires the simulator into a plotting helper for quick cohort-level visualisations (default output: `analysis/outputs/detectability_curve.png`).

## Progress Snapshot (2025-10-08)
- Built deterministic + stochastic simulator stack: Avanzini growth, optional two-compartment transport, assay noise, fragmentomics and exosome proxies, all covered by unit tests.
- Added cohort priors and `CohortSimulator`, enabling Monte Carlo detectability sweeps and the new visualization script for quick inspection of detection rates versus tumor diameter.
- Documentation refreshed (`analysis/README.md`, `simulation/README.md`) so contributors can reproduce plots and understand current toggles.
- Next focus areas: multi-channel decision logic (fusion weights, specificity control), cohort data export for weak-signal ML training, and gradient-sensitive validation experiments.

- **Build order**  
  1. Implement Avanzini parity path (single compartment, Poisson, unit tests).  
  2. Add two-compartment transport with regression toggle.  
  3. Layer assay noise models.  
  4. Introduce priors + cohort simulation (ctDNA only).  
  5. Add fragmentomics/exosome proxies and fusion.  
  6. Snapshot detectability curves and lock regression guards.

## Assumption Tracking
- Measurement noise models: TBD
- Sampling protocol assumptions: TBD
- Avanzini baseline assumes homogeneous mixing (no regional gradients) and apoptosis-dominant shedding.

## Open Questions
- Which vascular geometries influence dilution most?
- What clinical assays report region-specific sampling?
- Which biomarkers should be prioritized after ctDNA?
