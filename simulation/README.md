# Simulation Module

Purpose:
- Host tumor shedding and blood transport simulations.

In-scope next:
- [ ] Implement deterministic two-compartment dilution model.
- [ ] Parameterize shedding rates from literature notes.
- [ ] Add stochastic extensions and sensitivity sweeps.

Current status:
- `AvanziniDeterministic` reproduces the published single-compartment baseline and exposes a toggleable two-compartment transport layer (`use_two_compartment`).
- Setting `assay.enable_observation_noise = true` invokes the new `AssaySimulator`, which samples ctDNA fragments via a Poisson/negative-binomial model and injects sequencing background noise.
- `fragmentomics.enabled = true` and/or `exosomes.enabled = true` attach proxy generators that emit size-dependent feature vectors / lognormal counts alongside ctDNA outputs, respecting `random_seed` for reproducibility.
- `CohortSimulator` (backed by `PriorConfig`) samples patient variability and estimates detection rates across requested tumor diameters.

Next up:
- Extend detection logic with multi-channel fusion thresholds and specificity calibration.
- Provide dataset export helpers so cohort runs can be serialized for ML baselines.
- Profile the two-compartment integrator and expose a coarse-step option for long-horizon runs.
