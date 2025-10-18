# Analysis Module

Purpose:
- Visualize simulated gradients and evaluate weak-signal detection experiments.

In-scope next:
- [ ] Plot outputs from the initial dilution model.
- [ ] Define metric calculations for minimal detectable signal.
- [ ] Create reproducible analysis scripts and notebooks.

Quickstart:
- Run `python analysis/visual_compartment_diagram.py` to generate `docs/assets/compartment_diagram.png` (lightweight schematic for sharing the concept).
- Run `python analysis/detectability_curve.py` to simulate a cohort across 2–8 mm tumors and plot detection probability (`analysis/outputs/detectability_curve.png`). Adjust `--patients` / `--steps` for finer sweeps; edit the script to re-enable two-compartment transport when you need full gradient physics.
