# MicroTumor-AI

## Project Level Status (WIP)
- **Simulation Core:** Deterministic Avanzini model, optional two-compartment transport, and stochastic assay noise with tests. 
- **Multi-Modal Proxies:** Fragmentomics and exosome proxies emit size-aware signals for future fusion. 
- **Cohort Detectability:** Priors + cohort simulator + plotting script deliver baseline detection curves.
- **Weak-Signal Detection:** Fusion rules / ML baselines still in design. 
- **Documentation & Repro:** Research notes, module READMEs, analysis quickstarts synced after each milestone. 

## Mission
Mathematically map the earliest detectable blood signals of cancer and build an AI-driven weak-signal detection prototype to cut the detection barrier from 10 mm → 2–3 mm over time.

## Highlights
- Physics-informed tumor shedding simulator grounded in Avanzini et al.
- Two-compartment transport + assay noise + multi-modal proxies.
- Cohort simulator for detectability curves (`analysis/detectability_curve.py`).
- Docs + tests to keep research reproducible and collaborative.

## Next Focus
1. Implement multi-channel decision logic with specificity calibration.
2. Export cohort runs as structured datasets for ML experiments.
3. Profile transport stepping and expose coarse-step options for long horizon runs.

_For deeper context, see `PROJECT_GUIDE.md` and `docs/research-notes.md`._
