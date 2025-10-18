# MicroTumor-AI – Project Guide

## Goal
MicroTumor-AI explores ultra-early cancer detection by modeling blood signal physics and weak tumor shedding patterns using simulation and AI. The project investigates whether microtumors (<3–5 mm) can be detected earlier than current methods by analyzing regional versus peripheral blood signal gradients.

## Mission
Develop a testable, simulation-backed framework that estimates the earliest detectable cancer signals using liquid biopsy data (ctDNA, fragmentomics, exosomes) and physics-informed AI.

## Project Level Status (WIP)
- **Simulation Core:** Deterministic Avanzini model, two-compartment transport, and assay noise implemented with unit tests (foundation in place; stochastic extensions underway).
- **Multi-Modal Proxies:** Fragmentomics + exosome channels emitting size-linked features (ready for fusion logic).
- **Cohort Detectability:** Priors + cohort simulator + plotting script delivering baseline detection curves (first-pass analysis operational).
- **Weak-Signal Detection:** Model fusion and ML baselines still in design (upcoming focus).
- **Documentation & Reproducibility:** Research notes, module READMEs, and analysis quickstarts updated after each milestone (current; keep syncing as new modules land).

## Core Hypothesis
Small, early-stage tumors generate weak but measurable biomarker signals in tumor-draining veins before they appear in peripheral blood. These signal gradients, combined with AI-based weak-signal detection, may enable earlier cancer detection than current liquid biopsy or imaging methods.

## Technical Approach
- Phase 1: Physics-based simulation of tumor shedding (ctDNA and exosomes) and blood dilution.
- Phase 2: Gradient modeling of regional versus peripheral blood signals.
- Phase 3: Weak-signal detection using machine learning.
- Phase 4: Fusion with real-world liquid biopsy datasets.
- Phase 5: Publish findings and enable external validation with research groups.

## Execution Roadmap
- **Week 1 – Scope & Foundations**
  - Finalize project assumptions, success criteria, and terminology in `docs/`.
  - Stand up repository structure, environment bootstrap scripts, and quality gates.
  - Collect key literature on ctDNA gradients and hemodynamics; log parameters and uncertainties.
- **Week 2 – Simulation Prototype**
  - Implement a deterministic two-compartment blood dilution model under `/simulation`.
  - Create synthetic shedding scenarios and visualize gradients in `/analysis`.
  - Capture validation strategy and test harness needs in `/tests`.
- **Week 3 – Stochastic & Sensitivity Extensions**
  - Introduce stochastic shedding (Monte Carlo) and sensitivity sweeps.
  - Define metadata schema for synthetic datasets in `/datasets`.
  - Align simulation outputs with features needed for weak-signal ML.
- **Week 4 – ML Spike & Documentation**
  - Build a baseline weak-signal detector notebook in `/notebooks`.
  - Document physics-informed feature engineering and evaluation metrics.
  - Review reproducibility checklist and update collaboration brief for targeted outreach.

## Immediate Next Moves
- Scaffold the repository directories with `README` guides and TODOs for each domain (`/simulation`, `/analysis`, `/datasets`, `/docs`, `/notebooks`, `/tests`).
- Create `docs/research-notes.md` to log literature, parameter sources, and open biology questions.
- Draft `docs/collaboration-brief.md` capturing collaboration posture, expectations, and validation workflows.
- Configure Python environment and CI plan outlining linting, testing, and reproducibility guardrails.

## Repository Structure
/simulation - tumor growth, shedding, and blood transport models
/analysis - signal plots and machine learning experiments
/datasets - synthetic and public dataset references
/docs - research notes and technical specifications
/notebooks - exploratory research notebooks
/tests - unit tests for reproducibility


## Tools and Stack
- Python, NumPy, SciPy, pandas
- scikit-learn for machine learning baselines
- Matplotlib or Plotly for visualization
- PyTorch (optional, later development phase)
- GitHub Actions for code quality automation and reproducibility

## Collaboration
This is an independent research project. Collaboration is possible with scientists, engineers, and clinicians who share interest in early cancer detection. The project is focused on quiet, selective research partnerships rather than open public contribution.

## Ethics and Scope
- Research purpose only
- No clinical claims
- Transparent methods and reproducibility are priorities
- All work follows responsible research intent

## Project Lead
Independent AI Researcher
