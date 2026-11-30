# Directional wave spectrum estimation from hydroelastic responses

Code for the article

> C. Van Zijl, J. Jovanova, A. Grammatikopoulos. *Directional wave spectrum
> estimation from hydroelastic responses with smoothness priors and
> frequency-adaptive regularisation.* Probabilistic Engineering Mechanics
> (submitted).

The code builds a hydroelastic model of a flexible floating beam, simulates
the measured response cross-spectra of eight vertical accelerometers in
directional seas, and estimates the directional wave spectrum from them with
batch Tikhonov estimators and a sequential Bayesian estimator (Kalman filter
and Rauch–Tung–Striebel smoother over frequency). The smoothing parameter of
the sequential estimator is chosen per frequency line by covariance matching
(aCM). The scripts reproduce every table and figure of the results section,
the appendices and the supplementary material.

## Requirements

| Part | Software |
| --- | --- |
| Beam model, simulation, estimators, figures | MATLAB R2024b or later; core MATLAB only, no toolboxes |
| Hydrodynamic coefficients and wave excitation | Python 3.12 with Capytaine 3.0.0 (`environment.yml`) |

```
conda env create -f environment.yml
conda activate wave-inverse
```

## Repository layout

```
.project-root.txt                  marker used by the scripts to find the repository root
environment.yml                    Python environment (Capytaine)
src/01_beam_model/                 Pipeline 1: beam, panel mesh, hydrodynamics, forward operator
src/02_solve_forward_problem/      Pipeline 2: simulated records and response cross-spectra
src/03_solve_inverse_problem/      Pipeline 3: inverse cases, estimators, tables and figures
    solvers/                       estimator functions (added to the path by the scripts)
data/                              intermediate results of each pipeline (created, not tracked)
manuscript/figures/, tables/       every figure and table of the article (created, not tracked)
diagnostics/                       quick-look check plots of each pipeline (created, not tracked)
```

Intermediate results go to `data/<pipeline>/`. Every figure and table of
the article, from whichever pipeline, goes to `manuscript/figures/` and
`manuscript/tables/`; these two folders can be copied to the LaTeX project
as they are.

## Running the pipelines

Run the scripts of each folder in ascending numerical order, from inside that
folder. Each script states its inputs and outputs in its header.

1. **Pipeline 1, beam model** (`src/01_beam_model/`, see its README):
   parameters and dry finite-element model (MATLAB 01–02), panel mesh and
   modes on the wetted surface (Python 03a–04a, MATLAB 03b–04b),
   radiation, diffraction and hydrostatics with Capytaine (Python 05–07,
   including `06b_wave_force_rao_directional.py`, which can be resumed after
   an interruption), synthesis of the directional wave-force RAOs and the
   forward operator (MATLAB 08–10), wet natural frequencies (11, Table 4 and
   Table S3) and the model figure (12, Fig. 5b, c).
2. **Pipeline 2, simulated measurements** (`src/02_solve_forward_problem/`):
   settings (01), sensor configurations (02), and the time-domain records
   with their Welch cross-spectra (03). Ten records are simulated per
   setting with seed `12345 + 1000 r + U` for record `r` and speed `U`.
3. **Pipeline 3, inverse problem** (`src/03_solve_inverse_problem/`):

| Script | Purpose | Paper output |
| --- | --- | --- |
| `01_define_settings` | estimator and selection settings | — |
| `02_define_cases` | the parameter settings of the studies, ten records each | — |
| `03_solve_cases` | all estimators and selection strategies for every record (restartable: finished cases are skipped) | — |
| `04_collect_results` | one catalogue of errors and bulk parameters | — |
| `05_build_manuscript_outputs` | figures and the sea-state table | Figs. 6–13, Table 7, Figs. S1–S3, Table S4 |
| `06_revision_tables` | tables | Tables 3, 5, 6, 8, 9, A.1, B.1, S1, S2; Fig. A.2 |
| `07_timing_study` | computation time and memory | Table A.2 |
| `check_ml_pseudo_rows` | joint versus conditional marginal likelihood (Section 3.3) | numbers in the text |

`solvers/test_equivalence_tik1_sbe.m` checks the equivalence of the batch and
sequential estimators on a small random problem:

```matlab
cd src/03_solve_inverse_problem
addpath('solvers')
report = test_equivalence_tik1_sbe()
```

Figures 1–4 and Fig. 5a of the article are drawn in LaTeX and are not
produced by these scripts.

## Run time

The directional Capytaine run of Pipeline 1 and Script 03 of Pipeline 3 are
the expensive steps; both can be interrupted and restarted, and continue
where they stopped. Hardware and timing details are given in Section 4.5 and
Appendix A of the article.

## Data

The generated data (`data/`) are not part of this repository. The archived
data and this code release are available at 4TU.ResearchData:
[DOI to be added]. All data can also be regenerated with the scripts.

## Citation and licence

Please cite the article above when using this code (see `CITATION.cff`).
The code is released under the MIT licence (`LICENSE`).
