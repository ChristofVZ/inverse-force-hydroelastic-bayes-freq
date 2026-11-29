# `src/01_beam_model/`

## Purpose

This directory generates the coupled hydroelastic beam model used by all subsequent pipeline stages. It combines:

- Structural (dry) beam modal model
- Fluid mesh generation and modal interpolation onto the fluid mesh
- Frequency-domain hydrodynamics (radiation/diffraction)
- Wave excitation modelling via **excitation force RAOs** and a **user-defined wave amplitude specification** (stored as part of the sea state)

All downstream stages (`02_solve_forward_problem/` and `03_solve_inverse_problem/`) depend on the artifacts produced here.

---

## Computational Role in Pipeline

**Pipeline stage 1 (model generation).**  
Scripts are explicit and sequential. Outputs are written to `data/01_beam_model/` as multiple artifacts (`.mat` and `.h5`).

Python scripts in this directory are part of the model generation workflow (mesh and hydrodynamics). They are executed explicitly (no automation framework).

---

## Script Naming and Execution Order

Scripts follow the convention:

- `script_beam_model_XX_<description>.m` (MATLAB)
- `script_beam_model_XX_<description>.py` (Python)

They must be executed **in ascending numerical order**.

Helper functions required by the MATLAB and Python scripts are located in the `utils/` subdirectory of this folder. These utilities are stage-local and are imported or added to the path explicitly within the corresponding scripts.

---

## Inputs and Outputs (by script)

All outputs below are written under:

- `data/01_beam_model/`

### 01 — Define parameters, axes, and wave amplitude specification (MATLAB)

Defines beam parameters, time/frequency axes, and the **sea state / encounter definition** used downstream.  
The wave input is stored here as part of `sea_state` (e.g., unit line amplitudes in Option A, or amplitudes derived from a PSD in Option B).

**Inputs:** none (pure parameter definition)

**Outputs (MAT):**
- `data_beam_model_01_beam_parameters.mat`
- `data_beam_model_01_time_frequency_axis.mat`
- `data_beam_model_01_sea_state_and_encounter.mat`

### 02 — Build dry FE/modal model (MATLAB)

**Inputs (MAT):**
- `data_beam_model_01_beam_parameters.mat`

**Outputs (MAT):**
- `data_beam_model_02_fea_model.mat`

### 03 — Generate 3D fluid mesh (Python)

**Inputs (MAT):**
- `data_beam_model_01_beam_parameters.mat`

**Outputs (HDF5):**
- `data_beam_model_03_fluid_mesh.h5`

### 04 — Interpolate dry modes to fluid mesh (MATLAB)

**Inputs:**
- `data_beam_model_02_fea_model.mat`
- `data_beam_model_03_fluid_mesh.h5`

**Outputs (HDF5):**
- `data_beam_model_04_fluid_modes.h5`

### 05 — Compute hydrodynamic coefficients (Python)

**Inputs:**
- `data_beam_model_01_time_frequency_axis.mat`
- `data_beam_model_03_fluid_mesh.h5`
- `data_beam_model_04_fluid_modes.h5`

**Outputs (HDF5):**
- `data_beam_model_05_hydrodynamic_coefficients.h5`

### 06 — Compute excitation force RAOs (Python)

**Inputs:**
- `data_beam_model_03_fluid_mesh.h5`
- `data_beam_model_04_fluid_modes.h5`
- `data_beam_model_05_hydrodynamic_coefficients.h5`

**Outputs (HDF5):**
- `data_beam_model_06_wave_force_rao.h5`

### 07 — Compute hydrostatic stiffness (Python)

**Inputs:**
- `data_beam_model_03_fluid_mesh.h5`
- `data_beam_model_04_fluid_modes.h5`

**Outputs (HDF5):**
- `data_beam_model_07_hydrostatic_stiffness.h5`

### 08 — Interpolate hydrodynamic coefficients (MATLAB)

**Inputs:**
- `data_beam_model_01_time_frequency_axis.mat`
- `data_beam_model_05_hydrodynamic_coefficients.h5`
- `data_beam_model_07_hydrostatic_stiffness.h5`

**Outputs (MAT):**
- `data_beam_model_08_hydro_coeffs_interp.mat`

### 09 — Interpolate excitation force RAOs (MATLAB)

**Inputs:**
- `data_beam_model_01_time_frequency_axis.mat`
- `data_beam_model_05_hydrodynamic_coefficients.h5`
- `data_beam_model_06_wave_force_rao.h5`

**Outputs (MAT):**
- `data_beam_model_09_wave_force_rao_interp.mat`

### 10 — Compute wave excitation forces from stored wave amplitudes (MATLAB)

Computes the *actual* modal excitation forces by combining the interpolated RAOs (Script 09) with the wave amplitude specification stored in `sea_state` (Script 01). This script **does not define the wave spectrum**; it consumes the already-defined `sea_state` input.

**Inputs (MAT):**
- `data_beam_model_01_sea_state_and_encounter.mat`
- `data_beam_model_09_wave_force_rao_interp.mat`

**Outputs (MAT):**
- `data_beam_model_10_wave_forces.mat`

### 11 — Build forward-model operators (MATLAB)

**Inputs (MAT):**
- `data_beam_model_01_beam_parameters.mat`
- `data_beam_model_01_time_frequency_axis.mat`
- `data_beam_model_02_fea_model.mat`
- `data_beam_model_08_hydro_coeffs_interp.mat`
- `data_beam_model_10_wave_forces.mat` (as configured)

**Outputs (MAT):**
- `data_beam_model_11_forward_model.mat`

### 11 — Dry and wet natural frequencies (MATLAB, `script_beam_model_11_natural_frequencies.m`)

Dry (in vacuo) and wet natural frequencies, the wet ones three ways as a check (coupled added mass, own added mass only, FRF peak), damping ratios, and their change for the inverse-model errors (added mass, stiffness, damping -10/-5/+5/+10 %).

**Inputs:** `data_beam_model_02_fea_model.mat`, `data_beam_model_05_hydrodynamic_coefficients.mat`, `data_beam_model_07_hydrostatic_stiffness.mat`

**Outputs:** `data_beam_model_11_natural_frequencies.mat`; tables `S0_table_natural_frequencies`, `S5_table_model_error_frequencies` (manuscript tables folder); `diagnostics/01_beam_model/natural_frequencies_check.png`

---

## Determinism

This stage is deterministic when executed in the documented order.

No stochastic components are introduced in the beam-model scripts.