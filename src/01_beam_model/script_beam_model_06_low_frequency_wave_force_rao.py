"""
Compute low-frequency diffraction/excitation coefficients on exactly the same
frequency grid already used for the low-frequency radiation calculation.

Place this file beside:
    script_beam_model_06_wave_force_rao.py

It reads the frequency vector from:
    data_beam_model_05_hydrodynamic_coefficients_low_frequency.mat

and writes a separate low-frequency wave-force file without overwriting the
existing production result.
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np


def load_original_script(script_path: Path):
    """Load the existing Script 06 so this extension uses identical routines."""
    spec = importlib.util.spec_from_file_location("beam_model_script06", script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import {script_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Compute low-frequency diffraction, Froude-Krylov, and excitation "
            "forces using the low-frequency radiation grid."
        )
    )
    parser.add_argument(
        "--frequency-file",
        default="data_beam_model_05_hydrodynamic_coefficients_low_frequency.mat",
        help=(
            "MAT file inside data/01_beam_model containing "
            "hydrodynamic_coefficients.omega."
        ),
    )
    parser.add_argument(
        "--input",
        default="data_beam_model_04a_generate_mesh_and_interpolate_modes.mat",
        help="Script 04a mesh/modes MAT file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--sea-enc-mat",
        default="data_beam_model_01_sea_state_and_encounter.mat",
        help=(
            "Script 01 MAT file used only to obtain the default wave direction "
            "when --wave-direction is omitted."
        ),
    )
    parser.add_argument(
        "--output",
        default="data_beam_model_06_wave_force_rao_low_frequency.mat",
        help="Output MAT file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--wave-direction",
        type=float,
        default=None,
        help="Wave direction [rad]. Defaults to encounter.beta_rad from Script 01.",
    )
    parser.add_argument(
        "--no-lid",
        action="store_true",
        help="Solve without the optional interior lid.",
    )
    parser.add_argument(
        "--max-frequencies",
        type=int,
        default=None,
        help="Debug only: solve the first N frequencies.",
    )
    parser.add_argument(
        "--max-modes",
        type=int,
        default=None,
        help="Debug only: solve the first N modes.",
    )
    parser.add_argument(
        "--rtol",
        type=float,
        default=1e-6,
        help="Relative tolerance for excitation = diffraction + Froude-Krylov.",
    )
    parser.add_argument(
        "--atol",
        type=float,
        default=1e-9,
        help="Absolute tolerance for excitation = diffraction + Froude-Krylov.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    this_script = Path(__file__).resolve()
    original_script_path = this_script.with_name("script_beam_model_06_wave_force_rao.py")
    if not original_script_path.is_file():
        raise FileNotFoundError(
            "Place this script beside script_beam_model_06_wave_force_rao.py. "
            f"Missing: {original_script_path}"
        )

    original = load_original_script(original_script_path)
    data_beam = original.get_data_beam_dir(original.REPO_ROOT)

    frequency_path = data_beam / args.frequency_file
    mesh_modes_path = data_beam / args.input
    sea_enc_path = data_beam / args.sea_enc_mat
    output_path = data_beam / args.output

    frequency_mat = original._loadmat_any(frequency_path)
    if "hydrodynamic_coefficients" not in frequency_mat:
        raise KeyError(
            f"hydrodynamic_coefficients not found in frequency file: {frequency_path}"
        )

    hydro = original._mat_to_py(frequency_mat["hydrodynamic_coefficients"])
    if not isinstance(hydro, dict) or "omega" not in hydro:
        raise KeyError(
            "Expected hydrodynamic_coefficients.omega in "
            f"{frequency_path}"
        )

    omega = np.asarray(hydro["omega"], dtype=float).ravel()
    omega = omega[np.isfinite(omega)]
    omega = np.unique(omega)

    if omega.size == 0:
        raise ValueError(f"No valid frequencies found in {frequency_path}")
    if np.any(omega <= 0.0):
        raise ValueError("The low-frequency grid contains non-positive values.")

    if args.max_frequencies is not None:
        omega = omega[: int(args.max_frequencies)]

    wave_direction_source = "CLI --wave-direction"
    if args.wave_direction is None:
        wave_direction = original.load_default_wave_direction_rad(sea_enc_path)
        wave_direction_source = "encounter.beta_rad"
    else:
        wave_direction = float(args.wave_direction)

    mesh_modes = original.load_fluid_mesh_and_modes(mesh_modes_path)

    if args.max_modes is not None:
        n_keep = int(args.max_modes)
        mesh_modes["fluid_modes"] = mesh_modes["fluid_modes"][:, :, :n_keep]
        mesh_modes["mode_indices"] = mesh_modes["mode_indices"][:n_keep]
        mesh_modes["mode_names"] = mesh_modes["mode_names"][:n_keep]
        mesh_modes["n_modes"] = n_keep

    body = original.body_from_stored_mesh_and_modes(
        mesh_modes,
        use_lid=not args.no_lid,
    )

    print("============================================================")
    print("LOW-FREQUENCY DIFFRACTION / EXCITATION EXTENSION")
    print("============================================================")
    print(f"Frequency source:   {frequency_path}")
    print(f"Mesh/modes source:  {mesh_modes_path}")
    print(f"Output file:        {output_path}")
    print(f"Frequency range:    {omega[0]:.8g} .. {omega[-1]:.8g} rad/s")
    print(f"Number frequencies: {omega.size}")
    print(f"Wave direction:     {wave_direction:.8g} rad ({wave_direction_source})")
    print("Solving...")

    dataset = original.solve_diffraction_dataset(body, omega, wave_direction)
    excitation, diffraction, froude_krylov = original.diffraction_dataset_to_matrices(
        dataset,
        omega,
        list(mesh_modes["mode_names"]),
    )

    max_abs_err, max_rel_err = original.check_excitation_identity(
        excitation,
        diffraction,
        froude_krylov,
        float(args.rtol),
        float(args.atol),
    )

    original.save_wave_force_rao(
        output_path,
        omega=omega,
        wave_direction=wave_direction,
        wave_direction_source=wave_direction_source,
        excitation=excitation,
        diffraction=diffraction,
        froude_krylov=froude_krylov,
        mesh_modes=mesh_modes,
        source_mesh_modes_mat=mesh_modes_path,
        source_omega_mat=frequency_path,
        identity_abs_error=max_abs_err,
        identity_rel_error=max_rel_err,
        rtol=float(args.rtol),
        atol=float(args.atol),
    )

    print("Done.")
    print(f"Wrote: {output_path}")
    print(f"excitation_force_rao shape:     {excitation.shape}")
    print(f"diffraction_force_rao shape:    {diffraction.shape}")
    print(f"froude_krylov_force_rao shape:  {froude_krylov.shape}")


if __name__ == "__main__":
    main()
