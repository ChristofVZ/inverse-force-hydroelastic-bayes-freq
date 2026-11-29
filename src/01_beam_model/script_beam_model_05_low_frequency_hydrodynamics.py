"""
Compute only the missing low-frequency radiation coefficients.

Place this file beside script_beam_model_05_hydrodynamics.py and run it from
anywhere inside the repository.

It reads the existing production hydrodynamic-coefficient file to determine
its current lower cutoff, solves frequencies from OMEGA_MIN up to just below
that cutoff, and writes a separate extension MAT file. It does not overwrite
any existing result.
"""

from __future__ import annotations

import argparse
import importlib.util
from pathlib import Path

import numpy as np


def load_original_script(script_path: Path):
    """Load the existing Script 05 so this extension uses identical routines."""
    spec = importlib.util.spec_from_file_location("beam_model_script05", script_path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Could not import {script_path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def powerlaw_grid(omega_min: float, omega_max: float, n: int, exponent: float) -> np.ndarray:
    """Grid omega = omega_min + (omega_max-omega_min)*x**exponent."""
    if omega_min <= 0:
        raise ValueError("omega_min must be positive.")
    if omega_max <= omega_min:
        raise ValueError("omega_max must be greater than omega_min.")
    if n < 2:
        raise ValueError("At least two frequencies are required.")
    if exponent <= 0:
        raise ValueError("Grid exponent must be positive.")

    x = np.linspace(0.0, 1.0, n)
    return omega_min + (omega_max - omega_min) * x**exponent


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compute a low-frequency extension of the radiation coefficients."
    )
    parser.add_argument(
        "--omega-min",
        type=float,
        default=1.0e-3,
        help="Lowest angular frequency in rad/s. Default: 1e-3.",
    )
    parser.add_argument(
        "--n-frequencies",
        type=int,
        default=20,
        help="Number of low-frequency solve points. Default: 10.",
    )
    parser.add_argument(
        "--grid-exponent",
        type=float,
        default=2.0,
        help="Power-law exponent; values >1 give more points near omega_min. Default: 2.",
    )
    parser.add_argument(
        "--old-hydro-file",
        default="data_beam_model_05_hydrodynamic_coefficients.mat",
        help="Existing Script 05 output inside data/01_beam_model.",
    )
    parser.add_argument(
        "--mesh-modes-file",
        default="data_beam_model_04a_generate_mesh_and_interpolate_modes.mat",
        help="Existing Script 04a mesh/modes file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--output",
        default="data_beam_model_05_hydrodynamic_coefficients_low_frequency.mat",
        help="Output extension MAT file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--no-lid",
        action="store_true",
        help="Solve without the optional interior lid.",
    )
    parser.add_argument(
        "--max-modes",
        type=int,
        default=None,
        help="Debug only: solve the first N modes.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    this_script = Path(__file__).resolve()
    original_script_path = this_script.with_name("script_beam_model_05_hydrodynamics.py")
    if not original_script_path.is_file():
        raise FileNotFoundError(
            "Place this script beside script_beam_model_05_hydrodynamics.py. "
            f"Missing: {original_script_path}"
        )

    original = load_original_script(original_script_path)
    repo_root = original.REPO_ROOT
    data_beam = original.get_data_beam_dir(repo_root)

    old_hydro_path = data_beam / args.old_hydro_file
    mesh_modes_path = data_beam / args.mesh_modes_file
    output_path = data_beam / args.output

    old_mat = original._loadmat_any(old_hydro_path)
    if "hydrodynamic_coefficients" not in old_mat:
        raise KeyError(f"hydrodynamic_coefficients not found in {old_hydro_path}")

    old_hydro = original._mat_to_py(old_mat["hydrodynamic_coefficients"])
    omega_old = np.asarray(old_hydro["omega"], dtype=float).ravel()
    omega_old = np.sort(omega_old[np.isfinite(omega_old)])
    if omega_old.size == 0:
        raise ValueError("The existing hydrodynamic file contains no valid frequencies.")

    old_cutoff = float(omega_old[0])
    omega_max_new = np.nextafter(old_cutoff, 0.0)
    if args.omega_min >= omega_max_new:
        raise ValueError(
            f"omega-min ({args.omega_min:g}) must be below the old cutoff ({old_cutoff:g})."
        )

    omega_new = powerlaw_grid(
        args.omega_min,
        omega_max_new,
        args.n_frequencies,
        args.grid_exponent,
    )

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
    print("LOW-FREQUENCY RADIATION EXTENSION")
    print("============================================================")
    print(f"Existing hydro file: {old_hydro_path}")
    print(f"Existing cutoff:     {old_cutoff:.8g} rad/s")
    print(f"New solve range:     {omega_new[0]:.8g} .. {omega_new[-1]:.8g} rad/s")
    print(f"New frequencies:     {omega_new.size}")
    print(f"Grid exponent:       {args.grid_exponent:g}")
    print(f"Output file:         {output_path}")
    print("Solving...")

    dataset = original.solve_radiation_dataset(body, omega_new)
    added_mass, radiation_damping = original.radiation_dataset_to_matrices(
        dataset,
        omega_new,
        list(mesh_modes["mode_names"]),
    )

    original.save_hydrodynamic_coefficients(
        output_path,
        omega=omega_new,
        added_mass=added_mass,
        radiation_damping=radiation_damping,
        mesh_modes=mesh_modes,
        source_mesh_modes_mat=mesh_modes_path,
        source_omega_mat=old_hydro_path,
    )

    print("Done.")
    print(f"Wrote: {output_path}")
    print(f"added_mass shape:        {added_mass.shape}")
    print(f"radiation_damping shape: {radiation_damping.shape}")


if __name__ == "__main__":
    main()
