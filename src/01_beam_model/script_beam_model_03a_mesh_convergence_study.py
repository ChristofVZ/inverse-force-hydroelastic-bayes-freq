# ============================================================================
"""
Pipeline 1 — Step 03a

File:     script_beam_model_03a_mesh_convergence_study.py
Purpose:  Run a small Capytaine mesh-convergence study before selecting the
          production fluid mesh.

This is NOT the production hydrodynamic solve.

REVISION (Nov 2026):
    - Modes, frequencies and mesh cases can be chosen on the command line.
      Defaults: modes 2,4,6,8 (incl. the hardest, 7-node mode) at
      0.3, 0.7, 1.4, 2.5, 4.4 rad/s (covers the whole wave band).
    - Lid ON by default, as in production. Without a lid, irregular
      frequencies of this cross-section start around 1.3 rad/s and would
      pollute the comparison above that. Use --no-lid to switch it off.
    - Wall-clock time is recorded for every mesh (build + mode interpolation)
      and every frequency (first mode, which builds the BEM matrices, and the
      remaining modes, which reuse them), plus peak memory if psutil is
      installed.
    - Results are saved after every frequency. If the run stops, start the
      same command again: finished mesh/frequency solves are skipped.
    - Output file and field names are unchanged (Script 03b reads them);
      timing fields are added.

What this script does
---------------------
01) Reads mesh-convergence settings from Script 01:
      params.mesh.capytaine.convergence_resolutions
      params.mesh.capytaine.convergence_case_names       optional
      params.mesh.capytaine.convergence_omega_grid
      params.mesh.capytaine.convergence_mode_indices     optional, default 1:4
      params.mesh.capytaine.convergence_mode_names       optional, default mode01..mode04

02) For each candidate mesh:
      - generates the immersed Capytaine cylinder mesh
      - interpolates dry vertical mode shapes onto the mesh faces
      - adds dry modes as modal DOFs
      - solves a limited radiation problem
      - extracts only diagonal added mass and radiation damping

03) Writes ONE MATLAB-readable output file named after this script step:
      data/01_beam_model/data_beam_model_03a_mesh_convergence_study.mat

MAT output contents
-------------------
    convergence.mesh_case_names
    convergence.resolutions
    convergence.omega
    convergence.mode_indices
    convergence.mode_names
    convergence.added_mass_diagonal
    convergence.radiation_damping_diagonal

Array convention
----------------
    added_mass_diagonal[mesh_case, omega, mode]
    radiation_damping_diagonal[mesh_case, omega, mode]

Run order
---------
    01) script_beam_model_01_define_parameters.m
    02) script_beam_model_02_build_fea_model.m
    03a) this script

Run
---
From repository root:

    python .\src\01_beam_model\script_beam_model_03a_mesh_convergence_study.py

Optional:

    python .\src\01_beam_model\script_beam_model_03a_mesh_convergence_study.py --with-lid
    python .\src\01_beam_model\script_beam_model_03a_mesh_convergence_study.py --max-cases 1

Notes
-----
- No NetCDF, no pickle, no raw xarray output.
- Output follows the project convention: one MAT file in data/01_beam_model
  with a name matching the script step.
- By default no lid is generated, because lid generation caused memory spikes
  for refined cylinder meshes. Use --with-lid only if needed.
"""
# ============================================================================

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Tuple

import time

import numpy as np
from scipy.io import loadmat, savemat
import capytaine as cpt

try:
    import psutil
except ImportError:  # peak memory is then not recorded
    psutil = None

from utils.repo_utils import find_repo_root, get_data_beam_dir
from utils.interp_utils import interpolate_vertical_modes_to_mesh


# =============================================================================
# Data structures
# =============================================================================

@dataclass(frozen=True)
class MeshCase:
    name: str
    resolution: Tuple[int, int, int]


# =============================================================================
# MATLAB loading helpers
# =============================================================================

def _mat_to_py(obj: Any) -> Any:
    """Convert scipy.io.loadmat structs/arrays into Python dicts/lists/scalars."""
    if hasattr(obj, "_fieldnames"):
        return {name: _mat_to_py(getattr(obj, name)) for name in obj._fieldnames}

    if isinstance(obj, np.ndarray) and obj.dtype == object:
        if obj.size == 1:
            return _mat_to_py(obj.flat[0])
        return [_mat_to_py(x) for x in obj.flat]

    if isinstance(obj, np.ndarray):
        arr = np.squeeze(obj)
        if arr.shape == ():
            return arr.item()
        return arr

    return obj


def _as_string_list(x: Any) -> List[str]:
    """Convert MATLAB-loaded string/cell/char/object arrays to list[str]."""
    if isinstance(x, str):
        return [x]
    if isinstance(x, bytes):
        return [x.decode("utf-8")]

    arr = np.asarray(x, dtype=object)
    if arr.shape == ():
        return _as_string_list(arr.item())

    out: List[str] = []
    for item in arr.ravel():
        if isinstance(item, bytes):
            s = item.decode("utf-8")
        elif isinstance(item, str):
            s = item
        else:
            sub = np.asarray(item, dtype=object)
            if sub.shape != ():
                flat = sub.ravel().tolist()
                if all(isinstance(a, str) and len(a) == 1 for a in flat):
                    s = "".join(flat)
                else:
                    s = "".join(str(a) for a in flat)
            else:
                s = str(sub.item())
        s = s.strip().replace("'", "").replace('"', "")
        if s:
            out.append(s)
    return out


def _as_resolution_matrix(x: Any) -> np.ndarray:
    arr = np.asarray(x, dtype=int)
    if arr.ndim == 1 and arr.size == 3:
        arr = arr.reshape(1, 3)
    if arr.ndim != 2 or arr.shape[1] != 3:
        raise ValueError(f"Expected an N x 3 resolution matrix, got shape {arr.shape}")
    return arr


def load_policy(params_mat: Path) -> tuple[dict, List[MeshCase], np.ndarray, np.ndarray, List[str]]:
    """Load geometry, mesh cases, omega grid, and dry mode indices from Script 01."""
    if not params_mat.exists():
        raise FileNotFoundError(f"Missing Script 01 output: {params_mat}")

    md = loadmat(params_mat, squeeze_me=True, struct_as_record=False)
    if "params" not in md:
        raise KeyError(f"'params' not found in {params_mat}")

    params = _mat_to_py(md["params"])

    geom = params["geometry"]
    geometry = {
        "L": float(geom["L"]),
        "R": float(geom["R"]),
        "xn": np.asarray(params["xn"], dtype=float).ravel(),
    }

    capy = params["mesh"]["capytaine"]
    resolutions = _as_resolution_matrix(capy["convergence_resolutions"])

    if "convergence_case_names" in capy:
        names = _as_string_list(capy["convergence_case_names"])
    else:
        names = [f"mesh{i+1}" for i in range(resolutions.shape[0])]
    if len(names) != resolutions.shape[0]:
        names = [f"mesh{i+1}" for i in range(resolutions.shape[0])]

    mesh_cases = [
        MeshCase(name=names[i], resolution=tuple(int(v) for v in resolutions[i, :]))
        for i in range(resolutions.shape[0])
    ]

    if "convergence_omega_grid" in capy:
        omega_grid = np.asarray(capy["convergence_omega_grid"], dtype=float).ravel()
    else:
        cfg = capy.get("cfg", {})
        omega_grid = np.linspace(
            float(cfg.get("convergence_omega_min", 0.2)),
            float(cfg.get("convergence_omega_max", 2.0)),
            int(cfg.get("convergence_n_omega", 10)),
        )

    # Neutral dry mode policy. No physical names are assumed here.
    if "convergence_mode_indices" in capy:
        mode_indices = np.asarray(capy["convergence_mode_indices"], dtype=int).ravel()
    else:
        mode_indices = np.arange(1, 5, dtype=int)

    if "convergence_mode_names" in capy:
        mode_names = _as_string_list(capy["convergence_mode_names"])
    else:
        mode_names = [f"mode{i:02d}" for i in mode_indices]
    if len(mode_names) != len(mode_indices):
        mode_names = [f"mode{i:02d}" for i in mode_indices]

    return geometry, mesh_cases, omega_grid, mode_indices, mode_names


def load_modal(modal_mat: Path) -> dict:
    """Load modal.Phi from Script 02 output, supporting MATLAB v7 and v7.3."""
    if not modal_mat.exists():
        raise FileNotFoundError(
            f"Missing modal file: {modal_mat}\n"
            "Run Script 02 first, or update --modal-file."
        )

    try:
        md = loadmat(modal_mat, squeeze_me=True, struct_as_record=False)
        # Possible structures: modal.Phi or fea.modal.Phi
        if "modal" in md:
            modal = _mat_to_py(md["modal"])
            Phi = modal["Phi"]
        elif "fea" in md:
            fea = _mat_to_py(md["fea"])
            Phi = fea["modal"]["Phi"]
        else:
            raise KeyError(f"Could not find 'modal' or 'fea' in {modal_mat}. Keys: {list(md.keys())}")
        return {"Phi": np.asarray(Phi, dtype=float)}
    except NotImplementedError:
        pass

    import h5py

    with h5py.File(modal_mat, "r") as h5:
        if "fea" in h5 and "modal" in h5["fea"] and "Phi" in h5["fea"]["modal"]:
            Phi = np.array(h5["fea"]["modal"]["Phi"])
        elif "modal" in h5 and "Phi" in h5["modal"]:
            Phi = np.array(h5["modal"]["Phi"])
        else:
            raise KeyError(
                f"Could not find modal.Phi in v7.3 file {modal_mat}. "
                f"Top-level keys: {list(h5.keys())}"
            )

    Phi = np.asarray(Phi, dtype=float)
    if Phi.shape[0] < Phi.shape[1]:
        Phi = Phi.T
    return {"Phi": Phi}


# =============================================================================
# Mesh and DOF helpers
# =============================================================================

def build_body(length: float, radius: float, resolution: Tuple[int, int, int], *, with_lid: bool) -> cpt.FloatingBody:
    """Build immersed Capytaine body for a candidate cylinder mesh."""
    mesh = cpt.mesh_horizontal_cylinder(
        length=length,
        radius=radius,
        center=(0.0, 0.0, 0.0),
        resolution=resolution,
    )

    if with_lid:
        lid_mesh = mesh.generate_lid()
        body = cpt.FloatingBody(
            mesh=mesh,
            lid_mesh=lid_mesh,
            center_of_mass=(0.0, 0.0, 0.0),
        ).immersed_part()
    else:
        body = cpt.FloatingBody(mesh=mesh, center_of_mass=(0.0, 0.0, 0.0)).immersed_part()

    return body


def add_modal_dofs(
    body: cpt.FloatingBody,
    geometry: dict,
    modal: dict,
    mode_indices: np.ndarray,
    mode_names: List[str],
) -> cpt.FloatingBody:
    """Add selected dry vertical modes as Capytaine modal DOFs."""
    vertices = np.asarray(body.mesh.vertices, dtype=float)
    faces = np.asarray(body.mesh.faces, dtype=int)

    Phi_f = interpolate_vertical_modes_to_mesh(
        x_beam_nodes=np.asarray(geometry["xn"], dtype=float).ravel(),
        Phi=np.asarray(modal["Phi"], dtype=float),
        vertices=vertices,
        faces=faces,
    )

    for mode_idx_1based, name in zip(mode_indices, mode_names):
        j = int(mode_idx_1based) - 1
        if j < 0 or j >= Phi_f.shape[2]:
            raise ValueError(f"Requested mode {mode_idx_1based}, but only {Phi_f.shape[2]} modes exist.")

        dof = Phi_f[:, :, j].copy()
        # max_abs = np.max(np.abs(dof[:, 2]))
        # if max_abs > 0:
        #     dof = dof / max_abs

        body.dofs[str(name)] = dof

    if not body.dofs:
        raise ValueError("No modal DOFs were added. Check convergence_mode_indices in Script 01.")

    return body


# =============================================================================
# Capytaine solve and CSV extraction
# =============================================================================

def solve_radiation_dataset(body: cpt.FloatingBody, omega_grid: np.ndarray):
    """Solve all radiation problems for the body's modal DOFs on the given omega grid."""
    solver = cpt.BEMSolver()
    problems = []
    for omega in omega_grid:
        for dof_name in body.dofs.keys():
            problems.append(cpt.RadiationProblem(body=body, omega=float(omega), radiating_dof=dof_name))

    results = [solver.solve(problem) for problem in problems]
    return cpt.assemble_dataset(results)


def extract_diagonal_coefficients(
    ds: Any,
    mode_names: List[str],
    omega_grid: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Extract diagonal added mass and radiation damping for one mesh case.

    Returns
    -------
    A_diag, B_diag : np.ndarray
        Arrays with shape (N_omega, N_modes).
    """
    n_omega = len(omega_grid)
    n_modes = len(mode_names)
    A_diag = np.full((n_omega, n_modes), np.nan, dtype=float)
    B_diag = np.full((n_omega, n_modes), np.nan, dtype=float)

    for im, mode_name in enumerate(mode_names):
        for iw, omega in enumerate(omega_grid):
            A = ds["added_mass"].sel(
                omega=float(omega),
                radiating_dof=str(mode_name),
                influenced_dof=str(mode_name),
            ).values
            B = ds["radiation_damping"].sel(
                omega=float(omega),
                radiating_dof=str(mode_name),
                influenced_dof=str(mode_name),
            ).values

            A_diag[iw, im] = float(np.asarray(A).squeeze())
            B_diag[iw, im] = float(np.asarray(B).squeeze())

    return A_diag, B_diag


def save_convergence_mat(
    out_mat: Path,
    mesh_cases: List[MeshCase],
    omega_grid: np.ndarray,
    mode_indices: np.ndarray,
    mode_names: List[str],
    added_mass_diagonal: np.ndarray,
    radiation_damping_diagonal: np.ndarray,
    *,
    with_lid: bool,
    geometry: dict,
    timing: dict | None = None,
) -> None:
    """Save convergence-study results in a MATLAB-friendly MAT file."""
    resolutions = np.asarray([case.resolution for case in mesh_cases], dtype=np.int64)
    mesh_case_names = np.asarray([case.name for case in mesh_cases], dtype=object)
    mode_names_arr = np.asarray([str(name) for name in mode_names], dtype=object)

    convergence = {
        "description": "Script 03a mesh convergence study; diagonal radiation coefficients only.",
        "array_order": "mesh_case, omega, mode",
        "mesh_case_names": mesh_case_names,
        "resolutions": resolutions,
        "omega": np.asarray(omega_grid, dtype=float).ravel(),
        "mode_indices": np.asarray(mode_indices, dtype=np.int64).ravel(),
        "mode_names": mode_names_arr,
        "added_mass_diagonal": np.asarray(added_mass_diagonal, dtype=float),
        "radiation_damping_diagonal": np.asarray(radiation_damping_diagonal, dtype=float),
        "with_lid": bool(with_lid),
        "geometry_L": float(geometry["L"]),
        "geometry_R": float(geometry["R"]),
        "capytaine_version": getattr(cpt, "__version__", "unknown"),
    }
    if timing is not None:
        convergence.update(timing)

    savemat(out_mat, {"convergence": convergence}, do_compression=True)


# =============================================================================
# CLI and main
# =============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Capytaine mesh-convergence study with timing; saves one MAT file.")
    parser.add_argument("--modes", default="2,4,6,8",
                        help="1-based dry mode indices to compare. Default: 2,4,6,8.")
    parser.add_argument("--omega", default="0.3,0.7,1.4,2.5,4.4",
                        help="Frequencies [rad/s]. Default covers the wave band 0.3-4.4 rad/s.")
    parser.add_argument("--cases", default=None,
                        help="1-based mesh cases from Script 01, e.g. 1,2,3 (default: all four).")
    parser.add_argument("--no-lid", action="store_true",
                        help="Solve without a lid (production uses a lid).")
    parser.add_argument("--with-lid", action="store_true",
                        help="Kept for compatibility; the lid is now on by default.")
    parser.add_argument("--modal-file", default="data_beam_model_02_fea_model.mat",
                        help="Name of Script 02 MAT file inside data/01_beam_model.")
    return parser.parse_args()


def _rss_gb() -> float:
    if psutil is None:
        return float("nan")
    return psutil.Process().memory_info().rss / 1e9


def main() -> None:
    args = parse_args()

    repo_root = find_repo_root(Path(__file__))
    data_beam = get_data_beam_dir(repo_root)

    params_mat = data_beam / "data_beam_model_01_beam_parameters.mat"
    modal_mat = data_beam / args.modal_file
    out_mat = data_beam / "data_beam_model_03a_mesh_convergence_study.mat"

    geometry, mesh_cases, _, _, _ = load_policy(params_mat)
    modal = load_modal(modal_mat)

    if args.cases:
        idx = [int(c) - 1 for c in args.cases.split(",") if c.strip()]
        mesh_cases = [mesh_cases[i] for i in idx]
    mode_indices = np.array([int(m) for m in args.modes.split(",") if m.strip()], dtype=int)
    mode_names = [f"mode{i:02d}" for i in mode_indices]
    omega_grid = np.array([float(w) for w in args.omega.split(",") if w.strip()], dtype=float)
    with_lid = not args.no_lid

    print("============================================================")
    print("SCRIPT 03a: mesh convergence study (with timing)")
    print("============================================================")
    print(f"Geometry: L={geometry['L']} m, R={geometry['R']} m")
    print(f"Meshes:   {[c.resolution for c in mesh_cases]}")
    print(f"Modes:    {mode_indices.tolist()}")
    print(f"Omega:    {omega_grid.tolist()} rad/s")
    print(f"With lid: {with_lid}")
    print(f"Output:   {out_mat}")

    n_cases, n_omega, n_modes = len(mesh_cases), len(omega_grid), len(mode_names)
    added_mass_diagonal = np.full((n_cases, n_omega, n_modes), np.nan, dtype=float)
    radiation_damping_diagonal = np.full((n_cases, n_omega, n_modes), np.nan, dtype=float)
    n_faces = np.zeros(n_cases, dtype=np.int64)
    t_build = np.full(n_cases, np.nan)
    t_freq = np.full((n_cases, n_omega), np.nan)
    t_first = np.full((n_cases, n_omega), np.nan)
    peak_gb = np.full(n_cases, np.nan)

    # Resume: reuse everything already computed in an earlier (interrupted)
    # run with the same meshes, modes and frequencies. Entries that are still
    # NaN are computed; finished ones are skipped.
    if out_mat.exists():
        try:
            old = loadmat(out_mat, squeeze_me=False, struct_as_record=False)["convergence"][0, 0]
            same = (
                np.array_equal(np.atleast_2d(old.resolutions).astype(int),
                               np.asarray([c.resolution for c in mesh_cases], dtype=int))
                and np.allclose(np.ravel(old.omega), omega_grid)
                and np.array_equal(np.ravel(old.mode_indices).astype(int), mode_indices)
                and hasattr(old, "time_per_frequency_s")
            )
            if same:
                shape3 = (n_cases, n_omega, n_modes)
                added_mass_diagonal[:] = np.reshape(old.added_mass_diagonal, shape3)
                radiation_damping_diagonal[:] = np.reshape(old.radiation_damping_diagonal, shape3)
                n_faces[:] = np.ravel(old.n_faces)
                t_build[:] = np.ravel(old.time_mesh_build_s)
                t_freq[:] = np.reshape(old.time_per_frequency_s, (n_cases, n_omega))
                t_first[:] = np.reshape(old.time_first_mode_s, (n_cases, n_omega))
                peak_gb[:] = np.ravel(old.peak_memory_gb)
                n_done = int(np.isfinite(t_freq).sum())
                print(f"Resuming: {n_done} of {n_cases * n_omega} mesh/frequency solves already done.")
            else:
                print("Existing output has different meshes/modes/frequencies: starting fresh "
                      "(the old file will be overwritten).")
        except Exception as exc:  # unreadable or old-format file
            print(f"Could not resume from existing output ({exc}); starting fresh.")

    def timing_fields() -> dict:
        return {
            "n_faces": n_faces,
            "time_mesh_build_s": t_build,
            "time_per_frequency_s": t_freq,
            "time_first_mode_s": t_first,
            "time_other_modes_s": t_freq - t_first,
            "peak_memory_gb": peak_gb,
            "timing_note": "time_per_frequency_s = all modes at one frequency; the first mode "
                           "includes building the BEM matrices, the others reuse them.",
        }

    def save_now() -> None:
        save_convergence_mat(
            out_mat, mesh_cases, omega_grid, mode_indices, mode_names,
            added_mass_diagonal, radiation_damping_diagonal,
            with_lid=with_lid, geometry=geometry, timing=timing_fields(),
        )

    for icase, case in enumerate(mesh_cases):
        print("------------------------------------------------------------")
        print(f"Mesh case: {case.name}, resolution={case.resolution}")
        if np.all(np.isfinite(t_freq[icase])):
            print("  already done, skipped")
            continue

        t0 = time.perf_counter()
        body = build_body(geometry["L"], geometry["R"], case.resolution, with_lid=with_lid)
        body = add_modal_dofs(body, geometry, modal, mode_indices, mode_names)
        t_build[icase] = time.perf_counter() - t0
        n_faces[icase] = body.mesh.nb_faces
        print(f"  immersed mesh faces: {n_faces[icase]}  (build + modes {t_build[icase]:.1f} s)")

        solver = cpt.BEMSolver()
        peak = np.nanmax([peak_gb[icase], _rss_gb()])
        for iw, omega in enumerate(omega_grid):
            if np.isfinite(t_freq[icase, iw]):
                print(f"  omega {omega:5.2f} rad/s: already done, skipped")
                continue
            tw = time.perf_counter()
            results = []
            for k, dof_name in enumerate(body.dofs.keys()):
                tp = time.perf_counter()
                results.append(solver.solve(cpt.RadiationProblem(body=body, omega=float(omega), radiating_dof=dof_name)))
                if k == 0:
                    t_first[icase, iw] = time.perf_counter() - tp
                peak = np.nanmax([peak, _rss_gb()])
            t_freq[icase, iw] = time.perf_counter() - tw

            ds = cpt.assemble_dataset(results)
            A_diag, B_diag = extract_diagonal_coefficients(ds, mode_names, np.array([omega]))
            added_mass_diagonal[icase, iw, :] = A_diag[0]
            radiation_damping_diagonal[icase, iw, :] = B_diag[0]
            print(f"  omega {omega:5.2f} rad/s: {t_freq[icase, iw]:7.1f} s "
                  f"(first mode {t_first[icase, iw]:6.1f} s, other modes {t_freq[icase, iw] - t_first[icase, iw]:6.1f} s)")
            peak_gb[icase] = peak
            # Save after EVERY frequency: an interrupted run resumes from here.
            save_now()

    print("------------------------------------------------------------")
    print("mesh            faces   mean s/frequency   peak GB")
    for icase, case in enumerate(mesh_cases):
        print(f"{str(case.resolution):14s} {n_faces[icase]:6d} {np.nanmean(t_freq[icase]):12.1f} {peak_gb[icase]:12.1f}")
    print(f"Wrote mesh-convergence MAT file: {out_mat}")
    print("Next: run script_beam_model_03b_mesh_convergence_plot.m")


if __name__ == "__main__":
    main()
