# ============================================================================
"""
Shared utilities for Pipeline 1 Capytaine hydrodynamics scripts.

Intended location in the repository:
    src/01_beam_model/utils/hydro_utils.py

Used by:
    script_beam_model_03a_mesh_convergence_values.py
    script_beam_model_04_hydro_coefficients.py
"""
# ============================================================================

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Tuple

import numpy as np
import capytaine as cpt
from scipy.io import loadmat

from utils.interp_utils import interpolate_vertical_modes_to_mesh


@dataclass(frozen=True)
class MeshCase:
    name: str
    resolution: Tuple[int, int, int]
    with_lid: bool = False


def mat_to_py(obj: Any) -> Any:
    """Convert scipy.io.loadmat structs/arrays into Python dicts/lists/scalars."""
    if hasattr(obj, "_fieldnames"):
        return {name: mat_to_py(getattr(obj, name)) for name in obj._fieldnames}

    if isinstance(obj, np.ndarray) and obj.dtype == object:
        if obj.size == 1:
            return mat_to_py(obj.flat[0])
        return [mat_to_py(x) for x in obj.flat]

    if isinstance(obj, np.ndarray):
        arr = np.squeeze(obj)
        if arr.shape == ():
            return arr.item()
        return arr

    return obj


def as_string_list(x: Any) -> List[str]:
    """Convert MATLAB-loaded string/cell/char/object arrays to list[str]."""
    if isinstance(x, str):
        return [x]
    if isinstance(x, bytes):
        return [x.decode("utf-8")]

    arr = np.asarray(x, dtype=object)
    if arr.shape == ():
        return as_string_list(arr.item())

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


def as_bool(x: Any) -> bool:
    """Robustly convert MATLAB-loaded logical/numeric/string scalar to bool."""
    if isinstance(x, str):
        return x.strip().lower() in {"true", "1", "yes", "y"}
    arr = np.asarray(x).squeeze()
    if arr.shape == ():
        return bool(arr.item())
    return bool(arr.flat[0])


def as_resolution(x: Any) -> Tuple[int, int, int]:
    arr = np.asarray(x, dtype=int).ravel()
    if arr.size != 3:
        raise ValueError(f"Expected resolution [nr ntheta nx], got shape {np.asarray(x).shape}")
    return tuple(int(v) for v in arr)


def load_params_geometry(params_mat: Path) -> Dict[str, Any]:
    """Load geometry needed by the hydrodynamics scripts from Script 01 output."""
    if not params_mat.exists():
        raise FileNotFoundError(f"Missing Script 01 parameters file: {params_mat}")

    md = loadmat(params_mat, squeeze_me=True, struct_as_record=False)
    if "params" not in md:
        raise KeyError(f"'params' not found in {params_mat}. Keys: {list(md.keys())}")

    params = mat_to_py(md["params"])
    geom = params["geometry"]

    return {
        "L": float(geom["L"]),
        "R": float(geom["R"]),
        "xn": np.asarray(params["xn"], dtype=float).ravel(),
        "params": params,
    }


def load_frequency_grid(sea_enc_mat: Path, *, field: str = "omega_rad_solve_grid") -> np.ndarray:
    """Load the production hydrodynamic frequency grid from Script 01 sea/encounter output."""
    if not sea_enc_mat.exists():
        raise FileNotFoundError(f"Missing Script 01 sea/encounter file: {sea_enc_mat}")

    md = loadmat(sea_enc_mat, squeeze_me=True, struct_as_record=False)

    if "freq" in md:
        freq = mat_to_py(md["freq"])
        if field in freq:
            return np.asarray(freq[field], dtype=float).ravel()

    if "encounter" in md:
        encounter = mat_to_py(md["encounter"])
        if "freq" in encounter and field in encounter["freq"]:
            return np.asarray(encounter["freq"][field], dtype=float).ravel()

    raise KeyError(f"Could not find freq.{field} in {sea_enc_mat}")


def load_selected_mesh(
    selected_mat: Path,
    params_mat: Path,
    *,
    default_resolution: Tuple[int, int, int] = (30, 50, 500),
    default_with_lid: bool = True,
) -> MeshCase:
    """
    Load production mesh selected by Script 03c.

    Fallback order:
      1. data_beam_model_03c_selected_mesh.mat: selected.resolution/with_lid/case_name
      2. Script 01 params.mesh.capytaine.active_resolution/active_case_name
      3. hardcoded safe default
    """
    if selected_mat.exists():
        md = loadmat(selected_mat, squeeze_me=True, struct_as_record=False)
        if "selected" not in md:
            raise KeyError(f"'selected' not found in {selected_mat}. Keys: {list(md.keys())}")
        selected = mat_to_py(md["selected"])
        resolution = as_resolution(selected["resolution"])
        with_lid = as_bool(selected.get("with_lid", default_with_lid))
        case_name = str(selected.get("case_name", "selected"))
        return MeshCase(name=case_name, resolution=resolution, with_lid=with_lid)

    if params_mat.exists():
        geometry = load_params_geometry(params_mat)
        params = geometry["params"]
        try:
            capy = params["mesh"]["capytaine"]
            resolution = as_resolution(capy.get("active_resolution", capy.get("resolution")))
            case_name = str(capy.get("active_case_name", "active"))
            return MeshCase(name=case_name, resolution=resolution, with_lid=default_with_lid)
        except Exception:
            pass

    return MeshCase(name="fallback", resolution=default_resolution, with_lid=default_with_lid)


def load_modal(modal_mat: Path) -> Dict[str, np.ndarray]:
    """Load modal.Phi from Script 02 output, supporting MATLAB v7 and v7.3."""
    if not modal_mat.exists():
        raise FileNotFoundError(
            f"Missing modal file: {modal_mat}\n"
            "Run Script 02 first, or update --modal-file."
        )

    try:
        md = loadmat(modal_mat, squeeze_me=True, struct_as_record=False)
        if "modal" in md:
            modal = mat_to_py(md["modal"])
            Phi = modal["Phi"]
        elif "fea" in md:
            fea = mat_to_py(md["fea"])
            Phi = fea["modal"]["Phi"]
        else:
            raise KeyError(f"Could not find 'modal' or 'fea' in {modal_mat}. Keys: {list(md.keys())}")
        Phi = np.asarray(Phi, dtype=float)
    except NotImplementedError:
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

    # h5py reads MATLAB arrays transposed relative to scipy.io.loadmat in some cases.
    if Phi.shape[0] < Phi.shape[1]:
        Phi = Phi.T

    return {"Phi": Phi}


def mode_indices_and_names_for_all_modes(modal: Dict[str, np.ndarray]) -> Tuple[np.ndarray, List[str]]:
    """Return 1-based mode indices and neutral names for every dry mode in Phi."""
    n_modes = int(np.asarray(modal["Phi"]).shape[1])
    mode_indices = np.arange(1, n_modes + 1, dtype=int)
    mode_names = [f"mode{i:02d}" for i in mode_indices]
    return mode_indices, mode_names


def build_body(length: float, radius: float, resolution: Tuple[int, int, int], *, with_lid: bool) -> cpt.FloatingBody:
    """Build an immersed Capytaine horizontal-cylinder body."""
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


def interpolate_modes_to_body(
    body: cpt.FloatingBody,
    geometry: Dict[str, Any],
    modal: Dict[str, np.ndarray],
) -> np.ndarray:
    """Interpolate all dry vertical modes to the faces of a Capytaine body."""
    return interpolate_vertical_modes_to_mesh(
        x_beam_nodes=np.asarray(geometry["xn"], dtype=float).ravel(),
        Phi=np.asarray(modal["Phi"], dtype=float),
        vertices=np.asarray(body.mesh.vertices, dtype=float),
        faces=np.asarray(body.mesh.faces, dtype=int),
    )


def add_modal_dofs(
    body: cpt.FloatingBody,
    geometry: Dict[str, Any],
    modal: Dict[str, np.ndarray],
    mode_indices: Iterable[int],
    mode_names: Iterable[str],
) -> Tuple[cpt.FloatingBody, np.ndarray]:
    """Add selected dry vertical modes as Capytaine modal DOFs."""
    Phi_f = interpolate_modes_to_body(body, geometry, modal)

    for mode_idx_1based, name in zip(mode_indices, mode_names):
        j = int(mode_idx_1based) - 1
        if j < 0 or j >= Phi_f.shape[2]:
            raise ValueError(f"Requested mode {mode_idx_1based}, but only {Phi_f.shape[2]} modes exist.")
        body.dofs[str(name)] = Phi_f[:, :, j].copy()

    if not body.dofs:
        raise ValueError("No modal DOFs were added.")

    return body, Phi_f


def solve_radiation_dataset(body: cpt.FloatingBody, omega_grid: np.ndarray):
    """Solve radiation problems for all DOFs on the given omega grid."""
    solver = cpt.BEMSolver()
    problems = [
        cpt.RadiationProblem(body=body, omega=float(omega), radiating_dof=dof_name)
        for omega in np.asarray(omega_grid, dtype=float).ravel()
        for dof_name in body.dofs.keys()
    ]
    results = [solver.solve(problem) for problem in problems]
    return cpt.assemble_dataset(results)


def radiation_dataset_to_long_dataframe(ds: Any):
    """Convert Capytaine added_mass/radiation_damping matrices to a readable long table."""
    import pandas as pd

    rows = []
    omegas = np.asarray(ds.coords["omega"].values, dtype=float).ravel()
    radiating_dofs = [str(x) for x in ds.coords["radiating_dof"].values]
    influenced_dofs = [str(x) for x in ds.coords["influenced_dof"].values]

    for omega in omegas:
        for rdof in radiating_dofs:
            for idof in influenced_dofs:
                A = ds["added_mass"].sel(omega=float(omega), radiating_dof=rdof, influenced_dof=idof).values
                B = ds["radiation_damping"].sel(omega=float(omega), radiating_dof=rdof, influenced_dof=idof).values
                rows.append({
                    "omega": float(omega),
                    "radiating_dof": rdof,
                    "influenced_dof": idof,
                    "added_mass": float(np.asarray(A).squeeze()),
                    "radiation_damping": float(np.asarray(B).squeeze()),
                })

    return pd.DataFrame(rows)
