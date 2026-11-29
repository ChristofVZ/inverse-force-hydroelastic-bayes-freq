# ============================================================================
"""
Pipeline 1 — Step 03a

File:     script_beam_model_03a_generate_production_mesh_and_modes.py
Purpose:  Generate the selected production Capytaine mesh and interpolate all
          available dry structural modes onto the immersed mesh faces.

This script does NOT run hydrodynamic/radiation/diffraction solves and does
NOT calculate hydrodynamic coefficients.

What this script does
---------------------
01) Reads geometry from Script 01:
      data/01_beam_model/data_beam_model_01_beam_parameters.mat

02) Reads the selected production mesh from Script 03c:
      data/01_beam_model/data_beam_model_03c_selected_mesh.mat

03) Reads the dry modal basis from Script 02:
      data/01_beam_model/data_beam_model_02_fea_model.mat

04) Builds exactly one immersed Capytaine horizontal-cylinder mesh using the
    resolution and lid policy selected by Script 03c.

05) Interpolates every available dry vertical mode onto the mesh faces and
    stores the interpolated fluid/modal DOFs.

Outputs
-------
    data/01_beam_model/data_beam_model_03a_production_mesh_modes/
        production_mesh_and_fluid_modes.mat
        production_mesh_and_fluid_modes.npz

Stored fields
-------------
    vertices                 mesh vertices, shape (n_vertices, 3)
    faces                    mesh faces, Python/Capytaine 0-based indexing
    faces_matlab             mesh faces, MATLAB 1-based indexing
    face_centers             mesh face centers, shape (n_faces, 3)
    face_normals             mesh face normals, shape (n_faces, 3)
    fluid_modes              interpolated modal DOFs, shape (n_faces, 3, n_modes)
    mode_indices             1-based mode numbers, shape (n_modes,)
    mode_names               mode01, mode02, ...
    resolution               selected Capytaine resolution [nr ntheta nx]
    with_lid                 selected lid flag from Script 03c
    case_name                selected mesh case name from Script 03c

Run order
---------
    01) script_beam_model_01_define_parameters.m
    02) script_beam_model_02_build_fea_model.m
    03c) script_beam_model_03c_select_production_mesh.m
    03a) this script

Run
---
From repository root:

    python .\src\01_beam_model\script_beam_model_04a_generate_mesh_and_interpolate_modes.py
"""
# ============================================================================

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, List, Tuple

import numpy as np
import capytaine as cpt
from scipy.io import loadmat, savemat

from utils.repo_utils import find_repo_root, get_data_beam_dir
from utils.interp_utils import interpolate_vertical_modes_to_mesh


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


def _as_bool(x: Any) -> bool:
    """Convert MATLAB-loaded logical/numeric/string values to bool."""
    if isinstance(x, (bool, np.bool_)):
        return bool(x)
    if isinstance(x, (int, float, np.integer, np.floating)):
        return bool(x)
    if isinstance(x, bytes):
        return x.decode("utf-8").strip().lower() in {"true", "1", "yes"}
    if isinstance(x, str):
        return x.strip().lower() in {"true", "1", "yes"}
    arr = np.asarray(x).squeeze()
    if arr.shape == ():
        return _as_bool(arr.item())
    raise ValueError(f"Cannot convert {type(x)} to bool.")


def _as_string(x: Any, default: str = "") -> str:
    """Convert MATLAB-loaded string/cell/char/object values to a Python string."""
    if x is None:
        return default
    if isinstance(x, str):
        return x
    if isinstance(x, bytes):
        return x.decode("utf-8")

    arr = np.asarray(x, dtype=object).squeeze()
    if arr.shape == ():
        return _as_string(arr.item(), default=default)

    flat = arr.ravel().tolist()
    if all(isinstance(a, str) and len(a) == 1 for a in flat):
        return "".join(flat)
    return "".join(str(a) for a in flat)


def load_geometry(params_mat: Path) -> dict:
    """Load geometry and beam-node coordinates from Script 01 output."""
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
        "max_num_modes": None,
    }

    try:
        geometry["max_num_modes"] = int(params["modal"]["max_num_modes"])
    except Exception:
        pass

    return geometry


def load_selected_mesh(selected_mat: Path) -> dict:
    """Load the selected production mesh written by Script 03c."""
    if not selected_mat.exists():
        raise FileNotFoundError(
            f"Missing Script 03c selected mesh file: {selected_mat}\n"
            "Run script_beam_model_03c_select_production_mesh.m first."
        )

    md = loadmat(selected_mat, squeeze_me=True, struct_as_record=False)
    if "selected" not in md:
        raise KeyError(f"'selected' not found in {selected_mat}")

    selected = _mat_to_py(md["selected"])
    resolution = np.asarray(selected["resolution"], dtype=int).ravel()
    if resolution.size != 3:
        raise ValueError(f"Expected selected.resolution to contain 3 values, got {resolution}")

    return {
        "resolution": tuple(int(v) for v in resolution),
        "with_lid": _as_bool(selected.get("with_lid", False)),
        "case_name": _as_string(selected.get("case_name", "production"), default="production"),
        "reason": _as_string(selected.get("reason", ""), default=""),
    }


def load_modal(modal_mat: Path, *, n_beam_nodes: int | None = None) -> dict:
    """Load modal.Phi from Script 02 output, supporting MATLAB v7 and v7.3."""
    if not modal_mat.exists():
        raise FileNotFoundError(
            f"Missing modal file: {modal_mat}\n"
            "Run Script 02 first, or update --modal-file."
        )

    try:
        md = loadmat(modal_mat, squeeze_me=True, struct_as_record=False)
        if "modal" in md:
            modal = _mat_to_py(md["modal"])
            Phi = modal["Phi"]
        elif "fea" in md:
            fea = _mat_to_py(md["fea"])
            Phi = fea["modal"]["Phi"]
        else:
            raise KeyError(f"Could not find 'modal' or 'fea' in {modal_mat}. Keys: {list(md.keys())}")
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

    # Make orientation explicit where possible.  The interpolation utility expects
    # one beam-node coordinate row per structural node and one column per mode.
    if n_beam_nodes is not None:
        if Phi.shape[0] == n_beam_nodes:
            pass
        elif Phi.shape[1] == n_beam_nodes:
            Phi = Phi.T
        elif Phi.shape[0] < Phi.shape[1]:
            Phi = Phi.T
    elif Phi.shape[0] < Phi.shape[1]:
        Phi = Phi.T

    return {"Phi": Phi}


# =============================================================================
# Mesh and mode helpers
# =============================================================================

def build_body(length: float, radius: float, resolution: Tuple[int, int, int], *, with_lid: bool) -> cpt.FloatingBody:
    """Build immersed Capytaine body for the selected production cylinder mesh."""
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


def interpolate_all_dry_modes(body: cpt.FloatingBody, geometry: dict, modal: dict) -> tuple[cpt.FloatingBody, np.ndarray, np.ndarray, List[str]]:
    """Interpolate every dry vertical mode onto mesh faces and add them as DOFs."""
    vertices = np.asarray(body.mesh.vertices, dtype=float)
    faces = np.asarray(body.mesh.faces, dtype=int)

    fluid_modes = interpolate_vertical_modes_to_mesh(
        x_beam_nodes=np.asarray(geometry["xn"], dtype=float).ravel(),
        Phi=np.asarray(modal["Phi"], dtype=float),
        vertices=vertices,
        faces=faces,
    )

    if fluid_modes.ndim != 3 or fluid_modes.shape[1] != 3:
        raise ValueError(
            "Expected interpolated fluid modes to have shape (n_faces, 3, n_modes), "
            f"got {fluid_modes.shape}."
        )

    n_modes = int(fluid_modes.shape[2])
    mode_indices = np.arange(1, n_modes + 1, dtype=int)
    mode_names = [f"mode{i:02d}" for i in mode_indices]

    for j, name in enumerate(mode_names):
        body.dofs[name] = fluid_modes[:, :, j].copy()

    if not body.dofs:
        raise ValueError("No modal DOFs were added; modal.Phi appears to contain zero modes.")

    return body, fluid_modes, mode_indices, mode_names


def _mesh_attr(mesh: Any, attr: str) -> np.ndarray:
    """Read a Capytaine mesh attribute with a clear error if unavailable."""
    if not hasattr(mesh, attr):
        raise AttributeError(f"Capytaine mesh does not expose '{attr}'.")
    return np.asarray(getattr(mesh, attr))


def save_outputs(
    out_dir: Path,
    body: cpt.FloatingBody,
    fluid_modes: np.ndarray,
    mode_indices: np.ndarray,
    mode_names: List[str],
    selected: dict,
) -> tuple[Path, Path]:
    """Save mesh and fluid modes in MATLAB and NumPy formats."""
    out_dir.mkdir(parents=True, exist_ok=True)

    vertices = np.asarray(body.mesh.vertices, dtype=float)
    faces = np.asarray(body.mesh.faces, dtype=int)
    face_centers = _mesh_attr(body.mesh, "faces_centers").astype(float)
    face_normals = _mesh_attr(body.mesh, "faces_normals").astype(float)

    mat_payload = {
        "vertices": vertices,
        "faces": faces,
        "faces_matlab": faces + 1,
        "face_centers": face_centers,
        "face_normals": face_normals,
        "fluid_modes": np.asarray(fluid_modes, dtype=float),
        "mode_indices": mode_indices,
        "mode_names": np.asarray(mode_names, dtype=object),
        "resolution": np.asarray(selected["resolution"], dtype=int),
        "with_lid": np.asarray(selected["with_lid"], dtype=bool),
        "case_name": selected["case_name"],
        "selection_reason": selected.get("reason", ""),
        "n_vertices": np.asarray(vertices.shape[0], dtype=int),
        "n_faces": np.asarray(faces.shape[0], dtype=int),
        "n_modes": np.asarray(fluid_modes.shape[2], dtype=int),
    }

    out_mat = out_dir / "data_beam_model_04a_generate_mesh_and_interpolate_modes.mat"
    savemat(out_mat, mat_payload, do_compression=True)

    # out_npz = out_dir / "production_mesh_and_fluid_modes.npz"
    # np.savez_compressed(
    #     out_npz,
    #     vertices=vertices,
    #     faces=faces,
    #     faces_matlab=faces + 1,
    #     face_centers=face_centers,
    #     face_normals=face_normals,
    #     fluid_modes=np.asarray(fluid_modes, dtype=float),
    #     mode_indices=mode_indices,
    #     mode_names=np.asarray(mode_names),
    #     resolution=np.asarray(selected["resolution"], dtype=int),
    #     with_lid=np.asarray(selected["with_lid"], dtype=bool),
    #     case_name=np.asarray(selected["case_name"]),
    #     selection_reason=np.asarray(selected.get("reason", "")),
    # )

    return out_mat


# =============================================================================
# CLI and main
# =============================================================================

def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate selected production Capytaine mesh and save all interpolated dry modes."
    )
    parser.add_argument(
        "--modal-file",
        default="data_beam_model_02_fea_model.mat",
        help="Name of Script 02 MAT file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--selected-mesh-file",
        default="data_beam_model_03c_selected_mesh.mat",
        help="Name of Script 03c selected-mesh MAT file inside data/01_beam_model.",
    )
    parser.add_argument(
        "--output-dir",
        default="data_beam_model_03a_production_mesh_modes",
        help="Output directory name inside data/01_beam_model.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()

    repo_root = find_repo_root(Path(__file__))
    data_beam = get_data_beam_dir(repo_root)

    params_mat = data_beam / "data_beam_model_01_beam_parameters.mat"
    modal_mat = data_beam / args.modal_file
    selected_mat = data_beam / args.selected_mesh_file
    out_dir = data_beam

    geometry = load_geometry(params_mat)
    selected = load_selected_mesh(selected_mat)
    modal = load_modal(modal_mat, n_beam_nodes=len(geometry["xn"]))

    print("============================================================")
    print("SCRIPT 03a: generate production mesh and interpolated modes")
    print("============================================================")
    print(f"Geometry: L={geometry['L']} m, R={geometry['R']} m")
    print(f"Selected mesh: case={selected['case_name']}, resolution={selected['resolution']}")
    print(f"With lid: {selected['with_lid']}")
    print(f"Dry modal matrix shape: {modal['Phi'].shape}")
    if geometry.get("max_num_modes") is not None:
        print(f"Script 01 requested max_num_modes: {geometry['max_num_modes']}")
    print(f"Output directory: {out_dir}")

    body = build_body(
        geometry["L"],
        geometry["R"],
        selected["resolution"],
        with_lid=selected["with_lid"],
    )
    body, fluid_modes, mode_indices, mode_names = interpolate_all_dry_modes(body, geometry, modal)

    out_mat = save_outputs(out_dir, body, fluid_modes, mode_indices, mode_names, selected)

    print("------------------------------------------------------------")
    print(f"Immersed mesh vertices: {body.mesh.nb_vertices}")
    print(f"Immersed mesh faces:    {body.mesh.nb_faces}")
    print(f"Stored fluid modes:     {fluid_modes.shape[2]} modes")
    print(f"Modal DOFs:             {list(body.dofs.keys())}")
    print("No hydrodynamic coefficients were calculated.")
    print("Wrote:")
    print(f"  {out_mat}")
    # print(f"  {out_npz}")
    print("MATLAB load command:")
    print(f"  S = load('{out_mat.as_posix()}');")
    print("Done.")


if __name__ == "__main__":
    main()
