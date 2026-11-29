from __future__ import annotations
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import h5py

@dataclass(frozen=True)
class H5Paths:
    mesh_full: str = "/fluid_mesh/full"
    mesh_immersed: str = "/fluid_mesh/immersed"
    mesh_lid: str = "/fluid_mesh/lid"
    modes_full: str = "/fluid_modes/full"
    modes_immersed: str = "/fluid_modes/immersed"

def require_group(h5: h5py.File, group_path: str) -> h5py.Group:
    return h5[group_path] if group_path in h5 else h5.create_group(group_path)

def write_dataset_overwrite(group: h5py.Group, name: str, data: np.ndarray) -> None:
    if name in group:
        del group[name]
    group.create_dataset(name, data=data)

def read_vertices_faces(h5: h5py.File, mesh_group: str) -> tuple[np.ndarray, np.ndarray]:
    """
    Reads vertices/faces from /fluid_mesh/<name>.
    Returns:
      V: (Nv,3) float
      F: (Nf,k) int (0-based)
    """
    V = np.asarray(h5[f"{mesh_group}/vertices"][...], dtype=float)
    F = np.asarray(h5[f"{mesh_group}/faces"][...], dtype=np.int64)
    if V.ndim != 2 or V.shape[1] != 3:
        raise ValueError(f"Vertices must be (N,3), got {V.shape}")
    if F.ndim != 2 or F.shape[1] not in (3,4):
        raise ValueError(f"Faces must be (N,3/4), got {F.shape}")
    return V, F

def normalize_modes_to_faces_components_modes(modes_raw: np.ndarray, n_faces: int) -> np.ndarray:
    """
    Ensure modes are shaped (n_faces, 3, n_modes).

    Accepts common layouts:
      - (n_faces, 3, n_modes)        [preferred]
      - (3, n_faces, n_modes)        [MATLAB-ish]
      - (n_modes, 3, n_faces)        [what you're seeing now]
      - (n_modes, n_faces, 3)        [rare, but handle]
      - (n_faces, 3)                 [single mode]
      - (3, n_faces)                 [single mode transposed]
    """
    M = np.asarray(modes_raw)

    if M.ndim == 2:
        if M.shape == (n_faces, 3):
            return M[:, :, None]
        if M.shape == (3, n_faces):
            return M.T[:, :, None]
        raise ValueError(
            f"Unexpected 2D modes shape {M.shape}, expected ({n_faces},3) or (3,{n_faces})."
        )

    if M.ndim == 3:
        # Case A: (n_faces, 3, n_modes)
        if M.shape[0] == n_faces and M.shape[1] == 3:
            return M

        # Case B: (3, n_faces, n_modes)
        if M.shape[0] == 3 and M.shape[1] == n_faces:
            return np.transpose(M, (1, 0, 2))

        # Case C: (n_modes, 3, n_faces)  <-- your current case
        if M.shape[2] == n_faces and M.shape[1] == 3:
            return np.transpose(M, (2, 1, 0))

        # Case D: (n_modes, n_faces, 3)
        if M.shape[1] == n_faces and M.shape[2] == 3:
            return np.transpose(M, (1, 2, 0))

        raise ValueError(f"Unexpected 3D modes shape {M.shape} for n_faces={n_faces}.")

    raise ValueError(f"Unexpected modes ndim {M.ndim} for shape {M.shape}.")

