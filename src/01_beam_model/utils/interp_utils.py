import numpy as np

def interpolate_vertical_modes_to_mesh(
    x_beam_nodes,
    Phi,
    vertices,
    faces,
):
    """
    Interpolate Euler-Bernoulli vertical dry modes onto a fluid mesh.

    Assumes active FE DOF ordering:
        [w1, theta1, w2, theta2, ...]

    Returns
    -------
    Phi_f : ndarray
        Face-based mode field, shape (n_faces, 3, n_modes).
        Only z-component is nonzero.
    """
    Phi_w = Phi[0::2, :]  # vertical displacement DOFs

    vertices = np.asarray(vertices, dtype=float)
    faces = ensure_faces_n_by_k(faces).astype(np.int64)

    xq = vertices[:, 0]
    n_faces = faces.shape[0]
    n_modes = Phi_w.shape[1]

    Phi_v_z = np.zeros((vertices.shape[0], n_modes))

    for i in range(n_modes):
        Phi_v_z[:, i] = np.interp(
            xq,
            x_beam_nodes,
            Phi_w[:, i],
            left=0.0,
            right=0.0,
        )

    Phi_f = np.zeros((n_faces, 3, n_modes))

    for i in range(n_modes):
        w_face = Phi_v_z[faces, i].mean(axis=1)
        Phi_f[:, 2, i] = w_face

    return Phi_f

def ensure_faces_n_by_k(faces):
    faces = np.asarray(faces)
    if faces.ndim != 2:
        raise ValueError(f"faces must be 2D, got {faces.shape}")

    if faces.shape[0] in (3, 4) and faces.shape[1] not in (3, 4):
        faces = faces.T

    if faces.shape[1] not in (3, 4):
        raise ValueError(f"faces must have 3 or 4 columns, got {faces.shape}")

    return faces