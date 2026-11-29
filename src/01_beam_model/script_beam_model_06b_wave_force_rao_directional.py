# ============================================================================
"""
Pipeline 1 — Step 06b (NEW, revision)

File:
    script_beam_model_06b_wave_force_rao_directional.py

Purpose:
    Compute DIRECTIONAL modal wave excitation-force RAOs with Capytaine,
    replacing the synthetic directional shaping in Script 08.

    Only diffraction/excitation problems are solved. Radiation coefficients,
    hydrostatics and the mesh/modes are NOT recomputed: they do not depend on
    the wave direction.

Symmetry:
    The body is symmetric about its longitudinal (x-z) plane and all modes are
    vertical-plane modes, so the excitation satisfies
        G(beta) = G(360 deg - beta).
    Only beta in [beta_min, 180] is therefore solved; Script 08 mirrors it.
    A few headings above 180 deg are solved as a check (--check-mirror) and
    compared with their mirrors; the relative difference should be at the
    level of the mesh asymmetry (~1e-6 or smaller).

Direction convention:
    Capytaine wave_direction = propagation direction measured from +x.
    beta = 180 deg (pi) -> waves travel towards -x = head seas for a structure
    advancing in +x. This is the same convention as the paper and Script 06,
    and consistent with omega_e = omega - (omega^2/g) U cos(beta).

Cost:
    Problems are solved frequency by frequency, with all headings of one
    frequency together. Capytaine builds the influence matrices once per
    frequency, so every extra heading should cost only a new right-hand side.
    The script prints the time for the first frequency so you can check this
    (--timing-test runs only that comparison).

Resume:
    Results are checkpointed after every frequency (.npz next to the output).
    If the run stops, start it again with the same arguments and it continues.

Run (from the repository root, same environment as Script 06):
    python .\\src\\01_beam_model\\script_beam_model_06b_wave_force_rao_directional.py
    python ...06b... --timing-test               # cost check, 1 frequency
    python ...06b... --beta-step 5               # coarser heading grid
    python ...06b... --omega-stride 4            # every 4th frequency (61 of 240)

Output:
    data/01_beam_model/data_beam_model_06b_wave_force_rao_directional.mat
        wave_force_rao_directional_cpt
            .omega                      [Nw]
            .beta_deg                   [Nb]   solved headings (beta_min..180)
            .excitation_force_rao       [Nw x Nb x Nm] complex
            .diffraction_force_rao      [Nw x Nb x Nm] complex
            .froude_krylov_force_rao    [Nw x Nb x Nm] complex
            .mirror_check_*             mirror-symmetry diagnostics
            .mode_names, .mode_indices, timings, provenance
"""
# ============================================================================

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import capytaine as cpt
from scipy.io import savemat

# Reuse the tested helpers of Script 06 (mesh/modes loading, body set-up,
# omega grid, identity check). Importing it also sets up the repo paths.
import script_beam_model_06_wave_force_rao as s06


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Directional modal wave-force RAOs with Capytaine.")
    p.add_argument("--input", default="data_beam_model_04a_generate_mesh_and_interpolate_modes.mat")
    p.add_argument("--sea-enc-mat", default="data_beam_model_01_sea_state_and_encounter.mat")
    p.add_argument("--output", default="data_beam_model_06b_wave_force_rao_directional.mat")
    p.add_argument("--beta-min", type=float, default=90.0, help="Lowest heading [deg].")
    p.add_argument("--beta-step", type=float, default=1.0, help="Heading step [deg]; must divide 180-beta_min.")
    p.add_argument("--check-mirror", default="195,225,270",
                   help="Comma-separated headings > 180 deg solved only to check G(beta) = G(360-beta).")
    p.add_argument("--betas", default=None,
                   help="Explicit comma-separated headings [deg] in (0, 180]; overrides "
                        "--beta-min/--beta-step. Used for the interpolation check, e.g. "
                        "--betas 92.5,112.5,137.5,157.5,177.5 --output data_beam_model_06b_validation.mat")
    p.add_argument("--omega-offset", type=int, default=0,
                   help="First frequency index used with --omega-stride (0-based). With "
                        "--omega-stride 20 --omega-offset 2 none of the frequencies coincide "
                        "with a --omega-stride 4 run, so frequency interpolation is tested too.")
    p.add_argument("--omega-stride", type=int, default=1,
                   help="Solve every N-th frequency of the wave grid (the last one is always kept). "
                        "Script 08 interpolates the RAOs back onto the full grid. E.g. 4 -> 61 of 240.")
    p.add_argument("--max-frequencies", type=int, default=None, help="Debug: first N frequencies only.")
    p.add_argument("--max-modes", type=int, default=None, help="Debug: first N modes only.")
    p.add_argument("--no-lid", action="store_true", help="Do not use the stored lid.")
    p.add_argument("--timing-test", action="store_true",
                   help="Solve one frequency with 1 heading and with all headings, print times, exit.")
    p.add_argument("--rtol", type=float, default=1e-6)
    p.add_argument("--atol", type=float, default=1e-9)
    return p.parse_args()


def heading_grid(beta_min: float, beta_step: float) -> np.ndarray:
    n = (180.0 - beta_min) / beta_step
    if abs(n - round(n)) > 1e-9:
        raise ValueError("beta_step must divide (180 - beta_min) exactly.")
    return np.round(np.linspace(beta_min, 180.0, int(round(n)) + 1), 10)


def solve_one_frequency(solver, body, omega: float, betas_deg: np.ndarray, mode_names):
    """Solve all headings at one frequency; return (exc, dif, fk) [Nb x Nm]."""
    problems = [
        cpt.DiffractionProblem(body=body, omega=float(omega), wave_direction=float(np.deg2rad(b)))
        for b in betas_deg
    ]
    results = solver.solve_all(problems) if hasattr(solver, "solve_all") else [solver.solve(pb) for pb in problems]
    ds = cpt.assemble_dataset(results)

    nb, nm = len(betas_deg), len(mode_names)
    exc = np.empty((nb, nm), dtype=complex)
    dif = np.empty((nb, nm), dtype=complex)
    fk = np.empty((nb, nm), dtype=complex)
    for j, b in enumerate(betas_deg):
        sel = dict(omega=float(omega), wave_direction=float(np.deg2rad(b)))
        for i, name in enumerate(mode_names):
            # influenced_dof is a categorical index: select it exactly first,
            # then the float coordinates with method="nearest".
            exc[j, i] = complex(np.asarray(ds["excitation_force"].sel(influenced_dof=str(name)).sel(**sel, method="nearest").values).squeeze())
            dif[j, i] = complex(np.asarray(ds["diffraction_force"].sel(influenced_dof=str(name)).sel(**sel, method="nearest").values).squeeze())
            fk[j, i] = complex(np.asarray(ds["Froude_Krylov_force"].sel(influenced_dof=str(name)).sel(**sel, method="nearest").values).squeeze())
    return exc, dif, fk


def main() -> None:
    args = parse_args()
    data_beam = s06.get_data_beam_dir(s06.REPO_ROOT)
    mesh_modes_mat = data_beam / args.input
    sea_enc_mat = data_beam / args.sea_enc_mat
    out_mat = data_beam / args.output
    ckpt = out_mat.with_suffix(".checkpoint.npz")

    omega = s06.load_omega_wave_grid(sea_enc_mat)
    if args.omega_stride > 1 or args.omega_offset > 0:
        idx = np.arange(args.omega_offset, omega.size, max(args.omega_stride, 1))
        if args.omega_offset == 0 and idx[-1] != omega.size - 1:
            idx = np.append(idx, omega.size - 1)
        omega = omega[idx]
    if args.max_frequencies is not None:
        omega = omega[: args.max_frequencies]

    mesh_modes = s06.load_fluid_mesh_and_modes(mesh_modes_mat)
    if args.max_modes is not None:
        n = int(args.max_modes)
        mesh_modes["fluid_modes"] = mesh_modes["fluid_modes"][:, :, :n]
        mesh_modes["mode_indices"] = mesh_modes["mode_indices"][:n]
        mesh_modes["mode_names"] = mesh_modes["mode_names"][:n]
        mesh_modes["n_modes"] = n
    mode_names = [str(m) for m in mesh_modes["mode_names"]]
    body = s06.body_from_stored_mesh_and_modes(mesh_modes, use_lid=not args.no_lid)

    if args.betas:
        betas = np.array(sorted(float(x) for x in args.betas.split(",") if x.strip()))
        if np.any(betas <= 0) or np.any(betas > 180):
            raise ValueError("--betas must lie in (0, 180] deg; mirror headings are not needed.")
    else:
        betas = heading_grid(args.beta_min, args.beta_step)
    checks = np.array([float(x) for x in args.check_mirror.split(",") if x.strip()], dtype=float)
    checks = checks[(checks > 180.0) & (checks < 360.0)]
    betas_all = np.concatenate([betas, checks])

    solver = s06.cpt.BEMSolver()

    print("============================================================")
    print("SCRIPT 06b: directional wave excitation force RAOs (Capytaine)")
    print("============================================================")
    print(f"Omega grid: {omega[0]:.6g}..{omega[-1]:.6g} rad/s, N={omega.size}")
    print(f"Headings:   {betas.tolist() if args.betas else f'{betas[0]:.1f}..{betas[-1]:.1f} deg, step {args.beta_step:g}'}, N={betas.size}")
    print(f"Mirror-check headings: {checks.tolist()}")
    print(f"Mesh faces: {mesh_modes['n_faces']}, modes: {mode_names}")

    # ---- cost check on the first frequency -------------------------------
    om0 = float(omega[0])
    t0 = time.perf_counter(); solve_one_frequency(solver, body, om0, betas[-1:], mode_names); t_one = time.perf_counter() - t0
    if args.timing_test:
        t0 = time.perf_counter(); solve_one_frequency(solver, body, om0, betas_all, mode_names); t_all = time.perf_counter() - t0
        print(f"1 heading:  {t_one:.2f} s")
        print(f"{betas_all.size} headings: {t_all:.2f} s  ({t_all / max(t_one, 1e-12):.1f}x one heading)")
        print(f"Estimated full run: {t_all * omega.size / 3600:.2f} h for {omega.size} frequencies")
        print("If the ratio is close to the number of headings, matrices are NOT reused;")
        print("then use a coarser --beta-step or check the Capytaine engine settings.")
        return

    # ---- main loop with checkpoints --------------------------------------
    nw, nb, nc, nm = omega.size, betas.size, checks.size, len(mode_names)
    shape = (nw, nb + nc, nm)
    exc = np.full(shape, np.nan + 1j * np.nan); dif = exc.copy(); fk = exc.copy()
    done = np.zeros(nw, dtype=bool)
    t_freq = np.full(nw, np.nan)
    if ckpt.exists():
        z = np.load(ckpt)
        if z["exc"].shape == shape and np.allclose(z["omega"], omega) and np.allclose(z["betas_all"], betas_all):
            exc, dif, fk, done, t_freq = z["exc"], z["dif"], z["fk"], z["done"], z["t_freq"]
            print(f"Resuming from checkpoint: {done.sum()} / {nw} frequencies done.")
        else:
            print("Checkpoint does not match the current settings; starting fresh.")

    for k in range(nw):
        if done[k]:
            continue
        t0 = time.perf_counter()
        e, d, f = solve_one_frequency(solver, body, float(omega[k]), betas_all, mode_names)
        exc[k], dif[k], fk[k] = e, d, f
        t_freq[k] = time.perf_counter() - t0
        done[k] = True
        np.savez(ckpt, exc=exc, dif=dif, fk=fk, done=done, t_freq=t_freq, omega=omega, betas_all=betas_all)
        print(f"  omega {k + 1:4d}/{nw} = {omega[k]:.4f} rad/s  {t_freq[k]:.1f} s"
              f"  (est. remaining {np.nanmean(t_freq) * (nw - done.sum()) / 3600:.2f} h)")

    # ---- identity check (excitation = diffraction + FK) ------------------
    max_abs, max_rel = s06.check_excitation_identity(
        exc.reshape(nw, -1), dif.reshape(nw, -1), fk.reshape(nw, -1), args.rtol, args.atol)

    # ---- mirror check: G(beta) vs G(360 - beta) ---------------------------
    mirror_rel = np.full((nc, nm), np.nan)
    for c, b in enumerate(checks):
        jm = int(np.argmin(np.abs(betas - (360.0 - b))))
        if abs(betas[jm] - (360.0 - b)) > 1e-6:
            continue
        g_check = exc[:, nb + c, :]
        g_mirror = exc[:, jm, :]
        # Normalise by the mode's largest force over all solved headings:
        # e.g. pitch has (almost) no excitation in beam seas, so a ratio of
        # two tiny numbers would be meaningless.
        scale = np.max(np.linalg.norm(exc[:, :nb, :], axis=0), axis=0)
        mirror_rel[c] = np.linalg.norm(g_check - g_mirror, axis=0) / np.maximum(scale, 1e-300)
    print("Mirror check ||G(b) - G(360-b)|| / max_beta ||G|| per mode (should be ~ mesh asymmetry):")
    for c, b in enumerate(checks):
        print(f"  {b:6.1f} vs {360 - b:6.1f} deg: max over modes {np.nanmax(mirror_rel[c]):.2e}")

    out = {
        "description": "Directional modal wave excitation-force RAOs from Capytaine (Script 06b).",
        "omega": omega,
        "beta_deg": betas,
        "beta_rad": np.deg2rad(betas),
        "excitation_force_rao": exc[:, :nb, :],
        "diffraction_force_rao": dif[:, :nb, :],
        "froude_krylov_force_rao": fk[:, :nb, :],
        "matrix_order": "omega, beta, influenced_dof",
        "direction_convention": "Capytaine wave_direction from +x; 180 deg = head seas",
        "symmetry": "G(beta) = G(360-beta) for vertical-plane modes; only beta_min..180 solved",
        "mirror_check_beta_deg": checks,
        "mirror_check_rel_diff": mirror_rel,
        "identity_check_max_abs_error": max_abs,
        "identity_check_max_rel_error": max_rel,
        "time_per_frequency_s": t_freq,
        "mode_names": np.asarray(mode_names, dtype=object),
        "mode_indices": np.asarray(mesh_modes["mode_indices"], dtype=int),
        "n_faces": np.asarray(mesh_modes["n_faces"], dtype=int),
        "capytaine_version": getattr(cpt, "__version__", "unknown"),
        "source_script": "script_beam_model_06b_wave_force_rao_directional.py",
    }
    savemat(out_mat, {"wave_force_rao_directional_cpt": out}, do_compression=True)
    print(f"Wrote {out_mat}")


if __name__ == "__main__":
    main()
