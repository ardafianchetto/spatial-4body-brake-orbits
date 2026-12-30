"""Linear (Floquet) stability of brake orbits of the 3D Newtonian 4-body problem (G = 1).

Pipeline: canonical 24D variational equations -> 18D Jacobi monodromy (centre of
mass removed) -> 10D symplectic quotient (energy, time shift, angular momentum and
rotations removed; exact for brake orbits, where v(0) = 0 and L = 0).

CLI:  python verifier/stability.py <orbit.json>
This tool does not decide validity: that is verify.py's job.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import block_diag

import verify as vf

RTOL, ATOL = 2.3e-14, 1e-15
I, J = vf.I, vf.J
KEEP = np.r_[3:12, 15:24]  # Jacobi indices left after dropping the centre of mass
J18 = np.block([[np.zeros((9, 9)), np.eye(9)], [-np.eye(9), np.zeros((9, 9))]])

STABLE_MOD, STABLE_SYMP, WEAK_MOD = 1.0 + 1e-4, 1e-6, 10.0
CIRCLE_TOL = 1e-3  # | |lambda| - 1 | below this: on the unit circle
REAL_TOL = 1e-6    # |Im| / |lambda| below this: real (round-off splits double real multipliers)
PAIRING_TOL = 1e-2  # largest accepted |lambda * partner - 1|


# ---------------------------------------------------------------- variational flow
# Canonical state z = (r1..r4, p1..p4), p_i = m_i v_i.

def canonical_state(m, y0):
    """verify.py state (r, v) -> canonical (r, p) in the centre-of-mass frame."""
    r, v = vf.pos(y0), vf.vel(y0)
    r = r - m @ r / m.sum()
    v = v - m @ v / m.sum()
    return np.concatenate([r.ravel(), (m[:, None] * v).ravel()])


def forces_and_hessian(m, q):
    """Forces (12,) and H_q = d(force)/dq (12,12)."""
    r = q.reshape(4, 3)
    d = r[J] - r[I]
    d2 = (d * d).sum(axis=1)
    c = m[I] * m[J] / (d2 * np.sqrt(d2))

    pair = c[:, None] * d
    force = np.zeros((4, 3))
    np.add.at(force, I, pair)
    np.add.at(force, J, -pair)

    K = c[:, None, None] * (np.eye(3) - 3.0 * d[:, :, None] * d[:, None, :] / d2[:, None, None])
    H = np.zeros((4, 4, 3, 3))
    H[I, J] = K
    H[J, I] = K
    H[range(4), range(4)] = -H.sum(axis=1)
    return force.ravel(), H.transpose(0, 2, 1, 3).reshape(12, 12)


def monodromy_24(m, z0, T):
    """Integrate orbit and variational equations together. Returns (z(T), Phi(T))."""
    inv_m = np.repeat(1.0 / m, 3)

    def rhs(_t, w):
        Phi = w[24:].reshape(24, 24)
        force, H = forces_and_hessian(m, w[:12])
        out = np.empty(600)
        out[:12] = inv_m * w[12:24]
        out[12:24] = force
        dPhi = out[24:].reshape(24, 24)
        dPhi[:12] = inv_m[:, None] * Phi[12:]
        dPhi[12:] = H @ Phi[:12]
        return out

    sol = solve_ivp(rhs, (0.0, T), np.concatenate([z0, np.eye(24).ravel()]),
                    method="DOP853", rtol=RTOL, atol=ATOL, t_eval=[T])
    if not sol.success or not np.isfinite(sol.y).all():
        raise ValueError(f"variational integration failed: {sol.message}")
    w = sol.y[:, -1]
    return w[:24], w[24:].reshape(24, 24)


# ---------------------------------------------------------------- reductions

def jacobi_transform(m):
    """Linear symplectic map S (and its inverse) to Jacobi coordinates."""
    m1, m2, m3, _ = m
    M, M12, M123 = m.sum(), m1 + m2, m1 + m2 + m3
    A = np.array([m / M,
                  [-1.0, 1.0, 0.0, 0.0],
                  [-m1 / M12, -m2 / M12, 1.0, 0.0],
                  [-m1 / M123, -m2 / M123, -m3 / M123, 1.0]])
    B = np.linalg.inv(A).T
    S = block_diag(np.kron(A, np.eye(3)), np.kron(B, np.eye(3)))
    return S, np.linalg.inv(S)


def monodromy_18(m, z0, T):
    """18x18 symplectic monodromy matrix in Jacobi coordinates."""
    S, S_inv = jacobi_transform(m)
    _, Phi = monodromy_24(m, z0, T)
    return (S @ Phi @ S_inv)[np.ix_(KEEP, KEEP)]


def symplectic_error(M18):
    """(absolute, relative) Frobenius error of M^T J M = J."""
    err = float(np.linalg.norm(M18.T @ J18 @ M18 - J18))
    return err, err / max(float(np.linalg.norm(M18)) ** 2, 1.0)


def invariant_bases(m, z0):
    """Orthonormal 18x4 bases (Q_R, Q_L) of the right/left invariant directions.

    General in p; at a brake point (p = 0) they reduce to (0, f), (e x r, 0) and
    (-f, 0), (0, e x r).
    """
    S, S_inv = jacobi_transform(m)
    r, p = z0[:12].reshape(4, 3), z0[12:].reshape(4, 3)
    force, _ = forces_and_hessian(m, z0[:12])
    v = (p / m[:, None]).ravel()
    spin_r = [np.cross(e, r).ravel() for e in np.eye(3)]
    spin_p = [np.cross(e, p).ravel() for e in np.eye(3)]
    right = np.array([np.r_[v, force]] + [np.r_[a, b] for a, b in zip(spin_r, spin_p)]).T
    left = np.array([np.r_[-force, v]] + [np.r_[-b, a] for a, b in zip(spin_r, spin_p)]).T

    def basis(W):
        W = W[KEEP]
        return np.linalg.qr(W / np.linalg.norm(W, axis=0))[0]

    # Vectors transform with S, covectors (gradients) with S^-T.
    return basis(S @ right), basis(S_inv.T @ left)


def quotient_basis(Q_R, Q_L):
    """18x10 orthonormal basis of the orthogonal complement of [Q_R, Q_L]."""
    U, s, _ = np.linalg.svd(np.hstack([Q_R, Q_L]))
    if s[-1] < 1e-8:
        raise ValueError("degenerate symmetry directions (collinear configuration?)")
    return U[:, 8:]


def quotient_determinant(m, z0, T, segments=16):
    """det(M_10) as a product over short segments.

    The quotient map composes exactly along the orbit when L = 0. For strongly
    unstable orbits the determinant of the assembled M_10 is pure round-off
    (condition number up to 1e14), while every segment is well conditioned.
    """
    S, S_inv = jacobi_transform(m)
    first = quotient_basis(*invariant_bases(m, z0))
    z, Q, det = z0, first, 1.0
    for k in range(segments):
        z, Phi = monodromy_24(m, z, T / segments)
        Q_next = first if k == segments - 1 else quotient_basis(*invariant_bases(m, z))
        M = (S @ Phi @ S_inv)[np.ix_(KEEP, KEEP)]
        det *= float(np.linalg.det(Q_next.T @ M @ Q))
        Q = Q_next
    return det


# ---------------------------------------------------------------- analysis

def classify(max_mod, symp_abs_err):
    if max_mod < STABLE_MOD and symp_abs_err < STABLE_SYMP:
        return "LINEARLY_STABLE"
    return "WEAKLY_UNSTABLE" if max_mod < WEAK_MOD else "UNSTABLE"


def symplectic_spectrum(eig):
    """Split the 10 multipliers of M_10 into reciprocal pairs and Krein quartets.

    Off the unit circle the type is read from the expanding multipliers only: their
    reciprocals can be as small as the round-off of M_10. The contracting ones are used
    as a cross-check. Any inconsistency is reported in 'spectrum_warning', never hidden.
    """
    eig = np.asarray(eig, complex)
    mod = np.abs(eig)
    real = np.abs(eig.imag) <= REAL_TOL * mod
    circle = np.abs(mod - 1.0) < CIRCLE_TOL
    outside, inside = ~circle & (mod > 1.0), ~circle & (mod < 1.0)

    n_elliptic = int(circle.sum()) // 2
    n_hyperbolic = int((outside & real).sum())
    n_quartets = int((outside & ~real).sum()) // 2
    # Exactly real multipliers in the circle band (+-1, parabolic) have no angle in (0, 180).
    angles = np.degrees(np.angle(eig[circle & ~real & (eig.imag > 0.0)]))
    # |lambda| and |conj(lambda)| are equal on the circle: every second sorted value is one per pair.
    on_circle = np.sort(np.maximum(mod[circle], 1.0 / mod[circle]))[::-1][::2]
    moduli = np.sort(np.concatenate([mod[outside], on_circle]))[::-1]

    warnings = []
    total = n_elliptic + n_hyperbolic + 2 * n_quartets
    if total != 5:
        warnings.append(f"pair count {total} != 5")
    if outside.sum() != inside.sum():
        warnings.append(f"{outside.sum()} expanding but {inside.sum()} contracting multipliers")
    if (circle & real).any():
        warnings.append(f"{(circle & real).sum()} real multipliers near +-1 counted as elliptic")
    error, partners = 0.0, list(eig[inside])
    for x in eig[outside][np.argsort(-mod[outside])]:
        if not partners:
            break
        k = int(np.argmin([abs(x * p - 1.0) for p in partners]))
        error = max(error, float(abs(x * partners.pop(k) - 1.0)))
    if error > PAIRING_TOL:
        warnings.append(f"reciprocal pairing error {error:.2e}")
    return {
        "n_elliptic_pairs": n_elliptic, "n_hyperbolic_pairs": n_hyperbolic,
        "n_loxodromic_quartets": n_quartets,
        "pair_moduli": [float(x) for x in moduli],
        "elliptic_angles_deg": sorted(float(a) for a in angles),
        "pairing_error": error,
        "spectrum_warning": "; ".join(warnings) or None,
    }


def analyze_orbit(orbit):
    """Floquet report of a brake orbit given in the verify.py JSON schema."""
    m, y0, T = vf.parse_orbit(orbit)
    E = float(vf.energy(m, y0))
    if not (np.isfinite(E) and E < 0):
        raise ValueError("stability analysis needs a bound orbit")
    if vf.max_speed(y0) / vf.scales(m, E)[1] >= vf.V0_TOL:
        raise ValueError("the 10D reduction needs a brake orbit: v(0) = 0")

    z0 = canonical_state(m, y0)
    M18 = monodromy_18(m, z0, T)
    norm = float(np.linalg.norm(M18))
    symp_abs, symp_rel = symplectic_error(M18)
    Q_R, Q_L = invariant_bases(m, z0)
    Q10 = quotient_basis(Q_R, Q_L)
    M10 = Q10.T @ M18 @ Q10
    eig = np.linalg.eigvals(M10)
    eig = eig[np.argsort(-np.abs(eig), kind="stable")]
    max_mod = float(np.abs(eig[0]))
    T_star = T * abs(E) ** 1.5
    return {
        "name": str(orbit.get("name", "")), "T": T, "T_star": T_star,
        "max_floquet_mod": max_mod,
        "lyapunov_exp": float(np.log(max_mod) / T),
        "lyapunov_dimless": float(np.log(max_mod) / T_star),
        "stability_class": classify(max_mod, symp_abs),
        **symplectic_spectrum(eig),
        "symp_abs_err": symp_abs, "symp_rel_err": symp_rel,
        "subspace_R_rel": float(np.linalg.norm(M18 @ Q_R - Q_R)) / norm,
        "subspace_L_rel": float(np.linalg.norm(Q_L.T @ M18 - Q_L.T)) / norm,
        "det_M10_err": abs(quotient_determinant(m, z0, T) - 1.0),
        "det_M10_direct_err": float(abs(np.linalg.det(M10) - 1.0)),
        "M18_norm": norm,
        "eigenvalues": [[float(x.real), float(x.imag)] for x in eig],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("orbit", help="orbit JSON file")
    args = ap.parse_args(argv)
    try:
        report = analyze_orbit(json.loads(Path(args.orbit).read_text(encoding="utf-8-sig")))
    except (OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    eig = report.pop("eigenvalues")
    vf.print_report(report)
    for re, im in eig:
        print(f"{'lambda':>22} : {re:+.12e} {im:+.12e}i  |lambda| = {np.hypot(re, im):.12e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
