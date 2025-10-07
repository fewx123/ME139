import sympy as sp
import matplotlib.pyplot as plt
import os
import math
import numpy as np

#Angle parameters
z1, z2, z3, z4, z5 = sp.symbols('z1 z2 z3 z4 z5', real=True)

# Link parameters
D2, D3, D4, D5, D6 = sp.symbols('D2 D3 D4 D5 D6', real=True)


def RotZ(angle: sp.Symbol) -> sp.Matrix:
    c = sp.cos(angle)
    s = sp.sin(angle)
    return sp.Matrix([
        [c, -s, 0, 0],
        [s,  c, 0, 0],
        [0,  0, 1, 0],
        [0,  0, 0, 1],
    ])

def RotY(angle: sp.Symbol) -> sp.Matrix:
    c = sp.cos(angle)
    s = sp.sin(angle)
    return sp.Matrix([
        [ c, 0,  s, 0],
        [ 0, 1,  0, 0],
        [-s, 0,  c, 0],
        [ 0, 0,  0, 1],
    ])


def TransX(distance: sp.Symbol | int | float) -> sp.Matrix:
    return sp.Matrix([
        [1, 0, 0, distance],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [0, 0, 0, 1],
    ])

def TransZ(distance): 
    return sp.Matrix([[1,0,0,0],[0,1,0,0],[0,0,1,distance],[0,0,0,1]])

# Q1:
T0A = (
    RotZ(z1)
    @ RotY(z2)
    @ TransX(D2)
    @ RotY(z3)
    @ TransX(D3)
    @ RotY(z4)
    @ TransX(D4)
    @ RotY(z5)
    @ TransX(D5)
)

# Q2:
T0B = T0A @ TransZ(D6)

# Q4:

def _read_fit_coefficients(summary_filename: str) -> np.ndarray:
    """Read coefficients from HW2 fit summary file.

    The file contains a line starting with 'Coefficients' and the next line has
    comma-separated values: [a0, a1, b1, ..., aK, bK]. Returns a numpy array.
    """
    # Resolve path relative to this file: ../HW2/<name>
    base_dir = os.path.dirname(__file__)
    path = os.path.normpath(os.path.join(base_dir, "..", "HW2", summary_filename))
    with open(path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f.readlines()]
    # Find first non-empty line after the 'Coefficients' header
    for i, ln in enumerate(lines):
        if ln.startswith("Coefficients"):
            # Next non-empty line should be coefficients
            for j in range(i + 1, len(lines)):
                if lines[j]:
                    coeff_line = lines[j]
                    parts = [p.strip() for p in coeff_line.split(",") if p.strip()]
                    return np.array([float(p) for p in parts], dtype=float)
    raise ValueError(f"Could not parse coefficients from {summary_filename}")


def _evaluate_fourier_percent(percent_times: np.ndarray, coeffs: np.ndarray) -> np.ndarray:
    """Evaluate Fourier series at percent timeline [0..100].

    Uses y(t) = a0 + sum_{k=1..K} [ a_k cos(2πk t/100) + b_k sin(2πk t/100) ].
    """
    t = np.asarray(percent_times, dtype=float)
    y = np.full_like(t, fill_value=coeffs[0], dtype=float)
    K = (len(coeffs) - 1) // 2
    two_pi_over_100 = 2.0 * math.pi / 100.0
    for k in range(1, K + 1):
        a_k = coeffs[2 * k - 1]
        b_k = coeffs[2 * k]
        ang = two_pi_over_100 * k * t
        y += a_k * np.cos(ang) + b_k * np.sin(ang)
    return y


def hip_angle_deg(percent_times: list[float] | np.ndarray) -> np.ndarray:
    coeffs = _read_fit_coefficients("hip_fit_summary.txt")
    return _evaluate_fourier_percent(np.asarray(percent_times, dtype=float), coeffs)-25


def knee_angle_deg(percent_times: list[float] | np.ndarray) -> np.ndarray:
    coeffs = _read_fit_coefficients("knee_fit_summary.txt")
    return _evaluate_fourier_percent(np.asarray(percent_times, dtype=float), coeffs)-10


def ankle_angle_deg(percent_times: list[float] | np.ndarray) -> np.ndarray:
    coeffs = _read_fit_coefficients("ankle_fit_summary.txt")
    return _evaluate_fourier_percent(np.asarray(percent_times, dtype=float), coeffs)-15


def points_A_B_over_time(
    percent_times: list[float] | np.ndarray,
    D3_val: float = 46.0,
    D4_val: float = 45.0,
    D5_val: float = 9.4,
    D6_val: float = 27.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute (x,z) coordinates of heel A and toe B over percent times.

    - Uses flattened sagittal model: z1=z2=D2=0
    - Angle mapping: z3 = hip, z4 = knee, z5 = ankle (degrees from HW2, converted to radians)
    Returns: (A_coords, B_coords) each shape (N, 2) with columns [x, z].
    """
    times = np.asarray(percent_times, dtype=float)
    hip_deg_arr = hip_angle_deg(times)*(-1)+90
    knee_deg_arr = knee_angle_deg(times)
    ankle_deg_arr = ankle_angle_deg(times)

    # Prepare symbolic base with sagittal-plane substitutions
    plane_subs = {z1: 0, z2: 0, D2: 0, D3: D3_val, D4: D4_val, D5: D5_val, D6: D6_val}
    T0A_base = sp.simplify(sp.trigsimp(sp.expand_trig(T0A.subs(plane_subs)), method='fu'))
    T0B_base = sp.simplify(sp.trigsimp(sp.expand_trig(T0B.subs(plane_subs)), method='fu'))

    # We'll substitute angles per time step and extract x,z from the position column
    A_coords = np.zeros((times.shape[0], 2), dtype=float)
    B_coords = np.zeros((times.shape[0], 2), dtype=float)
    for i in range(times.shape[0]):
        z3_val = math.radians(float(hip_deg_arr[i]))
        z4_val = math.radians(float(knee_deg_arr[i]))
        z5_val = math.radians(float(ankle_deg_arr[i]))
        subs_i = {z3: z3_val, z4: z4_val, z5: z5_val}
        T0A_i = T0A_base.subs(subs_i)
        T0B_i = T0B_base.subs(subs_i)
        xA = float(T0A_i[0, 3])
        zA = float(T0A_i[2, 3])
        xB = float(T0B_i[0, 3])
        zB = float(T0B_i[2, 3])
        A_coords[i, 0] = xA
        A_coords[i, 1] = zA
        B_coords[i, 0] = xB
        B_coords[i, 1] = zB

    return A_coords, B_coords

def main() -> None:
    T0A_simplified = sp.simplify(sp.trigsimp(sp.expand_trig(T0A), method='fu'))
    T0B_simplified = sp.simplify(sp.trigsimp(sp.expand_trig(T0B), method='fu'))

    # Q3: Flatten to sagittal plane
    plane_subs = {z1: 0, z2: 0, D2: 0}
    T1A = sp.simplify(sp.trigsimp(sp.expand_trig(T0A_simplified.subs(plane_subs)), method='fu'))
    T1B = sp.simplify(sp.trigsimp(sp.expand_trig(T0B_simplified.subs(plane_subs)), method='fu'))

    print("T0A (simplified):")
    sp.pprint(T0A_simplified)
    print("\nT0B (simplified):")
    sp.pprint(T0B_simplified)
    print("\nT1A flattened (z1=z2=D2=0):")
    sp.pprint(T1A)
    print("\nT1B flattened (z1=z2=D2=0):")
    sp.pprint(T1B)

    # Q4: Plots over a 0..1 time series (1000 samples)
    times_frac = np.linspace(0.0, 1.0, 1000)
    percent_times = times_frac * 100.0

    # Angles (degrees) over time
    hip_deg_arr = hip_angle_deg(percent_times)
    knee_deg_arr = knee_angle_deg(percent_times)
    ankle_deg_arr = ankle_angle_deg(percent_times)

    # Positions for A (heel) and B (toe) in (x,z)
    A_coords, B_coords = points_A_B_over_time(percent_times)
    xA, zA = A_coords[:, 0], A_coords[:, 1]
    xB, zB = B_coords[:, 0], B_coords[:, 1]

    # 1) Angles over time
    plt.figure(figsize=(12, 6))
    # curves
    plt.plot(times_frac, hip_deg_arr, label="Hip")
    plt.plot(times_frac, knee_deg_arr, label="Knee")
    plt.plot(times_frac, ankle_deg_arr, label="Ankle")
    # formating
    plt.title("Joint angles over time")
    plt.xlabel("Time (normalized 0..1)")
    plt.ylabel("Angle (deg)")
    plt.legend()
    plt.tight_layout()
    out_dir = os.path.dirname(__file__)
    plt.savefig(os.path.join(out_dir, "angles_over_time.png"), dpi=200)
    plt.close()

    # 2) X and Z positions of A and B over time
    plt.figure(figsize=(12, 6))
    # A
    plt.plot(times_frac, xA, color="blue", label="A.x")
    plt.plot(times_frac, zA, color="blue", linestyle="--", label="A.z")
    # B
    plt.plot(times_frac, xB, color="red", label="B.x")
    plt.plot(times_frac, zB, color="red", linestyle="--", label="B.z")
    # formating
    plt.title("Positions of A and B over time")
    plt.xlabel("Time (normalized 0..1)")
    plt.ylabel("Position (cm)")
    plt.legend(ncol=2)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "positions_over_time.png"), dpi=200)
    plt.close()

    # 3) Parametric path
    plt.figure(figsize=(7, 7))
    # Grey connectors between A[i] and B[i]
    for i in range(0, len(xA), max(1, len(xA)//200)):
        plt.plot([xA[i], xB[i]], [zA[i], zB[i]], color="grey", linewidth=0.5, alpha=0.6)
    # curves
    plt.plot(xA, zA, color="blue", linewidth=2.0, label="A (heel)")
    plt.plot(xB, zB, color="red", linewidth=2.0, label="B (toe)")
    # formating
    plt.gca().set_aspect("equal", adjustable="box")
    plt.title("Foot path (parametric x-z)")
    plt.xlabel("X (cm)")
    plt.ylabel("Z (cm)")
    plt.legend()
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "foot_path.png"), dpi=200)
    plt.close()


if __name__ == "__main__":
    main()


# ----------------------
# Pose check utilities (Q4 diagnostic)
# ----------------------

def _planar_bases() -> tuple[sp.Matrix, sp.Matrix, sp.Matrix, sp.Matrix]:
    """Return base symbolic transforms (with z1=z2=D2=0) for knee, ankle, heel A, toe B.

    The returned matrices are:
      - T0K_base: hip -> knee
      - T0Ank_base: hip -> ankle (ankle origin)
      - T0A_base: hip -> heel A
      - T0B_base: hip -> toe B
    """
    plane_subs = {z1: 0, z2: 0, D2: 0}
    T0K_base = (RotZ(z1) @ RotY(z2) @ TransX(D2) @ RotY(z3) @ TransX(D3)).subs(plane_subs)
    T0Ank_base = (T0K_base @ RotY(z4) @ TransX(D4))
    T0A_base = (T0Ank_base @ RotY(z5) @ TransX(D5))
    T0B_base = (T0A_base @ TransZ(D6))
    return T0K_base, T0Ank_base, T0A_base, T0B_base


def pose_check(
    z3_deg: float,
    z4_deg: float,
    z5_deg: float,
    D3_val: float = 46.0,
    D4_val: float = 45.0,
    D5_val: float = 9.4,
    D6_val: float = 27.0,
) -> dict:
    """Compute joint/foot points for given angles and return positions.

    Returns dict with keys 'hip','knee','ankle','heel','toe' each as (x,z).
    Applies the 90-deg hip clockwise convention already embedded in the overall pipeline
    by interpreting z3 as given (no extra offset here).
    """
    T0K_base, T0Ank_base, T0A_base, T0B_base = _planar_bases()
    subs_vals = {
        z3: math.radians(z3_deg+90),
        z4: math.radians(z4_deg),
        z5: math.radians(z5_deg),
        D3: D3_val,
        D4: D4_val,
        D5: D5_val,
        D6: D6_val,
    }
    T0K = T0K_base.subs(subs_vals)
    T0Ank = T0Ank_base.subs(subs_vals)
    T0A_ = T0A_base.subs(subs_vals)
    T0B_ = T0B_base.subs(subs_vals)
    hip = (0.0, 0.0)
    knee = (float(T0K[0, 3]), float(T0K[2, 3]))
    ankle = (float(T0Ank[0, 3]), float(T0Ank[2, 3]))
    heel = (float(T0A_[0, 3]), float(T0A_[2, 3]))
    toe = (float(T0B_[0, 3]), float(T0B_[2, 3]))
    return {"hip": hip, "knee": knee, "ankle": ankle, "heel": heel, "toe": toe}


def _draw_pose(ax, pts: dict, color: str, label_prefix: str | None = None) -> None:
    """Draw a single leg pose given joint/foot points on provided axis."""
    xh, zh = pts["hip"]
    xk, zk = pts["knee"]
    xa, za = pts["ankle"]
    xheel, zheel = pts["heel"]
    xtoe, ztoe = pts["toe"]
    # Segments: hip->knee->ankle->toe, and ankle->heel, heel->toe (foot)
    ax.plot([xh, xk], [zh, zk], color=color, linewidth=2.0)
    ax.plot([xk, xa], [zk, za], color=color, linewidth=2.0)
    ax.plot([xa, xtoe], [za, ztoe], color=color, linewidth=2.0)
    ax.plot([xa, xheel], [za, zheel], color=color, linewidth=1.0, linestyle=":")
    ax.plot([xheel, xtoe], [zheel, ztoe], color=color, linewidth=1.0, linestyle=":")
    # Markers
    ax.plot([xh, xk, xa, xheel, xtoe], [zh, zk, za, zheel, ztoe], "o", color=color, markersize=3)
    if label_prefix:
        ax.legend([label_prefix])


def pose_check_overlay_plot() -> None:
    """Produce an overlay plot: all-zero vs (-30, 45, -15) degrees for (z3,z4,z5)."""
    zero_pose = pose_check(0.0, 0.0, 0.0)
    target_pose = pose_check(-30.0, 45.0, 15.0)
    fig, ax = plt.subplots(figsize=(7, 7))
    _draw_pose(ax, zero_pose, color="black", label_prefix="Zero pose")
    _draw_pose(ax, target_pose, color="green", label_prefix="(-30,45,-15)")
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("X (cm)")
    ax.set_ylabel("Z (cm)")
    ax.set_title("Pose check overlay")
    plt.tight_layout()
    out_dir = os.path.dirname(__file__)
    plt.savefig(os.path.join(out_dir, "pose_check.png"), dpi=200)
    plt.close()