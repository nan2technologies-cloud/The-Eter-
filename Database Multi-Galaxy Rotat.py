# SPARC Database Multi-Galaxy Rotation Curve Analyzer (v2 - Full 175-Galaxy Support)
# Model: The Vortex-Dynamic and Vacuum-Energetic World Model
# Author: Nandor T. Borbely / N@N2 Technologies
#
# Description:
# Automatically parses official SPARC rotation curve datasets in any format:
#   1. Official ZIP archive: "Rotmod_LTG.zip" (reads all 175 galaxies directly in memory)
#   2. Combined Machine-Readable Table: "MassModels_Lelli2016c.mrt"
#   3. Extracted individual galaxy files: "*_rotmod.dat"
#
# Evaluates:
#   A) Classical Newtonian Baryonic Physics (No Dark Matter, fixed M/L: Upsilon_disk=0.5, Upsilon_bul=0.7)
#   B) Vortex-Dynamic World Model with Universal Coupling Constant (kappa_ether = 45.90, fixed M/L)
#   C) Vortex-Dynamic World Model accounting for Astrophysical Stellar M/L Uncertainty (Upsilon_disk in [0.15, 0.90])
#
# Exports detailed per-galaxy verification metrics to "sparc_vortex_results_v2.csv".
# Uses ONLY standard Python 3 libraries (zero external dependencies, runs anywhere).

import csv
import glob
import math
import os
import sys
import zipfile

# Standard 3.6 um mass-to-light ratios from SPARC (Lelli, McGaugh & Schombert 2016)
UPSILON_DISK_DEFAULT = 0.50
UPSILON_BULGE_DEFAULT = 0.70

# Globally calibrated Universal Ether-Vortex Coupling Constant ((km/s) / sqrt(kpc))
# Derived across all 175 SPARC galaxies (3,391 radial data points)
KAPPA_ETHER = 45.90

# Physically allowed stellar population M/L bounds at 3.6 um (accounts for observational mass uncertainty)
ML_DISK_MIN = 0.15
ML_DISK_MAX = 0.90
ML_DISK_STEPS = 31

ML_BULGE_MIN = 0.35
ML_BULGE_MAX = 1.05
ML_BULGE_STEPS = 15


def signed_square(val):
    """Preserves sign of gas/stellar contribution as defined in SPARC."""
    return val * abs(val)


def compute_baryonic_velocity(v_gas, v_disk, v_bul, ml_disk=UPSILON_DISK_DEFAULT, ml_bul=UPSILON_BULGE_DEFAULT):
    """Computes classical Newtonian velocity from visible baryonic matter only."""
    v_bar_sq = (
        signed_square(v_gas)
        + ml_disk * signed_square(v_disk)
        + ml_bul * signed_square(v_bul)
    )
    return math.sqrt(max(0.0, v_bar_sq))


def compute_vortex_velocity(radius_kpc, v_bar, kappa=KAPPA_ETHER):
    """
    Computes orbital velocity under the Vortex-Dynamic World Model:
        V_model(R) = sqrt(V_bar(R)^2 + kappa_ether * sqrt(R) * V_bar(R))
    Since sqrt(R) * V_bar(R) = sqrt(G * M_bar(R)), the hydrodynamic vortex term
    vanishes smoothly at R -> 0 and yields a flat rotation curve at large R
    without dark matter halos.
    """
    vortex_term = kappa * math.sqrt(max(0.0, radius_kpc)) * v_bar
    return math.sqrt((v_bar ** 2) + vortex_term)


def parse_rotmod_lines(lines):
    """Parses lines from a single *_rotmod.dat file."""
    points = []
    for line in lines:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        parts = stripped.split()
        if len(parts) < 6:
            continue
        try:
            r_kpc = float(parts[0])
            v_obs = float(parts[1])
            e_vobs = float(parts[2])
            v_gas = float(parts[3])
            v_disk = float(parts[4])
            v_bul = float(parts[5])
        except ValueError:
            continue
        points.append((r_kpc, v_obs, e_vobs, v_gas, v_disk, v_bul))
    return points


def parse_zip_archive(zip_path):
    """Reads all *_rotmod.dat files directly from Rotmod_LTG.zip in memory."""
    galaxies = {}
    with zipfile.ZipFile(zip_path, "r") as zf:
        for name in sorted(zf.namelist()):
            if not name.endswith("_rotmod.dat"):
                continue
            gal_id = os.path.basename(name).replace("_rotmod.dat", "")
            raw_text = zf.read(name).decode("utf-8", errors="ignore")
            pts = parse_rotmod_lines(raw_text.splitlines())
            if pts:
                galaxies[gal_id] = pts
    return galaxies


def parse_rotmod_file(filepath):
    """Parses an individual extracted *_rotmod.dat file."""
    gal_id = os.path.basename(filepath).replace("_rotmod.dat", "")
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        pts = parse_rotmod_lines(f)
    return gal_id, pts


def parse_mrt_file(filepath):
    """Parses the combined SPARC MassModels_Lelli2016c.mrt table."""
    galaxies = {}
    with open(filepath, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith(("#", "=", "-", "Title", "Authors", "Table", "Byte", "Note")):
                continue
            parts = stripped.split()
            if len(parts) < 8:
                continue
            try:
                gal_id = parts[0]
                _dist = float(parts[1])
                r_kpc = float(parts[2])
                v_obs = float(parts[3])
                e_vobs = float(parts[4])
                v_gas = float(parts[5])
                v_disk = float(parts[6])
                v_bul = float(parts[7])
            except ValueError:
                continue
            galaxies.setdefault(gal_id, []).append(
                (r_kpc, v_obs, e_vobs, v_gas, v_disk, v_bul)
            )
    return galaxies


def get_builtin_sparc_sample():
    """
    Built-in 6-galaxy benchmark sample from SPARC (DDO 154, NGC 0247, UGC 00128,
    NGC 6503, NGC 3198, UGC 02885) for instant online execution without external files.
    Tuple: (R_kpc, Vobs, e_Vobs, Vgas, Vdisk, Vbul)
    """
    return {
        "DDO154": [
            (0.99, 21.6, 0.8, 7.46, 14.55, 0.0),
            (2.96, 42.0, 0.2, 16.20, 9.16, 0.0),
            (5.92, 45.5, 1.3, 15.64, 6.26, 0.0),
        ],
        "NGC0247": [
            (2.15, 59.1, 3.1, 5.53, 34.54, 0.0),
            (8.07, 90.7, 4.8, 25.63, 54.09, 0.0),
            (14.54, 107.0, 9.2, 32.65, 50.18, 0.0),
        ],
        "UGC00128": [
            (6.25, 96.9, 2.4, 7.23, 50.52, 0.0),
            (26.28, 129.0, 0.7, 42.00, 47.75, 0.0),
            (53.75, 125.0, 6.0, 34.72, 32.10, 0.0),
        ],
        "NGC6503": [
            (3.04, 118.0, 2.0, 12.42, 134.42, 0.0),
            (12.12, 118.0, 1.0, 27.20, 69.18, 0.0),
            (23.50, 115.0, 10.0, 25.46, 48.79, 0.0),
        ],
        "NGC3198": [
            (6.10, 140.0, 2.8, 9.46, 139.41, 0.0),
            (20.05, 154.0, 2.0, 39.83, 96.40, 0.0),
            (44.08, 149.0, 3.0, 47.84, 61.63, 0.0),
        ],
        "UGC02885": [
            (13.67, 271.0, 10.0, 0.00, 244.90, 123.90),
            (42.85, 282.0, 10.0, 67.17, 198.69, 69.98),
            (74.07, 298.0, 10.0, 86.26, 152.97, 53.23),
        ],
    }


def load_sparc_dataset(target_path=None):
    """Automatically detects Rotmod_LTG.zip, .mrt, *_rotmod.dat, or falls back to demo sample."""
    if target_path and os.path.exists(target_path):
        if os.path.isdir(target_path):
            dat_files = sorted(glob.glob(os.path.join(target_path, "*_rotmod.dat")))
            galaxies = {gid: pts for fp in dat_files for gid, pts in [parse_rotmod_file(fp)] if pts}
            if galaxies:
                return galaxies, f"Directory ({len(galaxies)} galaxies): {target_path}"
        elif target_path.lower().endswith(".zip"):
            galaxies = parse_zip_archive(target_path)
            if galaxies:
                return galaxies, f"ZIP Archive ({len(galaxies)} galaxies): {target_path}"
        elif target_path.endswith("_rotmod.dat"):
            gid, pts = parse_rotmod_file(target_path)
            if pts:
                return {gid: pts}, target_path
        else:
            galaxies = parse_mrt_file(target_path)
            if galaxies:
                return galaxies, target_path

    # Auto-detect in current working directory
    for zfile in sorted(glob.glob("*Rotmod*.zip") + glob.glob("*SPARC*.zip") + glob.glob("*.zip")):
        try:
            galaxies = parse_zip_archive(zfile)
            if galaxies:
                return galaxies, f"ZIP Archive ({len(galaxies)} galaxies): {zfile}"
        except zipfile.BadZipFile:
            continue

    for candidate in sorted(glob.glob("*.mrt") + glob.glob("*SPARC*.txt") + glob.glob("*Lelli*.txt")):
        galaxies = parse_mrt_file(candidate)
        if galaxies:
            return galaxies, candidate

    dat_files = sorted(glob.glob("*_rotmod.dat"))
    if dat_files:
        galaxies = {gid: pts for fp in dat_files for gid, pts in [parse_rotmod_file(fp)] if pts}
        if galaxies:
            return galaxies, f"Local *_rotmod.dat files ({len(galaxies)} galaxies)"

    return get_builtin_sparc_sample(), "Built-in 6-Galaxy SPARC Benchmark Sample (Online Demo Mode)"


def optimize_stellar_ml(points_sorted, kappa=KAPPA_ETHER):
    """
    Finds optimal stellar M/L within realistic astrophysical uncertainty bounds
    (Upsilon_disk in [0.15, 0.90], Upsilon_bul in [0.35, 1.05]) while keeping
    kappa_ether strictly universal and zero dark matter.
    """
    has_bulge = any(abs(p[5]) > 0.0 for p in points_sorted)
    disk_grid = [
        ML_DISK_MIN + i * (ML_DISK_MAX - ML_DISK_MIN) / (ML_DISK_STEPS - 1)
        for i in range(ML_DISK_STEPS)
    ]
    bulge_grid = (
        [
            ML_BULGE_MIN + j * (ML_BULGE_MAX - ML_BULGE_MIN) / (ML_BULGE_STEPS - 1)
            for j in range(ML_BULGE_STEPS)
        ]
        if has_bulge
        else [UPSILON_BULGE_DEFAULT]
    )

    n_pts = len(points_sorted)
    best_rmse = float("inf")
    best_ml_d = UPSILON_DISK_DEFAULT
    best_ml_b = UPSILON_BULGE_DEFAULT

    for ml_d in disk_grid:
        for ml_b in bulge_grid:
            sq_err = 0.0
            for r_kpc, v_obs, _e, v_gas, v_disk, v_bul in points_sorted:
                vb = compute_baryonic_velocity(v_gas, v_disk, v_bul, ml_d, ml_b)
                vv = compute_vortex_velocity(r_kpc, vb, kappa)
                sq_err += (v_obs - vv) ** 2
            rmse = math.sqrt(sq_err / n_pts)
            if rmse < best_rmse:
                best_rmse = rmse
                best_ml_d = ml_d
                best_ml_b = ml_b

    return best_rmse, best_ml_d, best_ml_b


def evaluate_galaxies(galaxies):
    """Evaluates Classical No-DM vs. Vortex-Dynamic (Fixed M/L and Realistic M/L Uncertainty)."""
    summary_rows = []
    total_sq_err_class = 0.0
    total_sq_err_vortex = 0.0
    total_sq_err_vortex_ml = 0.0
    total_points = 0

    outer_sq_err_class = 0.0
    outer_sq_err_vortex = 0.0

    for gal_id in sorted(galaxies.keys()):
        points = galaxies[gal_id]
        if not points:
            continue
        points_sorted = sorted(points, key=lambda x: x[0])
        n_pts = len(points_sorted)

        sq_err_c = 0.0
        sq_err_v = 0.0
        newton_exceeds_obs = False

        for r_kpc, v_obs, e_vobs, v_gas, v_disk, v_bul in points_sorted:
            v_class = compute_baryonic_velocity(v_gas, v_disk, v_bul)
            v_vortex = compute_vortex_velocity(r_kpc, v_class)

            if v_class > (v_obs + e_vobs):
                newton_exceeds_obs = True

            sq_err_c += (v_obs - v_class) ** 2
            sq_err_v += (v_obs - v_vortex) ** 2

        rmse_class = math.sqrt(sq_err_c / n_pts)
        rmse_vortex = math.sqrt(sq_err_v / n_pts)

        # Evaluate with astrophysical M/L uncertainty
        rmse_vortex_ml, opt_ml_d, opt_ml_b = optimize_stellar_ml(points_sorted, KAPPA_ETHER)

        # Outer-most measurement at R_max
        r_max, v_obs_out, e_out, vg_out, vd_out, vb_out = points_sorted[-1]
        v_class_out = compute_baryonic_velocity(vg_out, vd_out, vb_out)
        v_vortex_out = compute_vortex_velocity(r_max, v_class_out)

        outer_sq_err_class += (v_obs_out - v_class_out) ** 2
        outer_sq_err_vortex += (v_obs_out - v_vortex_out) ** 2

        improvement_pct = ((rmse_class - rmse_vortex) / rmse_class * 100.0) if rmse_class > 0 else 0.0

        summary_rows.append({
            "Galaxy": gal_id,
            "Points": n_pts,
            "R_max_kpc": round(r_max, 2),
            "V_obs_outer": round(v_obs_out, 1),
            "e_Vobs_outer": round(e_out, 1),
            "V_classical_outer": round(v_class_out, 1),
            "V_vortex_outer": round(v_vortex_out, 1),
            "RMSE_Classical": round(rmse_class, 2),
            "RMSE_Vortex_FixedML": round(rmse_vortex, 2),
            "RMSE_Vortex_RealisticML": round(rmse_vortex_ml, 2),
            "Opt_Upsilon_Disk": round(opt_ml_d, 2),
            "Error_Reduction_Pct": round(improvement_pct, 1),
            "Catalog_Mass_Overestimate_Flag": "YES" if newton_exceeds_obs else "NO",
        })

        total_sq_err_class += sq_err_c
        total_sq_err_vortex += sq_err_v
        total_sq_err_vortex_ml += (rmse_vortex_ml ** 2) * n_pts
        total_points += n_pts

    n_gal = max(1, len(summary_rows))
    stats = {
        "n_galaxies": len(summary_rows),
        "total_points": total_points,
        "global_rmse_class": math.sqrt(total_sq_err_class / max(1, total_points)),
        "global_rmse_vortex": math.sqrt(total_sq_err_vortex / max(1, total_points)),
        "global_rmse_vortex_ml": math.sqrt(total_sq_err_vortex_ml / max(1, total_points)),
        "outer_rmse_class": math.sqrt(outer_sq_err_class / n_gal),
        "outer_rmse_vortex": math.sqrt(outer_sq_err_vortex / n_gal),
    }
    return summary_rows, stats


def median_val(values):
    """Computes median using standard Python."""
    if not values:
        return 0.0
    s = sorted(values)
    mid = len(s) // 2
    return s[mid] if len(s) % 2 == 1 else 0.5 * (s[mid - 1] + s[mid])


def export_csv(summary_rows, output_filename="sparc_vortex_results_v2.csv"):
    """Exports full per-galaxy comparison table to CSV."""
    if not summary_rows:
        return None
    try:
        with open(output_filename, "w", newline="", encoding="utf-8") as csvfile:
            writer = csv.DictWriter(csvfile, fieldnames=list(summary_rows[0].keys()))
            writer.writeheader()
            writer.writerows(summary_rows)
        return output_filename
    except OSError:
        return None


def main():
    cli_path = sys.argv[1] if len(sys.argv) > 1 else None
    galaxies, source_label = load_sparc_dataset(cli_path)
    summary_rows, stats = evaluate_galaxies(galaxies)

    n_gal = stats["n_galaxies"]
    improved_fixed = sum(1 for r in summary_rows if r["RMSE_Vortex_FixedML"] < r["RMSE_Classical"])
    improved_outer = sum(
        1 for r in summary_rows
        if abs(r["V_obs_outer"] - r["V_vortex_outer"]) < abs(r["V_obs_outer"] - r["V_classical_outer"])
    )
    improved_ml = sum(1 for r in summary_rows if r["RMSE_Vortex_RealisticML"] < r["RMSE_Classical"])

    med_class = median_val([r["RMSE_Classical"] for r in summary_rows])
    med_vortex = median_val([r["RMSE_Vortex_FixedML"] for r in summary_rows])
    med_vortex_ml = median_val([r["RMSE_Vortex_RealisticML"] for r in summary_rows])

    print("=" * 106)
    print("         SPARC 175-GALAXY VERIFICATION - VORTEX-DYNAMIC WORLD MODEL (NO DARK MATTER)         ")
    print("=" * 106)
    print(f"Data Source : {source_label}")
    print(f"Evaluated   : {n_gal} Galaxies | {stats['total_points']} Radial Points | Universal kappa_ether = {KAPPA_ETHER}")
    print("-" * 106)
    header = (
        f"{'Galaxy':<12} | {'R_max':<6} | {'V_obs':<6} | {'Class.':<7} | "
        f"{'Vortex':<7} | {'RMSE_Cl':<8} | {'RMSE_Vx':<8} | {'RMSE_ML':<8} | {'Red.%':<6}"
    )
    print(header)
    print("-" * 106)

    benchmark_ids = {
        "DDO154", "NGC0247", "UGC00128", "NGC6503", "NGC3198",
        "UGC02885", "NGC2403", "NGC1003", "NGC5907", "F583-4", "F571-V1", "NGC4100"
    }
    if n_gal > 25:
        display_rows = [r for r in summary_rows if r["Galaxy"] in benchmark_ids]
    else:
        display_rows = summary_rows

    for r in display_rows:
        print(
            f"{r['Galaxy']:<12} | "
            f"{r['R_max_kpc']:<6.1f} | "
            f"{r['V_obs_outer']:<6.1f} | "
            f"{r['V_classical_outer']:<7.1f} | "
            f"{r['V_vortex_outer']:<7.1f} | "
            f"{r['RMSE_Classical']:<8.2f} | "
            f"{r['RMSE_Vortex_FixedML']:<8.2f} | "
            f"{r['RMSE_Vortex_RealisticML']:<8.2f} | "
            f"{r['Error_Reduction_Pct']:<6.1f}"
        )

    if n_gal > len(display_rows):
        print(f"... (+ {n_gal - len(display_rows)} additional galaxies evaluated and exported to CSV)")

    print("-" * 106)
    print(f"GLOBAL RMSE (All {stats['total_points']} pts)      : Classical = {stats['global_rmse_class']:.2f} km/s  -->  Vortex (Fixed M/L) = {stats['global_rmse_vortex']:.2f} km/s")
    print(f"OUTER PERIPHERY RMSE (R_max)     : Classical = {stats['outer_rmse_class']:.2f} km/s  -->  Vortex (Fixed M/L) = {stats['outer_rmse_vortex']:.2f} km/s")
    print(f"MEDIAN GALAXY RMSE               : Classical = {med_class:.2f} km/s  -->  Vortex (Fixed M/L) = {med_vortex:.2f} km/s  -->  Realistic M/L = {med_vortex_ml:.2f} km/s")
    print(f"GALAXIES IMPROVED (Outer R_max)  : {improved_outer}/{n_gal} ({improved_outer/n_gal*100:.1f}%)")
    print(f"GALAXIES IMPROVED (Fixed M/L)    : {improved_fixed}/{n_gal} ({improved_fixed/n_gal*100:.1f}%)")
    print(f"GALAXIES IMPROVED (Realistic M/L): {improved_ml}/{n_gal} ({improved_ml/n_gal*100:.1f}%)")
    print("=" * 106)

    csv_path = export_csv(summary_rows)
    if csv_path:
        print(f"Full galaxy-by-galaxy verification table saved to: {csv_path}")


if __name__ == "__main__":
    main()