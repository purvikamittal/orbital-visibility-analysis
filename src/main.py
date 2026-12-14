from datetime import datetime, timedelta
import os
import sys
import numpy as np

# Allow running both via `python -m src.main` and `python src/main.py`
if __package__ is None or __package__ == "":
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.geometry import (
    gmst_rad,
    sun_position_teme,
    is_sunlit_cylindrical,
    geodetic_to_ecef,
    teme_to_ecef,
)
from src.propagators import propagate_tle_teme, propagate_space_tracker_teme


def get_intervals(mask: np.ndarray, epochs: list[datetime]) -> list[tuple[int, int, datetime, datetime]]:
    """Extracts contiguous True intervals from a 1D boolean array."""
    padded = np.concatenate(([False], mask, [False]))
    changes = np.diff(padded.astype(int))
    starts = np.where(changes == 1)[0]
    ends = np.where(changes == -1)[0] - 1
    return [(int(s), int(e), epochs[s], epochs[e]) for s, e in zip(starts, ends)]


def main() -> None:
    # Target TLE (NORAD 63223 / 2025-052P)
    line1 = "1 63223U 25052P   25244.59601767  .00010814  00000-0  51235-3 0  9991"
    line2 = "2 63223  97.4217 137.0451 0006365  74.2830 285.9107 15.19475170 25990"

    start_epoch = datetime(2025, 9, 1, 0, 0, 0)
    t_sec = np.arange(0, 86401, 1, dtype=float)
    epochs = [start_epoch + timedelta(seconds=float(s)) for s in t_sec]

    # Propagate target and evaluate sunlight
    r_obj, jd_full = propagate_tle_teme(line1, line2, epochs)
    r_sun = sun_position_teme(jd_full)
    sunlit = is_sunlit_cylindrical(r_obj, r_sun)

    # ---------------------------------------------------------
    # 1. SPACE-BASED TRACKER ANALYSIS
    # ---------------------------------------------------------
    r_sb, v_sb = propagate_space_tracker_teme(t_sec, use_j2=True)
    rel_sb = r_obj - r_sb
    dist_sb = np.linalg.norm(rel_sb, axis=1)
    u_bore = v_sb / np.linalg.norm(v_sb, axis=1, keepdims=True)
    cos_ang = np.clip(np.einsum("ij,ij->i", rel_sb, u_bore) / dist_sb, -1.0, 1.0)
    off_bore_deg = np.degrees(np.arccos(cos_ang))

    # 30-deg full FoV -> 15-deg half-cone angle
    sb_cross = off_bore_deg <= 15.0
    sb_vis = sb_cross & sunlit & (dist_sb < 1000.0)

    sb_c_list = get_intervals(sb_cross, epochs)
    sb_v_list = get_intervals(sb_vis, epochs)

    print("=== SPACE-BASED TRACKER ===")
    print(f"Total crossings: {len(sb_c_list)}")
    for idx, (s_i, e_i, ts, te) in enumerate(sb_c_list, 1):
        print(f"  Crossing {idx}: {ts} UTC -> {te} UTC | Min angle: {off_bore_deg[s_i:e_i+1].min():.2f} deg")
    print(f"Total visible events: {len(sb_v_list)}")
    for idx, (s_i, e_i, ts, te) in enumerate(sb_v_list, 1):
        print(f"  Visible  {idx}: {ts} UTC -> {te} UTC | Min dist: {dist_sb[s_i:e_i+1].min():.2f} km")

    # ---------------------------------------------------------
    # 2. GROUND-BASED TRACKER ANALYSIS
    # ---------------------------------------------------------
    r_site, rot_sez = geodetic_to_ecef(lat_deg=78.9066, lon_deg=11.88916, alt_m=380.0)
    theta = np.array([gmst_rad(j) for j in jd_full])

    r_obj_ecef = teme_to_ecef(r_obj, theta)
    rho_sez = (r_obj_ecef - r_site) @ rot_sez.T
    slant_range = np.linalg.norm(rho_sez, axis=1)
    el_deg = np.degrees(np.arcsin(np.clip(rho_sez[:, 2] / slant_range, -1.0, 1.0)))

    r_sun_ecef = teme_to_ecef(r_sun, theta)
    sun_sez = (r_sun_ecef - r_site) @ rot_sez.T
    sun_el_deg = np.degrees(np.arcsin(np.clip(sun_sez[:, 2] / np.linalg.norm(sun_sez, axis=1), -1.0, 1.0)))

    # 70-deg Field of Regard off zenith => Elevation >= 20 deg; station night => Sun El < 0 deg
    gb_cross = el_deg >= 20.0
    gb_vis = gb_cross & sunlit & (sun_el_deg < 0.0)

    gb_c_list = get_intervals(gb_cross, epochs)
    gb_v_list = get_intervals(gb_vis, epochs)

    print("\n=== GROUND-BASED TRACKER ===")
    print(f"Total crossings: {len(gb_c_list)}")
    for idx, (s_i, e_i, ts, te) in enumerate(gb_c_list, 1):
        print(
            f"  Crossing {idx}: {ts} UTC -> {te} UTC | Dur: {e_i - s_i}s | "
            f"Max El: {el_deg[s_i:e_i+1].max():.2f} deg | Min Range: {slant_range[s_i:e_i+1].min():.1f} km"
        )
    print(f"Total visible events: {len(gb_v_list)}")
    for idx, (s_i, e_i, ts, te) in enumerate(gb_v_list, 1):
        print(
            f"  Visible  {idx}: {ts} UTC -> {te} UTC | Dur: {e_i - s_i}s | "
            f"Max El: {el_deg[s_i:e_i+1].max():.2f} deg | Min Range: {slant_range[s_i:e_i+1].min():.1f} km | "
            f"Sun El: {sun_el_deg[s_i]:.2f} to {sun_el_deg[e_i]:.2f} deg"
        )


if __name__ == "__main__":
    main()
