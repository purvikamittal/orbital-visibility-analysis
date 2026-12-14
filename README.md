# Digantara — Mission Design Engineer Assignment (Question 1)

This repository contains the Python implementation for **Question 1** of the Digantara Mission Design Engineer assignment. It evaluates geometric crossings and optical visibility windows over a 24-hour period (`2025-09-01 00:00:00 UTC` to `2025-09-02 00:00:00 UTC`) for space object **NORAD 63223 (`25052P`)** across both a **space-based tracker** and a **ground-based tracker**.

---

## Repository Structure

```text
digantara-mission-design-assignment/
├── src/
│   ├── __init__.py
│   ├── constants.py        # WGS-84 and astrodynamic constants
│   ├── geometry.py         # GMST rotation, TEME -> ECEF -> SEZ transforms, Sun position, shadow & FoV helpers
│   ├── propagators.py      # SGP4 TLE propagation and J2 secular space-tracker propagation
│   └── main.py             # Main entry point running the 24-hour analysis and printing event tables
├── requirements.txt        # Python dependencies (numpy, sgp4)
├── .gitignore
└── README.md
```

---

## How to Set Up and Run

### 1. Clone or Extract the Repository
```bash
git clone <your-repo-url>
cd digantara-mission-design-assignment
```

### 2. Create and Activate a Virtual Environment (Optional)
```bash
python -m venv .venv
```
- **Windows (PowerShell):**
  ```powershell
  .\.venv\Scripts\Activate.ps1
  ```
  *(If PowerShell blocks `Activate.ps1` due to execution/precedence rules, you can run `.\.venv\Scripts\python.exe` directly without activating.)*
- **macOS / Linux:**
  ```bash
  source .venv/bin/activate
  ```

### 3. Install Dependencies
```bash
pip install -r requirements.txt
```
Or using the virtual environment Python binary directly on Windows:
```powershell
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
```

### 4. Run the Script
From the root of the repository:
```bash
python -m src.main
```
On Windows PowerShell with `.venv`:
```powershell
.\.venv\Scripts\python.exe -m src.main
```

---

## Modeling Assumptions

1. **Time Window & Resolution:**
   - Evaluated from `2025-09-01 00:00:00 UTC` to `2025-09-02 00:00:00 UTC` at a **1-second** step (`86,401` epochs).
   - Because the TLE epoch (`2025-09-01 14:18:15.93 UTC`, day `244.59601767`) falls inside this 24-hour window, SGP4 propagates backward for the first ~14.30 hours and forward for the remaining ~9.70 hours.

2. **Coordinate Frames:**
   - Both the target object (via SGP4) and the space-based tracker are propagated in the **TEME** (True Equator Mean Equinox) frame.
   - For the ground-based station, TEME positions are rotated into **ECEF** using Greenwich Mean Sidereal Time (GMST) and then transformed into the station's local **SEZ** (South–East–Zenith) frame on the WGS-84 ellipsoid. Polar motion and `UT1 - UTC` offsets are omitted.

3. **Space-Based Tracker Geometry & Visibility:**
   - Propagated in TEME from the given circular elements (`SMA = 6878 km`, `Inclination = 97.4 deg`, `Eccentricity = 0`, `RAAN = 72.628 deg`, `Arg of Perigee = 331.7425 deg`, `Mean Anomaly = 0 deg` at `2025-09-01 00:00:00 UTC`) including secular $J_2$ drift.
   - The camera has a **$30^\circ$ full-cone field of view** (`15°` half-angle) pointed along the tracker's instantaneous velocity unit vector ($+\hat{\mathbf{v}}$).
   - **Crossing event:** Target off-boresight angle $\le 15^\circ$.
   - **Visible / detectable event:** Crossing occurs **and** target is sunlit **and** range $< 1000\text{ km}$.

4. **Ground-Based Tracker Geometry & Visibility:**
   - Site at **Latitude `78.9066° N`**, **Longitude `11.88916° E`**, **Altitude `380 m` (MSL)** with a **$70^\circ$ field of regard** measured from zenith, corresponding to an elevation mask of $\text{El} \ge 20^\circ$.
   - **Crossing event:** Target elevation $\ge 20^\circ$.
   - Target illumination uses a cylindrical Earth-shadow model ($R_\oplus = 6378.137\text{ km}$).
   - **Station night** is defined as local geometric solar elevation $\text{El}_{\odot} < 0^\circ$ (Sun below the horizon).
   - **Visible / detectable event:** Crossing occurs **and** target is sunlit **and** station is in night ($\text{El}_{\odot} < 0^\circ$).

---

## Verified Simulation Output

### Space-Based Tracker
- **Total crossings:** `4`
- **Total visible events:** `4`

| Event # | Start Time (UTC) | End Time (UTC) | Min Off-Boresight Angle (deg) | Min Distance (km) | Visible |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `2025-09-01 00:29:34` | `2025-09-01 00:29:42` | 2.72 | 107.88 | **Yes** |
| 2 | `2025-09-01 01:17:02` | `2025-09-01 01:17:06` | 11.52 | 87.02 | **Yes** |
| 3 | `2025-09-01 02:04:25` | `2025-09-01 02:04:31` | 4.00 | 68.42 | **Yes** |
| 4 | `2025-09-01 03:39:17` | `2025-09-01 03:39:19` | 7.45 | 31.66 | **Yes** |

### Ground-Based Tracker ($\text{El} \ge 20^\circ$)
- **Total crossings:** `9`
- **Total visible events:** `4`

| Pass | Start Time (UTC) | End Time (UTC) | Duration (s) | Max El (deg) | Min Range (km) | Station Sun El (deg) | Visible |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `2025-09-01 00:28:04` | `2025-09-01 00:33:04` | 300 | 85.98 | 517.5 | -2.25 to -2.18 | **Yes** |
| 2 | `2025-09-01 02:02:02` | `2025-09-01 02:06:48` | 286 | 56.02 | 612.5 | -0.01 to +0.16 | **Partial** (`02:02:02` to `02:02:26`, 24s) |
| 3 | `2025-09-01 03:35:47` | `2025-09-01 03:40:23` | 276 | 48.27 | 672.5 | +3.57 to +3.77 | No |
| 4 | `2025-09-01 05:09:22` | `2025-09-01 05:14:09` | 287 | 56.55 | 608.9 | +7.90 to +8.12 | No |
| 5 | `2025-09-01 06:43:07` | `2025-09-01 06:48:07` | 300 | 87.34 | 516.5 | +12.29 to +12.51 | No |
| 6 | `2025-09-01 08:17:29` | `2025-09-01 08:22:09` | 280 | 48.90 | 666.0 | +16.06 to +16.21 | No |
| 7 | `2025-09-01 09:53:06` | `2025-09-01 09:55:48` | 162 | 24.63 | 1071.8 | +18.51 to +18.57 | No |
| 8 | `2025-09-01 21:03:12` | `2025-09-01 21:05:12` | 120 | 22.34 | 1143.8 | -1.47 to -1.52 | **Yes** |
| 9 | `2025-09-01 22:36:39` | `2025-09-01 22:41:09` | 270 | 43.82 | 717.5 | -3.05 to -3.08 | **Yes** |