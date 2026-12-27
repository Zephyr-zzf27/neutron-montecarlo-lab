"""Generate 5 publication-grade vector SVG figures directly from `mclab` simulations.

Exports to `assets/figures/`:
  01-keff-convergence.svg       - 1G critical bare slab k_eff convergence & +/-1s, +/-2s bands
  02-shannon-entropy.svg        - Shannon entropy H_src convergence (point vs uniform source)
  03-variance-reduction-fom.svg - Analog vs Implicit Capture error scaling (N^-1/2) & FOM
  04-2d-pin-lattice-tracks.svg  - Real MC neutron tracks (Fast/Thermal) in 5x5 PWR pin lattice
  05-flux-mesh-heatmap.svg      - Dual 2D thermal flux & fission power heatmap in 7x7 PWR core

No matplotlib dependency: generates crisp, archival white-paper SVG figures directly
from verified NumPy/SciPy Monte Carlo output.
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path
from typing import List, Tuple
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from mclab import (
    BenchmarkSuite,
    CriticalitySolver,
    MaterialLibrary,
    PinLatticeGeometry,
    SlabGeometry,
    TransportEngine,
)

OUT_DIR = ROOT / "assets" / "figures"
OUT_DIR.mkdir(parents=True, exist_ok=True)

# Archival Monograph White-Paper Scientific Palette
PAPER = "#FFFFFF"
PANEL = "#FAF9F6"
INACTIVE_BG = "#F1EFE9"
BORDER = "#E2DFD7"
BORDER_DARK = "#CBC6BA"
AXIS = "#1F2937"
GRID = "#E5E2DA"
INK = "#16181D"
SECONDARY = "#4B5563"
MUTED = "#6B7280"

PRUSSIAN = "#123B5D"       # Primary academic blue (thermal / cumulative mean)
PRUSSIAN_MID = "#3B6E96"   # Secondary cycle collision curve
TERRACOTTA = "#9A3412"     # Oxide terracotta (fast / fission / analog / point-start)
AMBER_OCHRE = "#B45309"    # Burnt amber (fast flight tracks)
PINE = "#1F6E5C"           # Muted pine (exact reference / stationary bounds)
VIOLET = "#5B4B8A"         # Slate violet (theoretical ceiling / epithermal)
CRIMSON = "#B91C1C"        # Crimson limit (B4C control rod / capture)


def svg_header(width: int, height: int, title: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" role="img" aria-label="{title}">\n'
        f"  <defs>\n"
        f"    <style>\n"
        f'      .title {{ font: 600 17px "Georgia", "Newsreader", "Times New Roman", serif; fill: {INK}; }}\n'
        f'      .subtitle {{ font: 400 11.5px "Inter", "Segoe UI", system-ui, -apple-system, sans-serif; fill: {SECONDARY}; }}\n'
        f'      .axis-label {{ font: 600 12px "Inter", "Segoe UI", system-ui, sans-serif; fill: {INK}; }}\n'
        f'      .tick {{ font: 400 10.5px "JetBrains Mono", "Cascadia Code", Consolas, monospace; fill: {SECONDARY}; }}\n'
        f'      .mono {{ font: 600 11px "JetBrains Mono", "Cascadia Code", Consolas, monospace; fill: {INK}; }}\n'
        f'      .legend {{ font: 500 11px "Inter", "Segoe UI", system-ui, sans-serif; fill: {INK}; }}\n'
        f'      .kicker {{ font: 700 10.5px "Inter", "Segoe UI", system-ui, sans-serif; letter-spacing: 0.06em; fill: {PRUSSIAN}; }}\n'
        f"    </style>\n"
        f"  </defs>\n"
        f'  <rect width="{width}" height="{height}" rx="4" fill="{PAPER}" stroke="{BORDER}" stroke-width="1.2"/>\n'
    )


def lerp_color(c1: Tuple[int, int, int], c2: Tuple[int, int, int], t: float) -> str:
    t = min(max(t, 0.0), 1.0)
    r = int(round(c1[0] + (c2[0] - c1[0]) * t))
    g = int(round(c1[1] + (c2[1] - c1[1]) * t))
    b = int(round(c1[2] + (c2[2] - c1[2]) * t))
    return f"#{r:02X}{g:02X}{b:02X}"


def colormap_thermal(t: float) -> str:
    """Sequential archival Prussian Blue ramp on white paper (low -> high thermal flux)."""
    stops = [
        (0.00, (248, 250, 252)),  # #F8FAFC (B4C thermal depression)
        (0.25, (217, 231, 243)),  # #D9E7F3
        (0.52, (132, 173, 206)),  # #84ADCE
        (0.78, (39, 94, 138)),    # #275E8A
        (1.00, (14, 48, 78)),     # #0E304E (peak moderator thermal flux)
    ]
    t = min(max(t, 0.0), 1.0)
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            return lerp_color(c0, c1, (t - t0) / max(t1 - t0, 1e-9))
    return "#0E304E"


def colormap_fission(t: float) -> str:
    """Sequential archival Oxide Terracotta ramp on warm ivory paper (low -> peak fission rate)."""
    stops = [
        (0.00, (250, 249, 246)),  # #FAF9F6 (non-fissile water / B4C rod)
        (0.22, (242, 229, 210)),  # #F2E5D2
        (0.50, (219, 156, 102)),  # #DB9C66
        (0.78, (176, 76, 33)),    # #B04C21
        (1.00, (112, 34, 13)),    # #70220D (peak UO2 fuel pin power)
    ]
    t = min(max(t, 0.0), 1.0)
    for i in range(len(stops) - 1):
        t0, c0 = stops[i]
        t1, c1 = stops[i + 1]
        if t <= t1:
            return lerp_color(c0, c1, (t - t0) / max(t1 - t0, 1e-9))
    return "#70220D"


def generate_01_keff_convergence() -> dict:
    """Figure 1: 1-Group Critical Bare Slab k_eff convergence with +/-1s, +/-2s bands."""
    bm = BenchmarkSuite.critical_bare_slab_1g(1.40)
    slab = SlabGeometry(bm.dimension, bm.material, left_bc="vacuum", right_bc="vacuum")
    solver = CriticalitySolver(
        slab,
        n_particles=1200,
        n_inactive=20,
        n_active=80,
        implicit_capture=True,
        anisotropic=False,
        seed=202601,
    )
    res = solver.run()

    W, H = 960, 520
    L, R, T, B = 84, 34, 82, 72
    pw, ph = W - L - R, H - T - B
    n_tot = res.total_cycles

    y_min = min(0.92, float(np.min(res.k_col_history)) - 0.015)
    y_max = max(1.08, float(np.max(res.k_col_history)) + 0.015)
    y_min = math.floor(y_min * 50) / 50.0
    y_max = math.ceil(y_max * 50) / 50.0

    def sx(cycle: float) -> float:
        return L + (cycle / max(n_tot - 1, 1)) * pw

    def sy(val: float) -> float:
        return T + ph - ((val - y_min) / max(y_max - y_min, 1e-9)) * ph

    parts = [svg_header(W, H, "Monte Carlo k_eff Convergence Benchmark")]
    parts.append(
        f'  <text x="{L}" y="36" class="title">'
        f"Power-Iteration k_eff Convergence — 1-Group Critical Bare Slab (LA-13511, c = 1.40)</text>"
    )
    parts.append(
        f'  <text x="{L}" y="58" class="subtitle">'
        f"Peierls integral-transport L_c = {bm.dimension:.4f} cm | N = {res.n_particles:,} histories/cycle | "
        f"{res.n_inactive} inactive + {res.n_active} active cycles | Implicit Capture</text>"
    )

    # Inactive vs Active background bands
    x_act = sx(res.n_inactive)
    parts.append(
        f'  <rect x="{L}" y="{T}" width="{x_act - L:.1f}" height="{ph}" fill="{INACTIVE_BG}"/>'
    )
    parts.append(
        f'  <rect x="{x_act:.1f}" y="{T}" width="{L + pw - x_act:.1f}" height="{ph}" fill="{PAPER}"/>'
    )

    # Grid lines
    n_yticks = 6
    for i in range(n_yticks + 1):
        val = y_min + (y_max - y_min) * i / n_yticks
        yy = sy(val)
        parts.append(
            f'  <line x1="{L}" y1="{yy:.1f}" x2="{L + pw}" y2="{yy:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{L - 10}" y="{yy + 4:.1f}" text-anchor="end" class="tick">{val:.3f}</text>'
        )

    for cyc in range(0, n_tot + 1, 10):
        xx = sx(min(cyc, n_tot - 1))
        parts.append(
            f'  <line x1="{xx:.1f}" y1="{T}" x2="{xx:.1f}" y2="{T + ph}" stroke="{GRID}" stroke-width="1" stroke-dasharray="3,4"/>'
        )
        parts.append(
            f'  <text x="{xx:.1f}" y="{T + ph + 20}" text-anchor="middle" class="tick">{cyc}</text>'
        )

    # Inactive / Active separator
    parts.append(
        f'  <line x1="{x_act:.1f}" y1="{T}" x2="{x_act:.1f}" y2="{T + ph}" stroke="{TERRACOTTA}" stroke-width="1.3" stroke-dasharray="5,4"/>'
    )
    parts.append(
        f'  <text x="{(L + x_act) / 2:.1f}" y="{T + 18}" text-anchor="middle" class="tick" style="fill:{TERRACOTTA};font-weight:600">INACTIVE</text>'
    )
    parts.append(
        f'  <text x="{x_act + 12:.1f}" y="{T + 18}" class="tick" style="fill:{PRUSSIAN};font-weight:600">ACTIVE TALLY CYCLES</text>'
    )

    # Exact reference k = 1.0000
    y_exact = sy(1.0)
    parts.append(
        f'  <line x1="{L}" y1="{y_exact:.1f}" x2="{L + pw}" y2="{y_exact:.1f}" stroke="{PINE}" stroke-width="1.6" stroke-dasharray="7,4"/>'
    )

    # +/- 2 sigma and +/- 1 sigma envelopes on active running mean
    if res.n_active >= 4:
        for mult, alpha in [(2.0, "0.10"), (1.0, "0.20")]:
            upper = []
            lower = []
            for j in range(1, res.n_active):
                xx = sx(res.n_inactive + j)
                m = float(res.running_k_mean[j])
                s = float(res.running_k_std[j])
                upper.append(f"{xx:.1f},{sy(min(m + mult * s, y_max)):.1f}")
                lower.append(f"{xx:.1f},{sy(max(m - mult * s, y_min)):.1f}")
            poly = " ".join(upper + list(reversed(lower)))
            parts.append(f'  <polygon points="{poly}" fill="{PRUSSIAN}" fill-opacity="{alpha}"/>')

    # Cycle-by-cycle k_col and k_tl polylines
    pts_col = " ".join(f"{sx(c):.1f},{sy(float(res.k_col_history[c])):.1f}" for c in range(n_tot))
    pts_tl = " ".join(f"{sx(c):.1f},{sy(float(res.k_tl_history[c])):.1f}" for c in range(n_tot))
    parts.append(
        f'  <polyline points="{pts_col}" fill="none" stroke="{PRUSSIAN_MID}" stroke-width="1.05" stroke-opacity="0.52"/>'
    )
    parts.append(
        f'  <polyline points="{pts_tl}" fill="none" stroke="{AMBER_OCHRE}" stroke-width="1.0" stroke-opacity="0.38"/>'
    )

    # Scatter dots for cycle k_col
    for c in range(n_tot):
        parts.append(
            f'  <circle cx="{sx(c):.1f}" cy="{sy(float(res.k_col_history[c])):.1f}" r="2.1" fill="{PRUSSIAN_MID}" fill-opacity="0.65"/>'
        )

    # Running cumulative active mean
    pts_run = " ".join(
        f"{sx(res.n_inactive + j):.1f},{sy(float(res.running_k_mean[j])):.1f}"
        for j in range(res.n_active)
    )
    parts.append(
        f'  <polyline points="{pts_run}" fill="none" stroke="{PRUSSIAN}" stroke-width="2.6"/>'
    )

    # Frame & axis titles
    parts.append(
        f'  <rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="none" stroke="{AXIS}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{L + pw / 2:.1f}" y="{H - 22}" text-anchor="middle" class="axis-label">'
        f"Criticality Generation / Cycle Index</text>"
    )
    parts.append(
        f'  <text x="24" y="{T + ph / 2:.1f}" text-anchor="middle" class="axis-label" '
        f'transform="rotate(-90 24 {T + ph / 2:.1f})">Effective Multiplication Factor k_eff</text>'
    )

    # Summary box (top right)
    bx, by, bw, bh = L + pw - 276, T + 12, 264, 108
    parts.append(
        f'  <rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="4" fill="{PANEL}" fill-opacity="0.96" stroke="{BORDER_DARK}" stroke-width="1"/>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 24}" class="mono" style="fill:{PRUSSIAN}">k_comb = {res.k_comb_mean:.5f} ± {res.k_comb_std:.5f}</text>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 44}" class="tick">k_col  = {res.k_col_mean:.5f} ± {res.k_col_std:.5f}</text>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 62}" class="tick">k_tl   = {res.k_tl_mean:.5f} ± {res.k_tl_std:.5f}</text>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 80}" class="tick" style="fill:{PINE};font-weight:600">Exact  = 1.00000  (Diff = {bm.diffusion_keff:.4f})</text>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 98}" class="tick">FOM    = {res.figure_of_merit:,.0f} s⁻¹</text>'
    )

    # Legend (bottom left inside plot)
    lx, ly = L + 16, T + ph - 24
    parts.append(
        f'  <rect x="{lx - 8}" y="{ly - 14}" width="464" height="26" rx="4" fill="{PAPER}" fill-opacity="0.95" stroke="{BORDER_DARK}" stroke-width="1"/>'
    )
    parts.append(
        f'  <line x1="{lx}" y1="{ly}" x2="{lx + 20}" y2="{ly}" stroke="{PRUSSIAN}" stroke-width="2.6"/>'
    )
    parts.append(f'  <text x="{lx + 26}" y="{ly + 4}" class="legend">Cumulative Mean (±1σ/±2σ)</text>')
    parts.append(
        f'  <line x1="{lx + 198}" y1="{ly}" x2="{lx + 216}" y2="{ly}" stroke="{PRUSSIAN_MID}" stroke-width="1.4"/>'
    )
    parts.append(f'  <text x="{lx + 222}" y="{ly + 4}" class="legend">Cycle k_col</text>')
    parts.append(
        f'  <line x1="{lx + 302}" y1="{ly}" x2="{lx + 320}" y2="{ly}" stroke="{PINE}" stroke-width="1.6" stroke-dasharray="5,3"/>'
    )
    parts.append(f'  <text x="{lx + 326}" y="{ly + 4}" class="legend">Exact k = 1.0</text>')

    parts.append("</svg>\n")
    (OUT_DIR / "01-keff-convergence.svg").write_text("\n".join(parts), encoding="utf-8")
    return {
        "k_comb": res.k_comb_mean,
        "k_comb_std": res.k_comb_std,
        "L_crit": bm.dimension,
        "k_diff": bm.diffusion_keff,
        "fom": res.figure_of_merit,
    }


def generate_02_shannon_entropy() -> dict:
    """Figure 2: Shannon Entropy H_src convergence (Corner Point Source vs Uniform Source)."""
    rods = [(1, 1), (1, 5), (3, 3), (5, 1), (5, 5)]
    lat = PinLatticeGeometry(
        n_pins=7,
        fuel_material=MaterialLibrary.uo2_fuel(3.5),
        moderator_material=MaterialLibrary.light_water(0.72),
        control_rod_positions=rods,
        boundary_bc="reflective",
        mesh_subdivision=1,
    )
    n_fissile_pins = len(lat.fuel_pin_coordinates())
    h_max = math.log2(n_fissile_pins)

    res_point = CriticalitySolver(
        lat, n_particles=800, n_inactive=25, n_active=35, seed=202602
    ).run(initial_source="point")
    res_unif = CriticalitySolver(
        lat, n_particles=800, n_inactive=25, n_active=35, seed=202603
    ).run(initial_source="uniform")

    W, H = 960, 500
    L, R, T, B = 84, 34, 82, 72
    pw, ph = W - L - R, H - T - B
    n_tot = res_point.total_cycles
    y_min, y_max = 0.0, math.ceil((h_max + 0.4) * 2) / 2.0

    def sx(c: float) -> float:
        return L + (c / max(n_tot - 1, 1)) * pw

    def sy(v: float) -> float:
        return T + ph - ((v - y_min) / (y_max - y_min)) * ph

    h_stat = float(np.mean(res_unif.shannon_entropy[25:]))
    h_std = float(np.std(res_unif.shannon_entropy[25:], ddof=1))

    parts = [svg_header(W, H, "Shannon Entropy Fission Source Convergence")]
    parts.append(
        f'  <text x="{L}" y="36" class="title">'
        f"Shannon Entropy H_src Source Convergence — 7×7 Heterogeneous PWR Assembly</text>"
    )
    parts.append(
        f'  <text x="{L}" y="58" class="subtitle">'
        f"H_src = −Σ p_j log₂(p_j) over {n_fissile_pins} fissile UO₂ pins (5 B₄C control rods inserted) | "
        f"Point-source cold start vs Uniform initialization</text>"
    )

    x_act = sx(25)
    parts.append(
        f'  <rect x="{L}" y="{T}" width="{x_act - L:.1f}" height="{ph}" fill="{INACTIVE_BG}"/>'
    )
    parts.append(
        f'  <rect x="{x_act:.1f}" y="{T}" width="{L + pw - x_act:.1f}" height="{ph}" fill="{PAPER}"/>'
    )

    # Stationary entropy +/- 1 sigma band
    y_hi = sy(h_stat + h_std)
    y_lo = sy(h_stat - h_std)
    parts.append(
        f'  <rect x="{L}" y="{y_hi:.1f}" width="{pw}" height="{y_lo - y_hi:.1f}" fill="{PINE}" fill-opacity="0.14"/>'
    )

    # Grid
    for v in np.arange(0.0, y_max + 0.01, 1.0):
        yy = sy(float(v))
        parts.append(
            f'  <line x1="{L}" y1="{yy:.1f}" x2="{L + pw}" y2="{yy:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{L - 10}" y="{yy + 4:.1f}" text-anchor="end" class="tick">{v:.1f}</text>'
        )

    for cyc in range(0, n_tot + 1, 10):
        xx = sx(min(cyc, n_tot - 1))
        parts.append(
            f'  <line x1="{xx:.1f}" y1="{T}" x2="{xx:.1f}" y2="{T + ph}" stroke="{GRID}" stroke-width="1" stroke-dasharray="3,4"/>'
        )
        parts.append(
            f'  <text x="{xx:.1f}" y="{T + ph + 20}" text-anchor="middle" class="tick">{cyc}</text>'
        )

    # Max entropy theoretical bound log2(44)
    y_ceil = sy(h_max)
    parts.append(
        f'  <line x1="{L}" y1="{y_ceil:.1f}" x2="{L + pw}" y2="{y_ceil:.1f}" stroke="{VIOLET}" stroke-width="1.4" stroke-dasharray="6,4"/>'
    )
    parts.append(
        f'  <text x="{L + pw - 8}" y="{y_ceil - 7:.1f}" text-anchor="end" class="tick" style="fill:{VIOLET};font-weight:600">'
        f"Uniform Ceiling log₂({n_fissile_pins}) = {h_max:.2f} bits</text>"
    )

    # Stationary mean line
    y_stat = sy(h_stat)
    parts.append(
        f'  <line x1="{L}" y1="{y_stat:.1f}" x2="{L + pw}" y2="{y_stat:.1f}" stroke="{PINE}" stroke-width="1.3" stroke-dasharray="4,4"/>'
    )

    # Inactive separator
    parts.append(
        f'  <line x1="{x_act:.1f}" y1="{T}" x2="{x_act:.1f}" y2="{T + ph}" stroke="{TERRACOTTA}" stroke-width="1.3" stroke-dasharray="5,4"/>'
    )
    parts.append(
        f'  <text x="{x_act + 10:.1f}" y="{T + ph - 14}" class="tick" style="fill:{TERRACOTTA};font-weight:600">'
        f"Cycle 25: Source Stationarity Reached</text>"
    )

    # Uniform source curve
    pts_u = " ".join(
        f"{sx(c):.1f},{sy(float(res_unif.shannon_entropy[c])):.1f}" for c in range(n_tot)
    )
    parts.append(
        f'  <polyline points="{pts_u}" fill="none" stroke="{PRUSSIAN}" stroke-width="2.1"/>'
    )

    # Point source curve (cold start from 0.0 bits)
    pts_p = " ".join(
        f"{sx(c):.1f},{sy(float(res_point.shannon_entropy[c])):.1f}" for c in range(n_tot)
    )
    parts.append(
        f'  <polyline points="{pts_p}" fill="none" stroke="{TERRACOTTA}" stroke-width="2.5"/>'
    )
    for c in range(0, n_tot, 2):
        parts.append(
            f'  <circle cx="{sx(c):.1f}" cy="{sy(float(res_point.shannon_entropy[c])):.1f}" '
            f'r="2.9" fill="{TERRACOTTA}" stroke="{PAPER}" stroke-width="1"/>'
        )

    parts.append(
        f'  <rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="none" stroke="{AXIS}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{L + pw / 2:.1f}" y="{H - 22}" text-anchor="middle" class="axis-label">Power-Iteration Cycle</text>'
    )
    parts.append(
        f'  <text x="24" y="{T + ph / 2:.1f}" text-anchor="middle" class="axis-label" '
        f'transform="rotate(-90 24 {T + ph / 2:.1f})">Shannon Entropy H_src (bits)</text>'
    )

    # Summary box (lower right)
    bx, by, bw, bh = L + pw - 298, T + ph - 134, 286, 92
    parts.append(
        f'  <rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="4" fill="{PANEL}" fill-opacity="0.96" stroke="{BORDER_DARK}" stroke-width="1"/>'
    )
    parts.append(
        f'  <line x1="{bx + 14}" y1="{by + 22}" x2="{bx + 36}" y2="{by + 22}" stroke="{TERRACOTTA}" stroke-width="2.5"/>'
    )
    parts.append(
        f'  <text x="{bx + 44}" y="{by + 26}" class="legend">Corner Point Start (H₀ = 0.00 bits)</text>'
    )
    parts.append(
        f'  <line x1="{bx + 14}" y1="{by + 44}" x2="{bx + 36}" y2="{by + 44}" stroke="{PRUSSIAN}" stroke-width="2.1"/>'
    )
    parts.append(
        f'  <text x="{bx + 44}" y="{by + 48}" class="legend">Uniform Pin Start (H₀ = {res_unif.shannon_entropy[0]:.2f} bits)</text>'
    )
    parts.append(
        f'  <text x="{bx + 14}" y="{by + 74}" class="mono" style="fill:{PINE}">Converged H_stat = {h_stat:.3f} ± {h_std:.3f} bits</text>'
    )

    parts.append("</svg>\n")
    (OUT_DIR / "02-shannon-entropy.svg").write_text("\n".join(parts), encoding="utf-8")
    return {
        "h_stat": h_stat,
        "h_std": h_std,
        "h_max": h_max,
        "k_rodded_7x7": res_unif.k_comb_mean,
    }


def generate_03_variance_reduction() -> dict:
    """Figure 3: Analog vs Implicit Capture relative error vs N^(-1/2) & FOM."""
    mat = MaterialLibrary.one_group("VRSlab", sigma_s=0.62, sigma_a=0.38, sigma_f=0.22, nu=2.43)
    slab = SlabGeometry(2.8, mat, left_bc="vacuum", right_bc="vacuum")

    ns = [250, 500, 1000, 2000, 4000, 8000]
    err_ana: List[float] = []
    err_imp: List[float] = []
    fom_ana = 0.0
    fom_imp = 0.0

    for idx, n in enumerate(ns):
        rng_a = np.random.default_rng(3000 + idx)
        rng_i = np.random.default_rng(4000 + idx)
        src_pos = slab.sample_uniform_fission_source(rng_a, n)
        src_grp = np.zeros(n, dtype=np.int64)

        eng_a = TransportEngine(slab, implicit_capture=False, anisotropic=False)
        t0 = time.perf_counter()
        _, (col_a, _) = eng_a.transport_batch(src_pos, src_grp, rng_a, return_per_history_scores=True)
        dt_a = max(time.perf_counter() - t0, 1e-6)
        rel_a = float(np.std(col_a, ddof=1) / math.sqrt(n) / max(np.mean(col_a), 1e-9))
        err_ana.append(rel_a)

        eng_i = TransportEngine(slab, implicit_capture=True, anisotropic=False, weight_cutoff=0.20)
        t1 = time.perf_counter()
        _, (col_i, _) = eng_i.transport_batch(src_pos, src_grp, rng_i, return_per_history_scores=True)
        dt_i = max(time.perf_counter() - t1, 1e-6)
        rel_i = float(np.std(col_i, ddof=1) / math.sqrt(n) / max(np.mean(col_i), 1e-9))
        err_imp.append(rel_i)

        if n == ns[-1]:
            fom_ana = 1.0 / (rel_a * rel_a * dt_a)
            fom_imp = 1.0 / (rel_i * rel_i * dt_i)

    vr_factor = (err_ana[-1] / max(err_imp[-1], 1e-12)) ** 2

    W, H = 960, 500
    L, R, T, B = 88, 36, 82, 72
    pw, ph = W - L - R, H - T - B

    lx_min, lx_max = math.log10(200), math.log10(10000)
    ly_min, ly_max = math.log10(0.004), math.log10(0.15)

    def sx(n: float) -> float:
        return L + ((math.log10(n) - lx_min) / (lx_max - lx_min)) * pw

    def sy(e: float) -> float:
        return T + ph - ((math.log10(e) - ly_min) / (ly_max - ly_min)) * ph

    parts = [svg_header(W, H, "Variance Reduction Scaling and Figure of Merit")]
    parts.append(
        f'  <text x="{L}" y="36" class="title">'
        f"Central Limit Theorem Scaling (N⁻¹/²) — Analog vs Implicit Capture</text>"
    )
    parts.append(
        f'  <text x="{L}" y="58" class="subtitle">'
        f"Relative Standard Error R = σ / μ on 1-group multiplying slab | "
        f"Variance Reduction = {vr_factor:.2f}× | Russian Roulette w_cut = 0.20</text>"
    )

    parts.append(f'  <rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="{PAPER}"/>')

    # Log grid ticks
    for v in [0.005, 0.01, 0.02, 0.05, 0.10]:
        yy = sy(v)
        parts.append(
            f'  <line x1="{L}" y1="{yy:.1f}" x2="{L + pw}" y2="{yy:.1f}" stroke="{GRID}" stroke-width="1"/>'
        )
        parts.append(
            f'  <text x="{L - 10}" y="{yy + 4:.1f}" text-anchor="end" class="tick">{v * 100:.1f}%</text>'
        )

    for n in [250, 500, 1000, 2000, 4000, 8000]:
        xx = sx(n)
        parts.append(
            f'  <line x1="{xx:.1f}" y1="{T}" x2="{xx:.1f}" y2="{T + ph}" stroke="{GRID}" stroke-width="1" stroke-dasharray="3,4"/>'
        )
        parts.append(
            f'  <text x="{xx:.1f}" y="{T + ph + 20}" text-anchor="middle" class="tick">{n:,}</text>'
        )

    # Reference N^(-1/2) slope line anchored at Analog N=1000
    c_ref = err_ana[2] * math.sqrt(ns[2])
    parts.append(
        f'  <line x1="{sx(240):.1f}" y1="{sy(c_ref / math.sqrt(240)):.1f}" '
        f'x2="{sx(8500):.1f}" y2="{sy(c_ref / math.sqrt(8500)):.1f}" '
        f'stroke="{MUTED}" stroke-width="1.3" stroke-dasharray="6,4"/>'
    )
    parts.append(
        f'  <text x="{sx(3100):.1f}" y="{sy(c_ref / math.sqrt(3100)) - 12:.1f}" class="tick" style="fill:{SECONDARY}">'
        f"Theoretical Slope ∝ N⁻¹/²</text>"
    )

    # Shaded gap showing variance reduction
    upper_pts = [f"{sx(n):.1f},{sy(e):.1f}" for n, e in zip(ns, err_ana)]
    lower_pts = [f"{sx(n):.1f},{sy(e):.1f}" for n, e in zip(ns, err_imp)]
    parts.append(
        f'  <polygon points="{" ".join(upper_pts + list(reversed(lower_pts)))}" fill="{PRUSSIAN}" fill-opacity="0.08"/>'
    )

    # Polylines & markers
    parts.append(
        f'  <polyline points="{" ".join(upper_pts)}" fill="none" stroke="{TERRACOTTA}" stroke-width="2.3"/>'
    )
    parts.append(
        f'  <polyline points="{" ".join(lower_pts)}" fill="none" stroke="{PRUSSIAN}" stroke-width="2.6"/>'
    )

    for n, ea, ei in zip(ns, err_ana, err_imp):
        x_pt = sx(n)
        y_a = sy(ea)
        y_i = sy(ei)
        parts.append(
            f'  <rect x="{x_pt - 3.6:.1f}" y="{y_a - 3.6:.1f}" width="7.2" height="7.2" '
            f'fill="{TERRACOTTA}" stroke="{PAPER}" stroke-width="1.3"/>'
        )
        parts.append(
            f'  <circle cx="{x_pt:.1f}" cy="{y_i:.1f}" r="4.3" fill="{PRUSSIAN}" stroke="{PAPER}" stroke-width="1.3"/>'
        )

    parts.append(
        f'  <rect x="{L}" y="{T}" width="{pw}" height="{ph}" fill="none" stroke="{AXIS}" stroke-width="1.2"/>'
    )
    parts.append(
        f'  <text x="{L + pw / 2:.1f}" y="{H - 22}" text-anchor="middle" class="axis-label">'
        f"Number of Simulated Neutron Histories N (Log Scale)</text>"
    )
    parts.append(
        f'  <text x="24" y="{T + ph / 2:.1f}" text-anchor="middle" class="axis-label" '
        f'transform="rotate(-90 24 {T + ph / 2:.1f})">Relative Standard Error R = σ / μ (Log Scale)</text>'
    )

    # Callout card
    bx, by, bw, bh = L + pw - 332, T + 18, 318, 114
    parts.append(
        f'  <rect x="{bx}" y="{by}" width="{bw}" height="{bh}" rx="4" fill="{PANEL}" fill-opacity="0.96" stroke="{BORDER_DARK}" stroke-width="1"/>'
    )
    parts.append(
        f'  <rect x="{bx + 16}" y="{by + 20}" width="7.5" height="7.5" fill="{TERRACOTTA}"/>'
    )
    parts.append(
        f'  <text x="{bx + 34}" y="{by + 28}" class="legend">Analog MC (R@8k = {err_ana[-1] * 100:.2f}%)</text>'
    )
    parts.append(f'  <circle cx="{bx + 20}" cy="{by + 48}" r="4.2" fill="{PRUSSIAN}"/>')
    parts.append(
        f'  <text x="{bx + 34}" y="{by + 52}" class="legend">Implicit Capture (R@8k = {err_imp[-1] * 100:.2f}%)</text>'
    )
    parts.append(
        f'  <text x="{bx + 16}" y="{by + 80}" class="mono" style="fill:{PINE}">Variance Reduction: {vr_factor:.2f}× lower σ²</text>'
    )
    parts.append(
        f'  <text x="{bx + 16}" y="{by + 100}" class="tick">FOM (Implicit) = {fom_imp:,.0f} vs Analog {fom_ana:,.0f} s⁻¹</text>'
    )

    parts.append("</svg>\n")
    (OUT_DIR / "03-variance-reduction-fom.svg").write_text("\n".join(parts), encoding="utf-8")
    return {"vr_factor": vr_factor, "fom_imp": fom_imp, "fom_ana": fom_ana}


def generate_04_2d_pin_lattice_tracks() -> dict:
    """Figure 4: Real Monte Carlo Neutron Tracks in 5x5 Heterogeneous PWR Pin Lattice."""
    rods = [(1, 1), (1, 3), (2, 2), (3, 1), (3, 3)]
    lat = PinLatticeGeometry(
        n_pins=5,
        pitch=1.26,
        fuel_radius=0.4096,
        clad_radius=0.4750,
        rod_radius=0.4500,
        fuel_material=MaterialLibrary.uo2_fuel(3.8),
        moderator_material=MaterialLibrary.light_water(0.72),
        control_rod_positions=rods,
        boundary_bc="reflective",
    )
    solver = CriticalitySolver(
        lat,
        n_particles=220,
        n_inactive=10,
        n_active=12,
        implicit_capture=False,
        anisotropic=True,
        seed=202604,
    )
    res = solver.run(record_final_cycle_tracks=True, max_tracks_recorded=12000)

    histories: List[List] = []
    cur: List = []
    for seg in res.tracks:
        cur.append(seg)
        if seg.event in ("fission", "capture", "leak"):
            histories.append(cur)
            cur = []
    fiss_hists = [h for h in histories if h[-1].event == "fission"]
    cap_hists = [h for h in histories if h[-1].event == "capture"]
    selected_hists = fiss_hists[:16] + cap_hists[:12]
    plotted_tracks = [seg for h in selected_hists for seg in h]
    all_fissions = [h[-1] for h in fiss_hists[:55]]
    all_captures = [h[-1] for h in cap_hists[:45]]

    W, H = 960, 640
    ox, oy = 56, 86
    board = 510.0
    scale = board / lat.width

    def px(x: float) -> float:
        return ox + x * scale

    def py(y: float) -> float:
        return oy + y * scale

    parts = [svg_header(W, H, "2D PWR Pin Lattice Monte Carlo Neutron Tracks")]
    parts.append(
        f'  <text x="{ox}" y="36" class="title">'
        f"Monte Carlo Neutron Transport Tracks — 5×5 Heterogeneous PWR Pin Lattice</text>"
    )
    parts.append(
        f'  <text x="{ox}" y="58" class="subtitle">'
        f"Exact CSG ray-tracing | 20 UO₂ fuel pins (3.8 wt% ²³⁵U) + Zircaloy-4 clad + H₂O moderator + 5 B₄C rods</text>"
    )

    parts.append(
        f'  <defs><clipPath id="latClip"><rect x="{ox}" y="{oy}" width="{board}" height="{board}"/></clipPath></defs>'
    )

    # Moderator water pool (archival schematic blue-gray)
    parts.append(
        f'  <rect x="{ox}" y="{oy}" width="{board}" height="{board}" fill="#EDF3F8" stroke="{AXIS}" stroke-width="1.5"/>'
    )

    # Pitch gridlines
    for i in range(1, lat.n_pins):
        gx = px(i * lat.pitch)
        gy = py(i * lat.pitch)
        parts.append(
            f'  <line x1="{gx:.1f}" y1="{oy}" x2="{gx:.1f}" y2="{oy + board}" stroke="#C9D7E4" stroke-width="1"/>'
        )
        parts.append(
            f'  <line x1="{ox}" y1="{gy:.1f}" x2="{ox + board}" y2="{gy:.1f}" stroke="#C9D7E4" stroke-width="1"/>'
        )

    # Draw pins & control rods
    for r in range(lat.n_pins):
        for c in range(lat.n_pins):
            cx, cy = lat.cell_center(r, c)
            x_c, y_c = px(cx), py(cy)
            if (r, c) in lat.control_rods:
                rr = lat.rod_radius * scale
                parts.append(
                    f'  <circle cx="{x_c:.1f}" cy="{y_c:.1f}" r="{rr:.1f}" fill="#FDE8E8" stroke="#991B1B" stroke-width="1.8"/>'
                )
                parts.append(
                    f'  <circle cx="{x_c:.1f}" cy="{y_c:.1f}" r="{rr * 0.50:.1f}" fill="{CRIMSON}" fill-opacity="0.14"/>'
                )
                parts.append(
                    f'  <text x="{x_c:.1f}" y="{y_c + 3.5:.1f}" text-anchor="middle" class="tick" style="fill:#991B1B;font-weight:700">B₄C</text>'
                )
            else:
                rc = lat.clad_radius * scale
                rf = lat.fuel_radius * scale
                parts.append(
                    f'  <circle cx="{x_c:.1f}" cy="{y_c:.1f}" r="{rc:.1f}" fill="#E5E3DC" stroke="#6B7280" stroke-width="1.1"/>'
                )
                parts.append(
                    f'  <circle cx="{x_c:.1f}" cy="{y_c:.1f}" r="{rf:.1f}" fill="#F3ECE1" stroke="#8B6B43" stroke-width="1.2"/>'
                )

    # Overlay simulated Monte Carlo tracks
    parts.append('  <g clip-path="url(#latClip)">')
    fission_pts: List[Tuple[float, float]] = [(px(s.x1), py(s.y1)) for s in all_fissions]
    capture_pts: List[Tuple[float, float]] = [(px(s.x1), py(s.y1)) for s in all_captures]

    for seg in plotted_tracks[:750]:
        x0, y0, x1, y1 = px(seg.x0), py(seg.y0), px(seg.x1), py(seg.y1)
        if seg.group == 0:
            color = AMBER_OCHRE
            opacity = "0.58"
            sw = "1.15"
        else:
            color = PRUSSIAN
            opacity = "0.68"
            sw = "1.30"
        parts.append(
            f'    <line x1="{x0:.1f}" y1="{y0:.1f}" x2="{x1:.1f}" y2="{y1:.1f}" '
            f'stroke="{color}" stroke-opacity="{opacity}" stroke-width="{sw}" stroke-linecap="round"/>'
        )

    # Capture crosshairs (crimson)
    for cx, cy in capture_pts:
        parts.append(
            f'    <line x1="{cx - 3.6:.1f}" y1="{cy:.1f}" x2="{cx + 3.6:.1f}" y2="{cy:.1f}" stroke="{CRIMSON}" stroke-width="1.4"/>'
        )
        parts.append(
            f'    <line x1="{cx:.1f}" y1="{cy - 3.6:.1f}" x2="{cx:.1f}" y2="{cy + 3.6:.1f}" stroke="{CRIMSON}" stroke-width="1.4"/>'
        )
        parts.append(f'    <circle cx="{cx:.1f}" cy="{cy:.1f}" r="1.7" fill="{CRIMSON}"/>')

    # Fission concentric rings (oxide terracotta)
    for fx, fy in fission_pts:
        parts.append(
            f'    <circle cx="{fx:.1f}" cy="{fy:.1f}" r="5.2" fill="none" stroke="{TERRACOTTA}" stroke-width="1.25" stroke-opacity="0.88"/>'
        )
        parts.append(
            f'    <circle cx="{fx:.1f}" cy="{fy:.1f}" r="2.2" fill="{PAPER}" stroke="{TERRACOTTA}" stroke-width="1.2"/>'
        )
    parts.append("  </g>")

    # Clean outer lattice frame on top of clipped tracks
    parts.append(
        f'  <rect x="{ox}" y="{oy}" width="{board}" height="{board}" fill="none" stroke="{AXIS}" stroke-width="1.5"/>'
    )

    # Right-side data panel
    px0 = ox + board + 28
    pw_side = W - px0 - 32
    parts.append(
        f'  <rect x="{px0}" y="{oy}" width="{pw_side}" height="{board}" rx="4" fill="{PANEL}" stroke="{BORDER_DARK}" stroke-width="1.1"/>'
    )
    parts.append(f'  <text x="{px0 + 18}" y="{oy + 32}" class="kicker">SIMULATION PARAMETERS</text>')
    parts.append(
        f'  <line x1="{px0 + 18}" y1="{oy + 44}" x2="{px0 + pw_side - 18}" y2="{oy + 44}" stroke="{BORDER}"/>'
    )

    rows = [
        ("Lattice Pitch", f"{lat.pitch:.2f} cm ({lat.width:.2f} cm)"),
        ("UO₂ Enrichment", "3.80 wt% ²³⁵U"),
        ("Control Rods", "5 × B₄C (Inserted)"),
        ("Boundary Cond.", "Reflective (Periodic)"),
        ("k_eff (Comb.)", f"{res.k_comb_mean:.4f} ± {res.k_comb_std:.4f}"),
        ("Fast / Thermal", f"{res.fast_to_thermal_ratio:.2f}"),
        ("Tracks Plotted", f"{min(len(plotted_tracks), 750)} segments"),
        ("Fission Sites", f"{len(fission_pts)} events"),
        ("Captures", f"{len(capture_pts)} events"),
    ]
    yy = oy + 72
    for label, val in rows:
        parts.append(f'  <text x="{px0 + 18}" y="{yy}" class="tick">{label}</text>')
        parts.append(f'  <text x="{px0 + pw_side - 18}" y="{yy}" text-anchor="end" class="mono">{val}</text>')
        yy += 27

    # Legend inside side panel
    ly = oy + 340
    parts.append(
        f'  <line x1="{px0 + 18}" y1="{ly - 16}" x2="{px0 + pw_side - 18}" y2="{ly - 16}" stroke="{BORDER}"/>'
    )
    parts.append(f'  <text x="{px0 + 18}" y="{ly + 4}" class="kicker">LEGEND</text>')

    items = [
        ("line", AMBER_OCHRE, "Fast Track (E > 0.625 eV)"),
        ("line", PRUSSIAN, "Thermal Track (E ≤ 0.625 eV)"),
        ("fission", TERRACOTTA, "UO₂ Fission Site (ν ≈ 2.43)"),
        ("capture", CRIMSON, "Neutron Capture (B₄C / ²³⁸U)"),
        ("pin", "#8B6B43", "UO₂ Pellet + Zircaloy-4 Clad"),
    ]
    ly += 28
    for kind, col, text in items:
        if kind == "line":
            parts.append(
                f'  <line x1="{px0 + 20}" y1="{ly - 4}" x2="{px0 + 44}" y2="{ly - 4}" stroke="{col}" stroke-width="2.2"/>'
            )
        elif kind == "fission":
            parts.append(
                f'  <circle cx="{px0 + 32}" cy="{ly - 4}" r="5.2" fill="none" stroke="{col}" stroke-width="1.3"/>'
            )
            parts.append(
                f'  <circle cx="{px0 + 32}" cy="{ly - 4}" r="2.2" fill="{PAPER}" stroke="{col}" stroke-width="1.2"/>'
            )
        elif kind == "capture":
            parts.append(
                f'  <line x1="{px0 + 27}" y1="{ly - 4}" x2="{px0 + 37}" y2="{ly - 4}" stroke="{col}" stroke-width="1.4"/>'
            )
            parts.append(
                f'  <line x1="{px0 + 32}" y1="{ly - 9}" x2="{px0 + 32}" y2="{ly + 1}" stroke="{col}" stroke-width="1.4"/>'
            )
            parts.append(f'  <circle cx="{px0 + 32}" cy="{ly - 4}" r="1.8" fill="{col}"/>')
        else:
            parts.append(
                f'  <circle cx="{px0 + 32}" cy="{ly - 4}" r="6.2" fill="#E5E3DC" stroke="#6B7280" stroke-width="1.1"/>'
            )
            parts.append(
                f'  <circle cx="{px0 + 32}" cy="{ly - 4}" r="4.6" fill="#F3ECE1" stroke="{col}" stroke-width="1.2"/>'
            )
        parts.append(f'  <text x="{px0 + 54}" y="{ly}" class="legend">{text}</text>')
        ly += 26

    parts.append("</svg>\n")
    (OUT_DIR / "04-2d-pin-lattice-tracks.svg").write_text("\n".join(parts), encoding="utf-8")
    return {"tracks_plotted": min(len(plotted_tracks), 750), "fissions": len(fission_pts), "k_5x5": res.k_comb_mean}


def generate_05_flux_mesh_heatmap() -> dict:
    """Figure 5: Dual 2D Thermal Flux & Fission Power Density Heatmap (7x7 PWR Assembly)."""
    rods = [(2, 2), (2, 4), (3, 3), (4, 2), (4, 4)]
    lat = PinLatticeGeometry(
        n_pins=7,
        pitch=1.26,
        fuel_material=MaterialLibrary.uo2_fuel(3.5),
        moderator_material=MaterialLibrary.light_water(0.72),
        control_rod_positions=rods,
        boundary_bc="reflective",
        mesh_subdivision=3,
    )
    solver = CriticalitySolver(
        lat,
        n_particles=1200,
        n_inactive=20,
        n_active=50,
        implicit_capture=True,
        anisotropic=True,
        seed=202605,
    )
    res = solver.run()

    therm_flux = res.flux_mesh[1]
    fiss_rate = res.fission_mesh

    pin_fiss = np.zeros((lat.n_pins, lat.n_pins), dtype=np.float64)
    sub = lat.mesh_subdivision
    for r in range(lat.n_pins):
        for c in range(lat.n_pins):
            pin_fiss[r, c] = float(
                np.sum(fiss_rate[r * sub : (r + 1) * sub, c * sub : (c + 1) * sub])
            )
    fissile_vals = [pin_fiss[r, c] for r, c in lat.fuel_pin_coordinates()]
    fq = max(fissile_vals) / max(float(np.mean(fissile_vals)), 1e-12)

    W, H = 980, 560
    map_size = 385.0
    x1_0, x2_0, y0 = 54.0, 534.0, 96.0
    nx, ny = therm_flux.shape
    cw = map_size / nx
    ch = map_size / ny

    t_max = max(float(np.max(therm_flux)), 1e-12)
    f_max = max(float(np.max(fiss_rate)), 1e-12)

    parts = [svg_header(W, H, "2D Thermal Flux and Fission Power Density Heatmap")]
    parts.append(
        f'  <text x="54" y="36" class="title">'
        f"2D Spatial Mesh Tallies — Thermal Flux φ₂(x, y) &amp; Fission Power Density R_f(x, y)</text>"
    )
    parts.append(
        f'  <text x="54" y="58" class="subtitle">'
        f"7×7 PWR Assembly ({nx}×{ny} mesh, 50 active cycles × 1,200 histories) | "
        f"k_eff = {res.k_comb_mean:.4f} ± {res.k_comb_std:.4f} | Radial Pin Peaking F_Q = {fq:.2f}</text>"
    )

    # Panel titles
    parts.append(
        f'  <text x="{x1_0 + map_size / 2:.1f}" y="{y0 - 12}" text-anchor="middle" class="axis-label" style="fill:{PRUSSIAN}">'
        f"Thermal Neutron Flux φ₂(x, y)</text>"
    )
    parts.append(
        f'  <text x="{x2_0 + map_size / 2:.1f}" y="{y0 - 12}" text-anchor="middle" class="axis-label" style="fill:{TERRACOTTA}">'
        f"Fission Power Density R_f(x, y)</text>"
    )

    # Render heatmap cells
    for iy in range(ny):
        for ix in range(nx):
            vt = float(therm_flux[iy, ix]) / t_max
            vf = float(fiss_rate[iy, ix]) / f_max
            parts.append(
                f'  <rect x="{x1_0 + ix * cw:.2f}" y="{y0 + iy * ch:.2f}" '
                f'width="{cw + 0.4:.2f}" height="{ch + 0.4:.2f}" fill="{colormap_thermal(vt)}"/>'
            )
            parts.append(
                f'  <rect x="{x2_0 + ix * cw:.2f}" y="{y0 + iy * ch:.2f}" '
                f'width="{cw + 0.4:.2f}" height="{ch + 0.4:.2f}" fill="{colormap_fission(vf)}"/>'
            )

    # Overlay crisp pin & control-rod circles on both heatmaps
    pin_scale = map_size / lat.width
    for panel_x in (x1_0, x2_0):
        for r in range(lat.n_pins):
            for c in range(lat.n_pins):
                cx, cy = lat.cell_center(r, c)
                px_c = panel_x + cx * pin_scale
                py_c = y0 + cy * pin_scale
                if (r, c) in lat.control_rods:
                    rr = lat.rod_radius * pin_scale
                    parts.append(
                        f'  <circle cx="{px_c:.1f}" cy="{py_c:.1f}" r="{rr:.1f}" fill="{PAPER}" fill-opacity="0.72" stroke="{CRIMSON}" stroke-width="1.6" stroke-dasharray="3,2"/>'
                    )
                    parts.append(
                        f'  <text x="{px_c:.1f}" y="{py_c + 3.5:.1f}" text-anchor="middle" class="tick" style="fill:#991B1B;font-weight:700">B₄C</text>'
                    )
                else:
                    rf = lat.fuel_radius * pin_scale
                    parts.append(
                        f'  <circle cx="{px_c:.1f}" cy="{py_c:.1f}" r="{rf:.1f}" fill="none" stroke="{AXIS}" stroke-opacity="0.34" stroke-width="0.9"/>'
                    )
        parts.append(
            f'  <rect x="{panel_x}" y="{y0}" width="{map_size}" height="{map_size}" fill="none" stroke="{AXIS}" stroke-width="1.3"/>'
        )

    # Colorbars beneath each heatmap
    bar_y = y0 + map_size + 24
    bar_h = 12
    n_steps = 40
    for panel_x, cmap, label_lo, label_hi in [
        (x1_0, colormap_thermal, "0.0 (B₄C Depression)", "1.0 (Peak Moderator φ₂)"),
        (x2_0, colormap_fission, "0.0 (Water / B₄C Rod)", f"1.0 (Peak UO₂ Pin, F_Q={fq:.2f})"),
    ]:
        sw = map_size / n_steps
        for k in range(n_steps):
            parts.append(
                f'  <rect x="{panel_x + k * sw:.1f}" y="{bar_y}" width="{sw + 0.6:.1f}" height="{bar_h}" '
                f'fill="{cmap(k / (n_steps - 1))}"/>'
            )
        parts.append(
            f'  <rect x="{panel_x}" y="{bar_y}" width="{map_size}" height="{bar_h}" fill="none" stroke="{AXIS}" stroke-width="1"/>'
        )
        parts.append(f'  <text x="{panel_x}" y="{bar_y + 28}" class="tick">{label_lo}</text>')
        parts.append(
            f'  <text x="{panel_x + map_size}" y="{bar_y + 28}" text-anchor="end" class="tick">{label_hi}</text>'
        )

    parts.append("</svg>\n")
    (OUT_DIR / "05-flux-mesh-heatmap.svg").write_text("\n".join(parts), encoding="utf-8")
    return {"fq": fq, "k_7x7": res.k_comb_mean, "k_7x7_std": res.k_comb_std}


def main() -> None:
    print("Running `mclab` Monte Carlo simulations to generate 5 archival SVG figures...")
    s1 = generate_01_keff_convergence()
    print(f"  [1/5] 01-keff-convergence.svg      -> k_comb = {s1['k_comb']:.5f} +/- {s1['k_comb_std']:.5f}")
    s2 = generate_02_shannon_entropy()
    print(f"  [2/5] 02-shannon-entropy.svg       -> H_stat = {s2['h_stat']:.3f} / {s2['h_max']:.3f} bits")
    s3 = generate_03_variance_reduction()
    print(f"  [3/5] 03-variance-reduction-fom.svg -> VR = {s3['vr_factor']:.2f}x")
    s4 = generate_04_2d_pin_lattice_tracks()
    print(f"  [4/5] 04-2d-pin-lattice-tracks.svg -> {s4['tracks_plotted']} tracks, {s4['fissions']} fissions")
    s5 = generate_05_flux_mesh_heatmap()
    print(f"  [5/5] 05-flux-mesh-heatmap.svg     -> k_eff = {s5['k_7x7']:.4f}, F_Q = {s5['fq']:.2f}")

    summary = {"fig1": s1, "fig2": s2, "fig3": s3, "fig4": s4, "fig5": s5}
    (OUT_DIR / "benchmarks_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("All 5 archival vector SVG figures generated successfully in assets/figures/.")


if __name__ == "__main__":
    main()
