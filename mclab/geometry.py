"""Constructive Solid Geometry (CSG) and exact ray-tracing for neutron transport.

Supported reactor geometries:
  1. SlabGeometry: 1D planar slab (single or multi-region) with vacuum/reflective BCs.
  2. SphereGeometry: Concentric spherical bare or reflected core with exact ray-sphere
     quadratic intersection.
  3. PinLatticeGeometry: 2D heterogeneous N x N PWR fuel pin assembly with cylindrical
     UO2 fuel pellets, concentric Zircaloy-4 cladding, H2O moderator, and configurable
     B4C guide-tube control rods with vacuum or reflective assembly boundaries.

All distance-to-boundary calculations use exact analytical surface intersections
(planes and circular cylinders / spheres) with zero spatial discretization error.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple
import math
import numpy as np

from .materials import Material, MaterialLibrary

BUMP = 1e-9
INF = 1e30


@dataclass(frozen=True)
class BoundaryHit:
    """Result of an exact ray-to-surface intersection query."""

    distance: float
    bc_type: str  # "interior", "vacuum", or "reflective"
    normal: Tuple[float, float, float]


class Geometry(ABC):
    """Abstract base class for reactor transport geometries."""

    n_groups: int
    mesh_shape: Tuple[int, ...]

    @abstractmethod
    def material_at(self, pos: np.ndarray) -> Optional[Material]:
        """Return the Material at 3D point pos, or None if outside domain."""

    @abstractmethod
    def distance_to_boundary(self, pos: np.ndarray, direction: np.ndarray) -> BoundaryHit:
        """Compute exact positive distance along direction to the next material or outer boundary."""

    @abstractmethod
    def sample_uniform_fission_source(self, rng: np.random.Generator, n: int) -> np.ndarray:
        """Sample n initial source positions uniformly inside fissile regions. Returns (n, 3)."""

    @abstractmethod
    def sample_point_source(self, n: int, point: Optional[Sequence[float]] = None) -> np.ndarray:
        """Return n particles concentrated at a single fissile point (for Shannon entropy tests)."""

    @abstractmethod
    def mesh_index(self, pos: np.ndarray) -> int:
        """Return flattened spatial mesh bin index for Shannon entropy & mesh tallies."""

    @property
    def n_mesh_bins(self) -> int:
        total = 1
        for d in self.mesh_shape:
            total *= d
        return total


class SlabGeometry(Geometry):
    """1D multi-region or homogeneous slab along x in [0, L].

    Regions are defined by interface coordinates x_edges = [0, x_1, ..., L] and
    materials = [mat_0, ..., mat_{R-1}]. Particles transport in full 3D (x, y, z)
    with infinite extent in y and z.
    """

    def __init__(
        self,
        thickness: float,
        material: Optional[Material] = None,
        *,
        regions: Optional[Sequence[Tuple[float, Material]]] = None,
        left_bc: str = "vacuum",
        right_bc: str = "vacuum",
        n_mesh: int = 20,
    ) -> None:
        if left_bc not in ("vacuum", "reflective") or right_bc not in ("vacuum", "reflective"):
            raise ValueError("Boundary conditions must be 'vacuum' or 'reflective'.")
        self.left_bc = left_bc
        self.right_bc = right_bc

        if regions is not None:
            edges = [0.0]
            mats: List[Material] = []
            for width, mat in regions:
                if width <= 0.0:
                    raise ValueError("Region width must be positive.")
                edges.append(edges[-1] + float(width))
                mats.append(mat)
            self.edges = np.asarray(edges, dtype=np.float64)
            self.materials = mats
            self.thickness = float(self.edges[-1])
        else:
            if material is None or thickness <= 0.0:
                raise ValueError("Provide either a positive thickness and material, or regions.")
            self.thickness = float(thickness)
            self.edges = np.array([0.0, self.thickness], dtype=np.float64)
            self.materials = [material]

        self.n_groups = self.materials[0].n_groups
        for m in self.materials:
            if m.n_groups != self.n_groups:
                raise ValueError("All slab materials must have the same number of energy groups.")
        self.n_mesh = max(int(n_mesh), 1)
        self.mesh_shape = (self.n_mesh,)

    def _region_index(self, x: float) -> int:
        if x < -1e-12 or x > self.thickness + 1e-12:
            return -1
        x_clamped = min(max(x, 0.0), self.thickness)
        idx = int(np.searchsorted(self.edges, x_clamped, side="right")) - 1
        return min(max(idx, 0), len(self.materials) - 1)

    def material_at(self, pos: np.ndarray) -> Optional[Material]:
        idx = self._region_index(float(pos[0]))
        return self.materials[idx] if idx >= 0 else None

    def distance_to_boundary(self, pos: np.ndarray, direction: np.ndarray) -> BoundaryHit:
        x = float(pos[0])
        u = float(direction[0])
        idx = self._region_index(x)
        if idx < 0:
            return BoundaryHit(0.0, "vacuum", (1.0, 0.0, 0.0))

        if abs(u) < 1e-14:
            return BoundaryHit(INF, "interior", (0.0, 0.0, 0.0))

        if u > 0.0:
            x_plane = float(self.edges[idx + 1])
            dist = max((x_plane - x) / u, 0.0)
            bc = self.right_bc if idx == len(self.materials) - 1 else "interior"
            return BoundaryHit(dist, bc, (1.0, 0.0, 0.0))
        else:
            x_plane = float(self.edges[idx])
            dist = max((x_plane - x) / u, 0.0)
            bc = self.left_bc if idx == 0 else "interior"
            return BoundaryHit(dist, bc, (-1.0, 0.0, 0.0))

    def sample_uniform_fission_source(self, rng: np.random.Generator, n: int) -> np.ndarray:
        fissile_intervals = [
            (float(self.edges[i]), float(self.edges[i + 1]))
            for i, m in enumerate(self.materials)
            if m.is_fissile
        ]
        if not fissile_intervals:
            fissile_intervals = [(0.0, self.thickness)]
        lengths = np.array([b - a for a, b in fissile_intervals], dtype=np.float64)
        probs = lengths / lengths.sum()
        choices = rng.choice(len(fissile_intervals), size=n, p=probs)
        positions = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            a, b = fissile_intervals[int(choices[i])]
            positions[i, 0] = rng.uniform(a, b)
        return positions

    def sample_point_source(self, n: int, point: Optional[Sequence[float]] = None) -> np.ndarray:
        positions = np.zeros((n, 3), dtype=np.float64)
        if point is not None:
            positions[:, 0] = float(point[0])
        else:
            positions[:, 0] = 0.1 * self.thickness
        return positions

    def mesh_index(self, pos: np.ndarray) -> int:
        frac = float(pos[0]) / self.thickness
        idx = int(math.floor(frac * self.n_mesh))
        return min(max(idx, 0), self.n_mesh - 1)


class SphereGeometry(Geometry):
    """Concentric spherical core (bare or reflected) centered at origin.

    Supports either a single bare sphere (radius=R, material=M) or concentric shells
    defined by shells=[(r_1, mat_1), (r_2, mat_2), ...] with strictly increasing radii.
    """

    def __init__(
        self,
        radius: Optional[float] = None,
        material: Optional[Material] = None,
        *,
        shells: Optional[Sequence[Tuple[float, Material]]] = None,
        outer_bc: str = "vacuum",
        n_radial_mesh: int = 16,
    ) -> None:
        if outer_bc not in ("vacuum", "reflective"):
            raise ValueError("outer_bc must be 'vacuum' or 'reflective'.")
        self.outer_bc = outer_bc

        if shells is not None:
            radii: List[float] = []
            mats: List[Material] = []
            prev = 0.0
            for r, m in shells:
                rf = float(r)
                if rf <= prev:
                    raise ValueError("Shell radii must be strictly increasing and positive.")
                radii.append(rf)
                mats.append(m)
                prev = rf
            self.radii = np.asarray(radii, dtype=np.float64)
            self.materials = mats
        else:
            if radius is None or material is None or radius <= 0.0:
                raise ValueError("Provide positive radius and material, or shells.")
            self.radii = np.array([float(radius)], dtype=np.float64)
            self.materials = [material]

        self.outer_radius = float(self.radii[-1])
        self.n_groups = self.materials[0].n_groups
        self.n_radial_mesh = max(int(n_radial_mesh), 1)
        self.mesh_shape = (self.n_radial_mesh,)

    def _shell_index(self, r: float) -> int:
        if r > self.outer_radius + 1e-12:
            return -1
        for i, ri in enumerate(self.radii):
            if r <= ri + 1e-12:
                return i
        return len(self.radii) - 1

    def material_at(self, pos: np.ndarray) -> Optional[Material]:
        r = float(np.linalg.norm(pos))
        idx = self._shell_index(r)
        return self.materials[idx] if idx >= 0 else None

    def distance_to_boundary(self, pos: np.ndarray, direction: np.ndarray) -> BoundaryHit:
        r2 = float(np.dot(pos, pos))
        r = math.sqrt(r2)
        idx = self._shell_index(r)
        if idx < 0:
            return BoundaryHit(0.0, "vacuum", (1.0, 0.0, 0.0))

        b = float(np.dot(pos, direction))  # r . Omega

        # Outer shell surface of current region
        r_out = float(self.radii[idx])
        c_out = r2 - r_out * r_out
        disc_out = max(b * b - c_out, 0.0)
        d_out = -b + math.sqrt(disc_out)
        if d_out < 0.0:
            d_out = 0.0

        best_d = d_out
        best_bc = self.outer_bc if idx == len(self.radii) - 1 else "interior"
        hit_pt = pos + best_d * direction
        norm_len = float(np.linalg.norm(hit_pt))
        normal = tuple((hit_pt / norm_len).tolist()) if norm_len > 0 else (1.0, 0.0, 0.0)

        # Check inner sphere intersection if in an outer shell (idx > 0)
        if idx > 0 and b < 0.0:
            r_in = float(self.radii[idx - 1])
            c_in = r2 - r_in * r_in
            disc_in = b * b - c_in
            if disc_in > 0.0:
                d_in = -b - math.sqrt(disc_in)
                if 0.0 <= d_in < best_d:
                    best_d = d_in
                    best_bc = "interior"
                    hit_pt = pos + best_d * direction
                    norm_len = float(np.linalg.norm(hit_pt))
                    normal = tuple((-hit_pt / norm_len).tolist()) if norm_len > 0 else (-1.0, 0.0, 0.0)

        return BoundaryHit(best_d, best_bc, normal)

    def sample_uniform_fission_source(self, rng: np.random.Generator, n: int) -> np.ndarray:
        fissile_shells = []
        vols = []
        for i, m in enumerate(self.materials):
            if m.is_fissile:
                r0 = 0.0 if i == 0 else float(self.radii[i - 1])
                r1 = float(self.radii[i])
                fissile_shells.append((r0, r1))
                vols.append(r1**3 - r0**3)
        if not fissile_shells:
            fissile_shells = [(0.0, self.outer_radius)]
            vols = [self.outer_radius**3]

        probs = np.asarray(vols, dtype=np.float64)
        probs /= probs.sum()
        choices = rng.choice(len(fissile_shells), size=n, p=probs)
        positions = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            r0, r1 = fissile_shells[int(choices[i])]
            u = rng.random()
            r = (r0**3 + u * (r1**3 - r0**3)) ** (1.0 / 3.0)
            mu = rng.uniform(-1.0, 1.0)
            phi = rng.uniform(0.0, 2.0 * math.pi)
            sin_t = math.sqrt(max(1.0 - mu * mu, 0.0))
            positions[i, 0] = r * sin_t * math.cos(phi)
            positions[i, 1] = r * sin_t * math.sin(phi)
            positions[i, 2] = r * mu
        return positions

    def sample_point_source(self, n: int, point: Optional[Sequence[float]] = None) -> np.ndarray:
        positions = np.zeros((n, 3), dtype=np.float64)
        if point is not None:
            positions[:, :3] = np.asarray(point, dtype=np.float64)[:3]
        return positions

    def mesh_index(self, pos: np.ndarray) -> int:
        r = float(np.linalg.norm(pos))
        # Equal-volume radial bins: (r / R)^3
        frac = (r / self.outer_radius) ** 3
        idx = int(math.floor(frac * self.n_radial_mesh))
        return min(max(idx, 0), self.n_radial_mesh - 1)


class PinLatticeGeometry(Geometry):
    """2D Heterogeneous N x N PWR Pin-Cell / Mini-Assembly Lattice (extruded infinitely in z).

    Each square lattice cell (row, col) of side `pitch` contains:
      - If (row, col) in `control_rod_positions`:
          cylindrical B4C control rod of radius `rod_radius` surrounded by H2O
      - Otherwise:
          cylindrical UO2 fuel pellet (radius `fuel_radius`),
          concentric Zircaloy-4 cladding (radius `clad_radius`),
          surrounded by H2O moderator.

    Exact analytical ray-cylinder and ray-cell-wall intersections are used at every flight step.
    """

    def __init__(
        self,
        n_pins: int = 5,
        pitch: float = 1.26,
        fuel_radius: float = 0.4096,
        clad_radius: float = 0.4750,
        rod_radius: float = 0.4500,
        fuel_material: Optional[Material] = None,
        moderator_material: Optional[Material] = None,
        clad_material: Optional[Material] = None,
        absorber_material: Optional[Material] = None,
        control_rod_positions: Iterable[Tuple[int, int]] = (),
        boundary_bc: str = "reflective",
        mesh_subdivision: int = 2,
    ) -> None:
        if n_pins < 1:
            raise ValueError("n_pins must be >= 1.")
        if not (0.0 < fuel_radius < clad_radius < 0.5 * pitch):
            raise ValueError("Require 0 < fuel_radius < clad_radius < pitch / 2.")
        if not (0.0 < rod_radius < 0.5 * pitch):
            raise ValueError("Require 0 < rod_radius < pitch / 2.")
        if boundary_bc not in ("vacuum", "reflective"):
            raise ValueError("boundary_bc must be 'vacuum' or 'reflective'.")

        self.n_pins = int(n_pins)
        self.pitch = float(pitch)
        self.width = self.n_pins * self.pitch
        self.fuel_radius = float(fuel_radius)
        self.clad_radius = float(clad_radius)
        self.rod_radius = float(rod_radius)
        self.boundary_bc = boundary_bc

        self.fuel_mat = fuel_material or MaterialLibrary.uo2_fuel(3.5)
        self.mod_mat = moderator_material or MaterialLibrary.light_water(0.72)
        self.clad_mat = clad_material or MaterialLibrary.zircaloy4()
        self.rod_mat = absorber_material or MaterialLibrary.b4c_absorber(1.0)
        self.n_groups = self.fuel_mat.n_groups

        self.control_rods: Set[Tuple[int, int]] = set()
        for r, c in control_rod_positions:
            if 0 <= r < self.n_pins and 0 <= c < self.n_pins:
                self.control_rods.add((int(r), int(c)))

        self.mesh_subdivision = max(int(mesh_subdivision), 1)
        nx = self.n_pins * self.mesh_subdivision
        self.mesh_shape = (nx, nx)

    def _cell_coords(self, x: float, y: float) -> Tuple[int, int, float, float]:
        """Return (row, col, local_dx, local_dy) relative to cell center."""
        col = int(math.floor(x / self.pitch))
        row = int(math.floor(y / self.pitch))
        col = min(max(col, 0), self.n_pins - 1)
        row = min(max(row, 0), self.n_pins - 1)
        cx = (col + 0.5) * self.pitch
        cy = (row + 0.5) * self.pitch
        return row, col, x - cx, y - cy

    def cell_center(self, row: int, col: int) -> Tuple[float, float]:
        """Return (cx, cy) center coordinates of lattice cell (row, col)."""
        return (col + 0.5) * self.pitch, (row + 0.5) * self.pitch

    def material_at(self, pos: np.ndarray) -> Optional[Material]:
        x, y = float(pos[0]), float(pos[1])
        if x < -1e-11 or x > self.width + 1e-11 or y < -1e-11 or y > self.width + 1e-11:
            return None
        row, col, dx, dy = self._cell_coords(x, y)
        r2 = dx * dx + dy * dy
        if (row, col) in self.control_rods:
            return self.rod_mat if r2 <= self.rod_radius * self.rod_radius else self.mod_mat
        if r2 <= self.fuel_radius * self.fuel_radius:
            return self.fuel_mat
        if r2 <= self.clad_radius * self.clad_radius:
            return self.clad_mat
        return self.mod_mat

    @staticmethod
    def _ray_circle_distance(
        dx: float, dy: float, ux: float, uy: float, radius: float
    ) -> Optional[float]:
        """Exact smallest strictly positive 3D flight distance s along (ux, uy, uz)
        to cylinder x^2 + y^2 = radius^2, where (dx, dy) is relative to cylinder center.
        """
        a = ux * ux + uy * uy
        if a < 1e-15:
            return None
        b = dx * ux + dy * uy
        c = dx * dx + dy * dy - radius * radius
        disc = b * b - a * c
        if disc <= 0.0:
            return None
        sqrt_disc = math.sqrt(disc)
        inv_a = 1.0 / a
        t1 = (-b - sqrt_disc) * inv_a
        t2 = (-b + sqrt_disc) * inv_a
        eps = 1e-11
        if t1 > eps:
            return t1
        if t2 > eps:
            return t2
        return None

    def distance_to_boundary(self, pos: np.ndarray, direction: np.ndarray) -> BoundaryHit:
        x, y = float(pos[0]), float(pos[1])
        if x < -1e-11 or x > self.width + 1e-11 or y < -1e-11 or y > self.width + 1e-11:
            return BoundaryHit(0.0, "vacuum", (1.0, 0.0, 0.0))

        ux, uy = float(direction[0]), float(direction[1])
        row, col, dx, dy = self._cell_coords(x, y)

        # 1. Distance to the four walls of the current square pin cell
        x_min = col * self.pitch
        x_max = (col + 1) * self.pitch
        y_min = row * self.pitch
        y_max = (row + 1) * self.pitch

        best_d = INF
        best_bc = "interior"
        best_n = (0.0, 0.0, 0.0)

        if ux > 1e-14:
            d = max((x_max - x) / ux, 0.0)
            if d < best_d:
                best_d = d
                best_bc = self.boundary_bc if col == self.n_pins - 1 else "interior"
                best_n = (1.0, 0.0, 0.0)
        elif ux < -1e-14:
            d = max((x_min - x) / ux, 0.0)
            if d < best_d:
                best_d = d
                best_bc = self.boundary_bc if col == 0 else "interior"
                best_n = (-1.0, 0.0, 0.0)

        if uy > 1e-14:
            d = max((y_max - y) / uy, 0.0)
            if d < best_d:
                best_d = d
                best_bc = self.boundary_bc if row == self.n_pins - 1 else "interior"
                best_n = (0.0, 1.0, 0.0)
        elif uy < -1e-14:
            d = max((y_min - y) / uy, 0.0)
            if d < best_d:
                best_d = d
                best_bc = self.boundary_bc if row == 0 else "interior"
                best_n = (0.0, -1.0, 0.0)

        # 2. Distance to internal cylindrical surfaces (fuel / clad or control rod)
        radii = (self.rod_radius,) if (row, col) in self.control_rods else (self.fuel_radius, self.clad_radius)
        for rad in radii:
            d_cyl = self._ray_circle_distance(dx, dy, ux, uy, rad)
            if d_cyl is not None and d_cyl < best_d:
                best_d = d_cyl
                best_bc = "interior"
                hx = dx + d_cyl * ux
                hy = dy + d_cyl * uy
                inv_r = 1.0 / max(math.hypot(hx, hy), 1e-12)
                best_n = (hx * inv_r, hy * inv_r, 0.0)

        return BoundaryHit(best_d, best_bc, best_n)

    def fuel_pin_coordinates(self) -> List[Tuple[int, int]]:
        """List of (row, col) cells containing UO2 fuel pins."""
        return [
            (r, c)
            for r in range(self.n_pins)
            for c in range(self.n_pins)
            if (r, c) not in self.control_rods
        ]

    def sample_uniform_fission_source(self, rng: np.random.Generator, n: int) -> np.ndarray:
        pins = self.fuel_pin_coordinates()
        if not pins:
            raise ValueError("PinLatticeGeometry has no fuel pins (all positions are control rods).")
        choices = rng.integers(0, len(pins), size=n)
        positions = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            row, col = pins[int(choices[i])]
            cx, cy = self.cell_center(row, col)
            r = self.fuel_radius * math.sqrt(rng.random())
            theta = rng.uniform(0.0, 2.0 * math.pi)
            positions[i, 0] = cx + r * math.cos(theta)
            positions[i, 1] = cy + r * math.sin(theta)
        return positions

    def sample_point_source(self, n: int, point: Optional[Sequence[float]] = None) -> np.ndarray:
        positions = np.zeros((n, 3), dtype=np.float64)
        if point is not None:
            positions[:, 0] = float(point[0])
            positions[:, 1] = float(point[1])
        else:
            # Corner fuel pin for dramatic Shannon entropy convergence test
            pins = self.fuel_pin_coordinates()
            row, col = pins[0]
            cx, cy = self.cell_center(row, col)
            positions[:, 0] = cx
            positions[:, 1] = cy
        return positions

    def mesh_index(self, pos: np.ndarray) -> int:
        nx, ny = self.mesh_shape
        ix = min(max(int(math.floor((float(pos[0]) / self.width) * nx)), 0), nx - 1)
        iy = min(max(int(math.floor((float(pos[1]) / self.width) * ny)), 0), ny - 1)
        return iy * nx + ix

    def pin_index(self, pos: np.ndarray) -> Tuple[int, int]:
        """Return lattice (row, col) containing pos."""
        col = min(max(int(math.floor(float(pos[0]) / self.pitch)), 0), self.n_pins - 1)
        row = min(max(int(math.floor(float(pos[1]) / self.pitch)), 0), self.n_pins - 1)
        return row, col
