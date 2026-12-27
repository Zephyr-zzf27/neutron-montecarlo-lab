"""neutron-montecarlo-lab (`mclab`): Pure-Python/NumPy Monte Carlo Neutron Transport Engine.

OpenMC-inspired Monte Carlo k-eigenvalue criticality, CSG ray-tracing,
variance reduction (implicit capture + Russian roulette), Shannon entropy
diagnostics, and analytical transport verification benchmarks.

Author: Zefeng Zhang (Zephyr-zzf27), Harbin Engineering University
License: MIT
"""

from .materials import Material, MaterialLibrary
from .geometry import (
    BoundaryHit,
    Geometry,
    PinLatticeGeometry,
    SlabGeometry,
    SphereGeometry,
)
from .transport import (
    CycleTallies,
    TrackSegment,
    TransportEngine,
    rotate_direction,
    sample_isotropic_direction,
    sample_scattering_cosine,
)
from .criticality import (
    CriticalityResult,
    CriticalitySolver,
    combine_estimators,
    compute_shannon_entropy,
)
from .benchmarks import (
    BenchmarkCase,
    BenchmarkSuite,
    diffusion_slab_keff,
    peierls_slab_critical_thickness,
    peierls_slab_keff,
    peierls_sphere_critical_radius,
    peierls_sphere_keff,
    pure_absorber_beam_transmission,
    pure_absorber_cosine_current_transmission,
    pure_absorber_slab_escape_probability,
)

__version__ = "1.0.0"
__author__ = "Zefeng Zhang (Zephyr-zzf27)"

__all__ = [
    "Material",
    "MaterialLibrary",
    "BoundaryHit",
    "Geometry",
    "SlabGeometry",
    "SphereGeometry",
    "PinLatticeGeometry",
    "TrackSegment",
    "CycleTallies",
    "TransportEngine",
    "sample_isotropic_direction",
    "sample_scattering_cosine",
    "rotate_direction",
    "CriticalityResult",
    "CriticalitySolver",
    "compute_shannon_entropy",
    "combine_estimators",
    "BenchmarkCase",
    "BenchmarkSuite",
    "peierls_slab_keff",
    "peierls_slab_critical_thickness",
    "diffusion_slab_keff",
    "peierls_sphere_keff",
    "peierls_sphere_critical_radius",
    "pure_absorber_beam_transmission",
    "pure_absorber_cosine_current_transmission",
    "pure_absorber_slab_escape_probability",
]
