"""Comprehensive physics & numerical verification suite for `mclab`.

Verifies:
  - Material nuclear data consistency and analytical 1G/2G k_infinity
  - Exact CM-isotropic scattering kinematics (E[mu_L] = 2/(3A)) and 3D rotation
  - CSG ray-tracing exactness (Slab, Sphere, 2D Heterogeneous PWR Pin Lattice)
  - Beer-Lambert attenuation & Placzek first-flight escape probability
  - Infinite-medium 1G & 2G k_infinity convergence within 3 sigma
  - 1-group Critical Bare Slab & Sphere Peierls transport benchmarks (k_eff ~ 1.0)
  - Implicit Capture vs Analog unbiasedness and variance reduction factor
  - Shannon Entropy convergence from a concentrated point source
  - PWR enrichment reactivity effect, reflector worth, and B4C control rod worth
"""

from __future__ import annotations

import math
import unittest
import numpy as np

from mclab import (
    BenchmarkSuite,
    CriticalitySolver,
    Material,
    MaterialLibrary,
    PinLatticeGeometry,
    SlabGeometry,
    SphereGeometry,
    TransportEngine,
    compute_shannon_entropy,
    peierls_slab_critical_thickness,
    peierls_sphere_critical_radius,
    pure_absorber_beam_transmission,
    pure_absorber_slab_escape_probability,
    rotate_direction,
    sample_scattering_cosine,
)


class TestMaterialsAndKinematics(unittest.TestCase):
    def test_material_consistency_validation(self) -> None:
        with self.assertRaises(ValueError):
            Material(
                name="Broken",
                code="BAD",
                n_groups=1,
                sigma_t=np.array([2.0]),  # inconsistent with sa + ss = 1.0
                sigma_a=np.array([0.4]),
                sigma_f=np.array([0.2]),
                sigma_s_matrix=np.array([[0.6]]),
                nu=np.array([2.4]),
                chi=np.array([1.0]),
            )

    def test_analytical_k_infinity_1g_and_2g(self) -> None:
        m1 = MaterialLibrary.one_group("U1G", sigma_s=0.6, sigma_a=0.4, sigma_f=0.25, nu=2.4)
        self.assertAlmostEqual(m1.k_infinity(), 2.4 * 0.25 / 0.4, places=12)

        # 2-group analytical formula: nu1*Sf1/(Sa1+S12) + (S12/(Sa1+S12))*(nu2*Sf2/Sa2)
        fuel = MaterialLibrary.uo2_fuel(3.5)
        sa1, sf1, nu1 = fuel.sigma_a[0], fuel.sigma_f[0], fuel.nu[0]
        sa2, sf2, nu2 = fuel.sigma_a[1], fuel.sigma_f[1], fuel.nu[1]
        s12 = fuel.sigma_s_matrix[0, 1]
        expected = (nu1 * sf1) / (sa1 + s12) + (s12 / (sa1 + s12)) * (nu2 * sf2 / sa2)
        self.assertAlmostEqual(fuel.k_infinity(), expected, places=12)

    def test_cm_isotropic_scattering_mean_cosine(self) -> None:
        rng = np.random.default_rng(12345)
        n = 40000
        # Hydrogen A=1 -> E[mu_L] = 2/3
        h_cos = np.array([sample_scattering_cosine(1.0, rng, True) for _ in range(n)])
        self.assertTrue(np.all(h_cos >= -1e-12))  # H cannot backscatter in lab frame
        err_h = np.std(h_cos, ddof=1) / math.sqrt(n)
        self.assertAlmostEqual(float(np.mean(h_cos)), 2.0 / 3.0, delta=3.5 * err_h)

        # Carbon A=12 -> E[mu_L] = 2/36 = 1/18
        c_cos = np.array([sample_scattering_cosine(12.0, rng, True) for _ in range(n)])
        err_c = np.std(c_cos, ddof=1) / math.sqrt(n)
        self.assertAlmostEqual(float(np.mean(c_cos)), 2.0 / 36.0, delta=3.5 * err_c)

    def test_3d_direction_rotation_preserves_norm_and_angle(self) -> None:
        rng = np.random.default_rng(77)
        for d in [
            np.array([0.0, 0.0, 1.0]),
            np.array([0.0, 0.0, -1.0]),
            np.array([0.3, -0.4, math.sqrt(1.0 - 0.25)]),
        ]:
            mu = float(rng.uniform(-1.0, 1.0))
            phi = float(rng.uniform(0.0, 2.0 * math.pi))
            d_new = rotate_direction(d, mu, phi)
            self.assertAlmostEqual(float(np.linalg.norm(d_new)), 1.0, places=12)
            self.assertAlmostEqual(float(np.dot(d, d_new)), mu, places=12)


class TestGeometryRayTracing(unittest.TestCase):
    def test_slab_ray_tracing_interfaces_and_bcs(self) -> None:
        m1 = MaterialLibrary.one_group("M1", 0.5, 0.5)
        m2 = MaterialLibrary.one_group("M2", 0.8, 0.2)
        slab = SlabGeometry(0.0, regions=[(2.0, m1), (3.0, m2)], left_bc="reflective", right_bc="vacuum")

        hit1 = slab.distance_to_boundary(np.array([0.5, 0.0, 0.0]), np.array([0.5, 0.0, math.sqrt(0.75)]))
        self.assertAlmostEqual(hit1.distance, (2.0 - 0.5) / 0.5, places=10)
        self.assertEqual(hit1.bc_type, "interior")

        hit_left = slab.distance_to_boundary(np.array([0.5, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_left.distance, 0.5, places=10)
        self.assertEqual(hit_left.bc_type, "reflective")

        hit_right = slab.distance_to_boundary(np.array([3.5, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_right.distance, 1.5, places=10)
        self.assertEqual(hit_right.bc_type, "vacuum")

    def test_sphere_concentric_ray_tracing(self) -> None:
        m_core = MaterialLibrary.one_group("Core", 0.7, 0.3, 0.25, 2.43)
        m_refl = MaterialLibrary.one_group("Refl", 0.9, 0.1)
        sph = SphereGeometry(shells=[(5.0, m_core), (8.0, m_refl)], outer_bc="vacuum")

        # Particle in reflector aiming directly at origin hits inner core at r=5 (distance 6.5 - 5.0 = 1.5)
        hit_in = sph.distance_to_boundary(np.array([6.5, 0.0, 0.0]), np.array([-1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_in.distance, 1.5, places=10)
        self.assertEqual(hit_in.bc_type, "interior")

        # Particle in reflector aiming outward hits outer vacuum boundary at r=8 (distance 1.5)
        hit_out = sph.distance_to_boundary(np.array([6.5, 0.0, 0.0]), np.array([1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_out.distance, 1.5, places=10)
        self.assertEqual(hit_out.bc_type, "vacuum")

    def test_pin_lattice_csg_ray_tracing(self) -> None:
        lat = PinLatticeGeometry(
            n_pins=3,
            pitch=1.26,
            fuel_radius=0.4096,
            clad_radius=0.4750,
            rod_radius=0.4500,
            control_rod_positions=[(1, 1)],
            boundary_bc="reflective",
        )
        # Center of cell (0, 0) is (0.63, 0.63) -> UO2 fuel
        cx, cy = lat.cell_center(0, 0)
        self.assertEqual(lat.material_at(np.array([cx, cy, 0.0])).code[:3], "UO2")
        # Radius 0.44 -> Zircaloy-4 cladding
        self.assertEqual(lat.material_at(np.array([cx + 0.44, cy, 0.0])).code, "ZR4")
        # Radius 0.55 -> H2O moderator
        self.assertEqual(lat.material_at(np.array([cx + 0.55, cy, 0.0])).code, "H2O")
        # Center of cell (1, 1) -> B4C control rod
        rx, ry = lat.cell_center(1, 1)
        self.assertEqual(lat.material_at(np.array([rx, ry, 0.0])).code, "B4C")

        # Ray from pin center along +x hits fuel radius exactly at 0.4096 cm
        hit_fuel = lat.distance_to_boundary(np.array([cx, cy, 0.0]), np.array([1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_fuel.distance, 0.4096, places=10)
        self.assertEqual(hit_fuel.bc_type, "interior")

        # Ray from moderator at x = 0.05 along -x hits outer reflective boundary at distance 0.05
        hit_bc = lat.distance_to_boundary(np.array([0.05, cy, 0.0]), np.array([-1.0, 0.0, 0.0]))
        self.assertAlmostEqual(hit_bc.distance, 0.05, places=10)
        self.assertEqual(hit_bc.bc_type, "reflective")


class TestTransportBenchmarks(unittest.TestCase):
    def test_pure_absorber_beam_transmission(self) -> None:
        sigma_a = 0.75
        L = 2.0
        mu0 = 0.8
        mat = MaterialLibrary.one_group("PureAbs", sigma_s=0.0, sigma_a=sigma_a)
        slab = SlabGeometry(L, mat, left_bc="vacuum", right_bc="vacuum")
        engine = TransportEngine(slab, implicit_capture=False, anisotropic=False)

        n = 15000
        rng = np.random.default_rng(101)
        src_pos = np.full((n, 3), [1e-6, 0.0, 0.0])
        src_grp = np.zeros(n, dtype=np.int64)
        src_dir = np.tile(np.array([mu0, math.sqrt(1.0 - mu0 * mu0), 0.0]), (n, 1))

        tallies, _ = engine.transport_batch(src_pos, src_grp, rng, source_directions=src_dir)
        mc_trans = tallies.transmission_rate / n
        exact = pure_absorber_beam_transmission(sigma_a, L, mu0)
        sigma = math.sqrt(exact * (1.0 - exact) / n)
        self.assertAlmostEqual(mc_trans, exact, delta=3.5 * sigma)

    def test_pure_absorber_escape_probability(self) -> None:
        sigma_a = 0.6
        L = 1.5
        mat = MaterialLibrary.one_group("PureAbs2", sigma_s=0.0, sigma_a=sigma_a)
        slab = SlabGeometry(L, mat, left_bc="vacuum", right_bc="vacuum")
        engine = TransportEngine(slab, implicit_capture=False, anisotropic=False)

        n = 15000
        rng = np.random.default_rng(202)
        src_pos = slab.sample_uniform_fission_source(rng, n)
        src_grp = np.zeros(n, dtype=np.int64)

        tallies, _ = engine.transport_batch(src_pos, src_grp, rng)
        mc_escape = tallies.leakage_rate / n
        exact = pure_absorber_slab_escape_probability(sigma_a, L)
        sigma = math.sqrt(exact * (1.0 - exact) / n)
        self.assertAlmostEqual(mc_escape, exact, delta=3.5 * sigma)

    def test_infinite_medium_1g_kinf_convergence(self) -> None:
        mat = MaterialLibrary.one_group("Inf1G", sigma_s=0.65, sigma_a=0.35, sigma_f=0.20, nu=2.43)
        slab = SlabGeometry(5.0, mat, left_bc="reflective", right_bc="reflective")
        solver = CriticalitySolver(slab, n_particles=500, n_inactive=10, n_active=40, seed=303)
        res = solver.run()
        exact_k = mat.k_infinity()
        self.assertAlmostEqual(res.k_comb_mean, exact_k, delta=max(3.5 * res.k_comb_std, 0.015))
        self.assertAlmostEqual(res.leakage_fraction, 0.0, places=10)

    def test_infinite_medium_2g_kinf_convergence(self) -> None:
        # Homogenized 2-group multiplying medium with reflective boundaries
        fuel = MaterialLibrary.uo2_fuel(3.5)
        slab = SlabGeometry(4.0, fuel, left_bc="reflective", right_bc="reflective")
        solver = CriticalitySolver(slab, n_particles=600, n_inactive=12, n_active=45, seed=404)
        res = solver.run()
        exact_k = fuel.k_infinity()
        self.assertAlmostEqual(res.k_comb_mean, exact_k, delta=max(3.5 * res.k_comb_std, 0.015))


class TestCriticalityBenchmarksAndVarianceReduction(unittest.TestCase):
    def test_peierls_slab_and_sphere_canonical_dimensions(self) -> None:
        # Canonical Sood/Case-Zweifel c = 1.40, Sigma_t = 1.0:
        # Bare slab half-thickness a_c = 0.73660 mfp -> full thickness L_c = 1.4732 mfp
        # Bare sphere radius R_c = 1.9854 mfp
        bm_slab = BenchmarkSuite.critical_bare_slab_1g(1.40)
        self.assertAlmostEqual(bm_slab.dimension, 1.4732, delta=0.002)

        bm_sph = BenchmarkSuite.critical_bare_sphere_1g(1.40)
        self.assertAlmostEqual(bm_sph.dimension, 1.9854, delta=0.004)

    def test_critical_bare_slab_1g_monte_carlo(self) -> None:
        bm = BenchmarkSuite.critical_bare_slab_1g(1.40)
        slab = SlabGeometry(bm.dimension, bm.material, left_bc="vacuum", right_bc="vacuum")
        solver = CriticalitySolver(
            slab,
            n_particles=1200,
            n_inactive=20,
            n_active=60,
            implicit_capture=True,
            anisotropic=False,
            seed=505,
        )
        res = solver.run()
        self.assertAlmostEqual(res.k_comb_mean, 1.0, delta=max(3.5 * res.k_comb_std, 0.012))

    def test_critical_bare_sphere_1g_monte_carlo(self) -> None:
        bm = BenchmarkSuite.critical_bare_sphere_1g(1.40)
        sphere = SphereGeometry(bm.dimension, bm.material, outer_bc="vacuum")
        solver = CriticalitySolver(
            sphere,
            n_particles=1200,
            n_inactive=20,
            n_active=60,
            implicit_capture=True,
            anisotropic=False,
            seed=606,
        )
        res = solver.run()
        self.assertAlmostEqual(res.k_comb_mean, 1.0, delta=max(3.5 * res.k_comb_std, 0.012))

    def test_implicit_capture_unbiasedness_and_variance_reduction(self) -> None:
        # Compare fixed-source single-generation variance on a multiplying slab
        mat = MaterialLibrary.one_group("VRTest", sigma_s=0.60, sigma_a=0.40, sigma_f=0.22, nu=2.43)
        slab = SlabGeometry(3.0, mat, left_bc="vacuum", right_bc="vacuum")

        n = 4000
        rng1 = np.random.default_rng(707)
        rng2 = np.random.default_rng(708)
        src_pos = slab.sample_uniform_fission_source(rng1, n)
        src_grp = np.zeros(n, dtype=np.int64)

        eng_analog = TransportEngine(slab, implicit_capture=False, anisotropic=False)
        eng_implicit = TransportEngine(slab, implicit_capture=True, anisotropic=False, weight_cutoff=0.20)

        t_ana, (col_ana, _) = eng_analog.transport_batch(
            src_pos, src_grp, rng1, return_per_history_scores=True
        )
        t_imp, (col_imp, _) = eng_implicit.transport_batch(
            src_pos, src_grp, rng2, return_per_history_scores=True
        )

        # Analog fission estimator vs Implicit collision estimator
        # In pure analog, analog estimator variance is significantly larger than implicit collision variance
        mean_ana = float(np.mean(col_ana))
        std_ana = float(np.std(col_ana, ddof=1) / math.sqrt(n))
        mean_imp = float(np.mean(col_imp))
        std_imp = float(np.std(col_imp, ddof=1) / math.sqrt(n))

        # Both estimators are unbiased (agree within 3.5 combined sigma)
        combined_sigma = math.sqrt(std_ana**2 + std_imp**2)
        self.assertAlmostEqual(mean_ana, mean_imp, delta=3.5 * combined_sigma)
        # Implicit capture strictly reduces per-history variance
        self.assertLess(std_imp, std_ana)

    def test_shannon_entropy_convergence_from_point_source(self) -> None:
        lat = PinLatticeGeometry(
            n_pins=5,
            fuel_material=MaterialLibrary.uo2_fuel(3.5),
            moderator_material=MaterialLibrary.light_water(0.72),
            boundary_bc="reflective",
            mesh_subdivision=1,
        )
        solver = CriticalitySolver(
            lat, n_particles=400, n_inactive=25, n_active=20, seed=808
        )
        res = solver.run(initial_source="point")
        # Initial point source sits in a single mesh bin -> H_0 == 0.0 bits
        self.assertAlmostEqual(float(res.shannon_entropy[0]), 0.0, places=9)
        # Converged active cycles spread across all 25 pins -> H_active close to log2(25) ~ 4.64 bits
        active_h = float(np.mean(res.shannon_entropy[solver.n_inactive :]))
        self.assertGreater(active_h, 3.8)


class TestPWRAssemblyPhysics(unittest.TestCase):
    def test_enrichment_increases_pin_cell_keff(self) -> None:
        low_cell = PinLatticeGeometry(
            n_pins=1,
            fuel_material=MaterialLibrary.uo2_fuel(2.0),
            moderator_material=MaterialLibrary.light_water(0.72),
            boundary_bc="reflective",
        )
        high_cell = PinLatticeGeometry(
            n_pins=1,
            fuel_material=MaterialLibrary.uo2_fuel(4.8),
            moderator_material=MaterialLibrary.light_water(0.72),
            boundary_bc="reflective",
        )
        r_low = CriticalitySolver(low_cell, n_particles=400, n_inactive=10, n_active=25, seed=901).run()
        r_high = CriticalitySolver(high_cell, n_particles=400, n_inactive=10, n_active=25, seed=902).run()

        self.assertGreater(r_high.k_comb_mean, r_low.k_comb_mean + 0.12)
        self.assertGreater(r_high.k_comb_mean, 1.30)

    def test_control_rod_negative_reactivity_worth(self) -> None:
        base_lat = PinLatticeGeometry(
            n_pins=5,
            fuel_material=MaterialLibrary.uo2_fuel(3.5),
            moderator_material=MaterialLibrary.light_water(0.72),
            control_rod_positions=[],
            boundary_bc="reflective",
        )
        rodded_lat = PinLatticeGeometry(
            n_pins=5,
            fuel_material=MaterialLibrary.uo2_fuel(3.5),
            moderator_material=MaterialLibrary.light_water(0.72),
            control_rod_positions=[(1, 1), (1, 3), (2, 2), (3, 1), (3, 3)],
            boundary_bc="reflective",
        )
        r_unrodded = CriticalitySolver(base_lat, n_particles=400, n_inactive=12, n_active=25, seed=910).run()
        r_rodded = CriticalitySolver(rodded_lat, n_particles=400, n_inactive=12, n_active=25, seed=911).run()

        delta_k = r_rodded.k_comb_mean - r_unrodded.k_comb_mean
        sigma_diff = math.sqrt(r_rodded.k_comb_std**2 + r_unrodded.k_comb_std**2)
        self.assertLess(delta_k, -0.15)
        self.assertGreater(abs(delta_k) / max(sigma_diff, 1e-6), 8.0)

    def test_reflector_increases_spherical_keff_and_records_tracks(self) -> None:
        core_mat = MaterialLibrary.one_group("Core", 0.70, 0.30, 0.28, 2.43)
        refl_mat = MaterialLibrary.one_group("Refl", 0.92, 0.08, 0.0, 0.0)
        bare = SphereGeometry(1.4, core_mat, outer_bc="vacuum")
        reflected = SphereGeometry(shells=[(1.4, core_mat), (3.4, refl_mat)], outer_bc="vacuum")

        r_bare = CriticalitySolver(bare, n_particles=400, n_inactive=10, n_active=25, seed=920).run()
        r_refl = CriticalitySolver(reflected, n_particles=400, n_inactive=10, n_active=25, seed=921).run(
            record_final_cycle_tracks=True, max_tracks_recorded=200
        )

        self.assertGreater(r_refl.k_comb_mean, r_bare.k_comb_mean + 0.08)
        self.assertGreater(len(r_refl.tracks), 20)
        self.assertGreater(float(np.sum(r_refl.flux_mesh)), 0.0)
        self.assertGreater(float(np.sum(r_refl.fission_mesh)), 0.0)


if __name__ == "__main__":
    unittest.main()
