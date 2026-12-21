#!/usr/bin/env python3
"""End-to-end, single-process, zero-reload (B5) 100A sand workflow for Section 7 (R1):
  1. Step 1: Uniform periodic seeding with the 10-bin mass-weighted 100A sand PSD (~59k spheres)
  2. Step 2: 5-step frictionless radius expansion (S_r = 0.5)
  3. Step 3: Velocity-purged stress balance & friction restoration (mu=0.451, mu_r=0.55)
  4. Step 4: Two-phase affine servo at 5 kPa (alpha_t=0.001, whole-cell force+torque+KE gates)
             -> saves accepted_state.npz, inletPGDEM.mdpa, run_summary.json
  5. Phase 5 (in-memory continuous, zero-reload B5): Isotropic consolidation 5 -> 100 kPa
             -> logs peak strain rate & inertial number (Q16), saves consolidated_state.npz,
                consolidation_summary.json
  6. Phase 6 (in-memory continuous, zero-reload B5): Drained periodic triaxial shear (0 -> 20.5%)
             at cell closing velocity 0.0731 m/s (TriaxialLoadingVelocity=0.3655 at n_servo=10)
             -> logs triaxial_curve.txt, saves triaxial_summary.json & provenance.json
"""

import argparse
import json
import math
import os
import shutil
import sys
import time
from pathlib import Path
import numpy as np

import KratosMultiphysics
from KratosMultiphysics import *
from KratosMultiphysics.DEMApplication import *
from KratosMultiphysics.DEMApplication.DEM_analysis_stage import DEMAnalysisStage
from KratosMultiphysics import Logger

try:
    from KratosMultiphysics.DEMApplication import PeriodicSphereFastKernel as _PeriodicSphereFastKernel
except ImportError:
    _PeriodicSphereFastKernel = None


# 10-bin mass-weighted 100A sand PSD decoded from fig_100A_psd.pdf (d_min=0.080 mm, d_max=0.3125 mm)
SAND_100A_EDGES_MM = np.array([0.080, 0.095, 0.107, 0.135, 0.156, 0.176, 0.189, 0.200, 0.232, 0.264, 0.3125])
SAND_100A_D_BINS_M = np.sqrt(SAND_100A_EDGES_MM[:-1] * SAND_100A_EDGES_MM[1:]) * 1e-3
SAND_100A_R_BINS_M = 0.5 * SAND_100A_D_BINS_M
_V_BINS = (4.0 / 3.0) * math.pi * (SAND_100A_R_BINS_M**3)
_W_NUM = 0.10 / _V_BINS
SAND_100A_P_NUM = _W_NUM / np.sum(_W_NUM)


def write_mdpa(path: Path, positions: np.ndarray, radii: np.ndarray) -> None:
    with open(path, "w") as f:
        f.write("Begin ModelPartData\nEnd ModelPartData\n\nBegin Properties 1\nEnd Properties\n\n")
        f.write("Begin Nodes\n")
        for idx, (x, y, z) in enumerate(positions, 1):
            f.write(f"{idx} {x:.12g} {y:.12g} {z:.12g}\n")
        f.write("End Nodes\n\nBegin Elements SphericParticle3D\n")
        for idx in range(1, len(radii) + 1):
            f.write(f"{idx} 1 {idx}\n")
        f.write("End Elements\n\nBegin NodalData RADIUS\n")
        for idx, r in enumerate(radii, 1):
            f.write(f"{idx} 0 {r:.12g}\n")
        f.write("End NodalData\n\nBegin SubModelPart DEMParts_Body\nBegin SubModelPartNodes\n")
        for idx in range(1, len(radii) + 1):
            f.write(f"{idx}\n")
        f.write("End SubModelPartNodes\nBegin SubModelPartElements\n")
        for idx in range(1, len(radii) + 1):
            f.write(f"{idx}\n")
        f.write("End SubModelPartElements\nBegin SubModelPartConditions\nEnd SubModelPartConditions\nEnd SubModelPart\n")


def seed_100a_particles(
    alpha_trial: float,
    box_length: float = 0.005,
    init_scale: float = 0.5,
    rng: np.random.Generator | None = None,
    use_cpp_rsa: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Non-overlapping periodic RSA seeding at scaled radius S_r * r_target (Step 1 of IRESC)."""
    if rng is None:
        rng = np.random.default_rng()
    aim_vol = (box_length**3) * alpha_trial
    # Draw in vectorized batches until cumulative volume >= aim_vol
    radii_list = []
    cum_vol = 0.0
    while cum_vol < aim_vol:
        batch = rng.choice(SAND_100A_R_BINS_M, size=8192, p=SAND_100A_P_NUM)
        vols = (4.0 / 3.0) * math.pi * (batch**3)
        csum = np.cumsum(vols)
        if cum_vol + csum[-1] >= aim_vol:
            cut = int(np.searchsorted(csum, aim_vol - cum_vol, side="left")) + 1
            radii_list.append(batch[:cut])
            cum_vol += float(csum[cut - 1])
            break
        radii_list.append(batch)
        cum_vol += float(csum[-1])
    radii = np.concatenate(radii_list)
    # Place largest particles first for fast, overlap-free periodic RSA at S_r = 0.5 (alpha_0 ~ 0.075)
    order = np.argsort(-radii)
    radii = np.ascontiguousarray(radii[order], dtype=np.float64)

    if use_cpp_rsa and _PeriodicSphereFastKernel is not None:
        cpp_seed = int(rng.integers(0, (1 << 63) - 1))
        positions = _PeriodicSphereFastKernel.PlacePeriodicRSA(
            radii, float(init_scale), float(box_length), cpp_seed
        )
        return positions, radii

    r_init = radii * init_scale
    n_tot = len(radii)

    max_d = 2.0 * float(r_init[0])
    n_grid = max(3, int(math.floor(box_length / max_d)))
    cell_size = box_length / n_grid
    cells: dict[tuple[int, int, int], list[tuple[float, float, float, float]]] = {}
    positions = np.empty((n_tot, 3), dtype=float)
    half_L = 0.5 * box_length

    for i in range(n_tot):
        ri = float(r_init[i])
        placed = False
        for _ in range(2000):
            x = float(rng.uniform(0.0, box_length))
            y = float(rng.uniform(0.0, box_length))
            z = float(rng.uniform(0.0, box_length))
            ix = int(x / cell_size) % n_grid
            iy = int(y / cell_size) % n_grid
            iz = int(z / cell_size) % n_grid
            overlap = False
            for dx_c in (-1, 0, 1):
                nx = (ix + dx_c) % n_grid
                for dy_c in (-1, 0, 1):
                    ny = (iy + dy_c) % n_grid
                    for dz_c in (-1, 0, 1):
                        nz = (iz + dz_c) % n_grid
                        bucket = cells.get((nx, ny, nz))
                        if not bucket:
                            continue
                        for bx, by, bz, br in bucket:
                            ddx = x - bx
                            if ddx > half_L:
                                ddx -= box_length
                            elif ddx < -half_L:
                                ddx += box_length
                            ddy = y - by
                            if ddy > half_L:
                                ddy -= box_length
                            elif ddy < -half_L:
                                ddy += box_length
                            ddz = z - bz
                            if ddz > half_L:
                                ddz -= box_length
                            elif ddz < -half_L:
                                ddz += box_length
                            rsum = ri + br
                            if ddx * ddx + ddy * ddy + ddz * ddz < rsum * rsum:
                                overlap = True
                                break
                        if overlap:
                            break
                    if overlap:
                        break
                if overlap:
                    break
            if not overlap:
                cells.setdefault((ix, iy, iz), []).append((x, y, z, ri))
                positions[i, 0] = x - half_L
                positions[i, 1] = y - half_L
                positions[i, 2] = z - half_L
                placed = True
                break
        if not placed:
            raise RuntimeError(f"RSA seeding failed to place particle {i}/{n_tot} at init_scale={init_scale}")

    return positions, radii


class ExpansionStage(DEMAnalysisStage):
    def __init__(
        self,
        model,
        params,
        purge_every: int = 10,
        frictional: bool = False,
        mu: float = 0.0,
        mu_r: float = 0.0,
    ):
        self._frictional = bool(frictional)
        self._mu = float(mu)
        self._mu_r = float(mu_r)
        super().__init__(model, params)
        self._purge_every = int(purge_every)
        self._step_cnt = 0

    def ReadMaterialsFile(self):
        super().ReadMaterialsFile()
        f_s = self._mu if self._frictional else 0.0
        f_r = self._mu_r if self._frictional else 0.0
        self.DEM_material_parameters["material_relations"][0]["Variables"]["STATIC_FRICTION"].SetDouble(f_s)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["DYNAMIC_FRICTION"].SetDouble(f_s)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["ROLLING_FRICTION"].SetDouble(f_r)

    def OutputSolutionStep(self):
        self._step_cnt += 1
        if self._purge_every > 0 and (self._step_cnt % self._purge_every == 0):
            self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)

    def ExportPositions(self) -> np.ndarray:
        return np.array([[n.X, n.Y, n.Z] for n in self.spheres_model_part.Nodes], dtype=float)


class Full100AStage(DEMAnalysisStage):
    def __init__(
        self,
        model,
        params,
        *,
        alpha_target: float,
        alpha_tol: float = 0.001,
        gen_stress_Pa: float = 5000.0,
        gen_stress_tol_Pa: float = 100.0,
        consol_stress_Pa: float = 100000.0,
        target_axial_strain: float = 0.205,
        triaxial_v_command: float = 0.3655,
        trial_index: int = 1,
        is_last_try: bool = False,
        mu_mat: float = 0.451,
        mu_r_mat: float = 0.55,
        shear_servo_beta: float = 100.0,
        shear_servo_ni: float = 200.0,
        ref_box_length: float = 0.005,
        servo_i_max: float = 1.0e-3,
        servo_p_min_Pa: float = 1000.0,
        rho_grain: float = 2650.0,
        frictional_prep: bool = False,
        allow_phase_b: bool = True,
    ):
        self.frictional_prep = bool(frictional_prep)
        self.allow_phase_b = bool(allow_phase_b)
        super().__init__(model, params)
        self.alpha_target = float(alpha_target)
        self.alpha_tol = float(alpha_tol)
        self.gen_stress = float(gen_stress_Pa)
        self.gen_stress_tol = float(gen_stress_tol_Pa)
        self.consol_stress = float(consol_stress_Pa)
        self.target_axial_strain = float(target_axial_strain)
        self.triaxial_v_command = float(triaxial_v_command)
        self.trial_index = int(trial_index)
        self.is_last_try = bool(is_last_try)
        self.mu_mat = float(mu_mat)
        self.mu_r_mat = float(mu_r_mat)
        self.shear_servo_beta = float(shear_servo_beta)
        self.shear_servo_ni = float(shear_servo_ni)
        self.ref_box_length = float(ref_box_length)
        self.servo_i_max = float(servo_i_max)
        self.servo_p_min_Pa = float(servo_p_min_Pa)
        self.rho_grain = float(rho_grain)

        self.phase = "step3_relax"
        self.check_freq = 250  # 5 us at dt = 2e-8 s
        self.check_counter = 0
        self.last_p_mean = 1.0e9
        self.zero_friction_phase = False
        self.zero_friction_counter = 0
        self.measured_stress_list = []
        self.phase_b_cycles = 0
        self.step3_restore_state = None
        self.servo_start_state = None
        self.gen_status = None
        self.final_5kpa_alpha = None
        self.stop_run = False
        self.wall_t0 = time.perf_counter()

        # Step 4, consolidation & triaxial diagnostics
        self.step4_peak_inertial_num = 0.0
        self.step4_qs_clamped = 0
        self.consol_peak_strain_rate = 0.0
        self.consol_peak_inertial_num = 0.0
        self.consol_vmax_clamped = 0
        self.aniso_v_int = [0.0, 0.0, 0.0]
        self.shear_peak_inertial_num = 0.0
        self.shear_v_int_x = 0.0
        self.shear_v_int_z = 0.0
        self.shear_s3_samples = []
        self.Lx0 = self.Ly0 = self.Lz0 = None
        self.prev_L = None

    def ReadMaterialsFile(self):
        super().ReadMaterialsFile()
        f_s = self.mu_mat if self.frictional_prep else 0.0
        f_r = self.mu_r_mat if self.frictional_prep else 0.0
        self.DEM_material_parameters["material_relations"][0]["Variables"]["STATIC_FRICTION"].SetDouble(f_s)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["DYNAMIC_FRICTION"].SetDouble(f_s)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["ROLLING_FRICTION"].SetDouble(f_r)

    def Initialize(self):
        super().Initialize()
        self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
        self.total_solid_volume = sum(
            (4.0 / 3.0) * math.pi * (n.GetSolutionStepValue(RADIUS) ** 3)
            for n in self.spheres_model_part.Nodes
        )
        self.prev_L = self._box_lengths()

    def _box_lengths(self) -> tuple[float, float, float]:
        return (
            float(self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update),
            float(self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update),
            float(self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update),
        )

    def CalculateBoundingBoxMoveVelocityAnisotropic(self, measured_global_stress):
        """State-adaptive quasi-static inertial-number servo velocity selector
        (manuscript Algorithm 2 / Appendix C):
        caps |eps_dot_ii| <= (I_max / d50) * sqrt(max(p_mean, p_min) / rho) with
        configured ceiling I_max = 1e-3 (enforcing strain bound Δε_lim in velocity
        units), uses L_ref,servo = self.ref_box_length, and applies Pass-2
        conditional anti-windup with N_int = 250 and kappa_int = 0.5. Leaves
        near-equilibrium proportional relaxation (beta = 20) untouched while
        preventing non-quasi-static wall-slam densification.
        """
        s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
        servo_stress = s_cfg["BoundingBoxServoLoadingStress"].GetVector()
        beta = s_cfg["BoundingBoxServoLoadingFactor"].GetDouble()
        n_servo = s_cfg["BoundingBoxServoLoadingFrequency"].GetInt()
        d50 = s_cfg["MeanParticleDiameterD50"].GetDouble()
        young = s_cfg["ParticleYoungsModulus"].GetDouble()
        v_max_cfg = s_cfg["BoundingBoxServoLoadingVelocityMax"].GetDouble()
        dt = self.spheres_model_part.ProcessInfo.GetValue(DELTA_TIME)

        box_L = self._box_lengths()
        p_meas = (
            float(measured_global_stress[0][0])
            + float(measured_global_stress[1][1])
            + float(measured_global_stress[2][2])
        ) / 3.0
        p_eff = max(p_meas, self.servo_p_min_Pa)
        eps_dot_qs = (self.servo_i_max / d50) * math.sqrt(p_eff / self.rho_grain)
        base_coeff = beta * d50 / (dt * young)

        clamped_any = False
        for i in range(3):
            li = box_L[i]
            coeff_i = base_coeff * (li / self.ref_box_length)
            v_qs = min(0.5 * n_servo * li * eps_dot_qs, v_max_cfg)
            err_i = float(servo_stress[i]) - float(measured_global_stress[i][i])
            v_p = err_i * coeff_i
            if self.frictional_prep and abs(v_p) < v_qs:
                ki_i = coeff_i / 250.0
                self.aniso_v_int[i] = float(
                    np.clip(self.aniso_v_int[i] + ki_i * err_i, -0.5 * v_qs, 0.5 * v_qs)
                )
            v_cmd = v_p + (self.aniso_v_int[i] if self.frictional_prep else 0.0)
            if abs(v_cmd) > v_qs:
                clamped_any = True
            v_act = float(np.clip(v_cmd, -v_qs, v_qs))
            self.bounding_box_move_velocity[i] = v_act
            if self.phase == "step4_servo" and p_meas > 0.0:
                eps_dot_act = 2.0 * abs(v_act) / (n_servo * li)
                i_act = eps_dot_act * d50 * math.sqrt(self.rho_grain / p_eff)
                if i_act > self.step4_peak_inertial_num:
                    self.step4_peak_inertial_num = i_act

        if clamped_any:
            if self.phase == "step4_servo":
                self.step4_qs_clamped += 1
            elif self.phase == "phase5_consol":
                self.consol_vmax_clamped += 1

    def CalculateBoundingBoxMoveVelocityTriaxailLoading(self, measured_global_stress):
        """Overdamped discrete-time PI lateral servo for Phase 6 drained triaxial shear
        (manuscript parameters beta_shear, N_int,shear = self.shear_servo_ni, and
        L_ref,servo = self.ref_box_length). Eliminates steady-state confining-stress
        droop on lateral axes (x, z) under continuous axial compression while leaving
        Steps 1-5 IRESC generation/consolidation untouched.
        """
        s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
        servo_stress = s_cfg["BoundingBoxServoLoadingStress"].GetVector()
        d50 = s_cfg["MeanParticleDiameterD50"].GetDouble()
        young = s_cfg["ParticleYoungsModulus"].GetDouble()
        v_max = s_cfg["BoundingBoxServoLoadingVelocityMax"].GetDouble()
        dt = self.spheres_model_part.ProcessInfo.GetValue(DELTA_TIME)

        lx, _, lz = self._box_lengths()
        base_kp = self.shear_servo_beta * d50 / (dt * young)
        kp_x = base_kp * (lx / self.ref_box_length)
        kp_z = base_kp * (lz / self.ref_box_length)

        err_x = float(servo_stress[0] - measured_global_stress[0][0])
        err_z = float(servo_stress[2] - measured_global_stress[2][2])

        if self.shear_servo_ni > 0.0:
            ki_x = kp_x / self.shear_servo_ni
            ki_z = kp_z / self.shear_servo_ni
            self.shear_v_int_x = float(np.clip(self.shear_v_int_x + ki_x * err_x, -v_max, v_max))
            self.shear_v_int_z = float(np.clip(self.shear_v_int_z + ki_z * err_z, -v_max, v_max))

        vx = float(np.clip(kp_x * err_x + self.shear_v_int_x, -v_max, v_max))
        vz = float(np.clip(kp_z * err_z + self.shear_v_int_z, -v_max, v_max))

        self.bounding_box_move_velocity[0] = vx
        self.bounding_box_move_velocity[1] = s_cfg["TriaxialLoadingVelocity"].GetDouble()
        self.bounding_box_move_velocity[2] = vz

    def _set_friction(self, mu: float, mu_r: float | None = None) -> None:
        for props in self.spheres_model_part.Properties:
            for sub in props.GetSubProperties():
                sub[STATIC_FRICTION] = float(mu)
                sub[DYNAMIC_FRICTION] = float(mu)
                if mu_r is not None:
                    sub[ROLLING_FRICTION] = float(mu_r)

    def _compute_ke_norm(self) -> float:
        self.DEMEnergyCalculator.translational_kinematic_energy = (
            self.DEMEnergyCalculator.SpheresEnergyUtil.CalculateTranslationalKinematicEnergy(self.spheres_model_part)
        )
        self.DEMEnergyCalculator.rotational_kinematic_energy = (
            self.DEMEnergyCalculator.SpheresEnergyUtil.CalculateRotationalKinematicEnergy(self.spheres_model_part)
        )
        self.DEMEnergyCalculator.kinematic_energy = (
            self.DEMEnergyCalculator.translational_kinematic_energy
            + self.DEMEnergyCalculator.rotational_kinematic_energy
        )
        return float(self.DEMEnergyCalculator.CalculateNormalizedKinematicEnergy())

    def _compute_torque_unbalanced_ratio(self) -> float:
        n_nodes = self.spheres_model_part.NumberOfNodes()
        n_contacts = self.contact_model_part.NumberOfElements()
        if n_nodes == 0 or n_contacts == 0:
            return 0.0
        sum_m_sq = 0.0
        for node in self.spheres_model_part.Nodes:
            r = node.GetSolutionStepValue(RADIUS)
            if r > 0.0:
                m = node.GetSolutionStepValue(PARTICLE_MOMENT)
                sum_m_sq += (m[0] * m[0] + m[1] * m[1] + m[2] * m[2]) / (r * r)
        sum_f_sq = 0.0
        for elem in self.contact_model_part.Elements:
            cf = elem.GetValue(GLOBAL_CONTACT_FORCE)
            sum_f_sq += cf[0] * cf[0] + cf[1] * cf[1] + cf[2] * cf[2]
        if sum_f_sq <= 0.0:
            return 0.0
        return math.sqrt((sum_m_sq / n_nodes) / (sum_f_sq / n_contacts))

    def _save_snapshot(self, npz_path: Path, st, lx, ly, lz) -> None:
        pos = np.array([[n.X, n.Y, n.Z] for n in self.spheres_model_part.Nodes], dtype=float)
        rad = np.array([n.GetSolutionStepValue(RADIUS) for n in self.spheres_model_part.Nodes], dtype=float)
        node_ids = np.array([n.Id for n in self.spheres_model_part.Nodes], dtype=np.int64)
        id_to_idx = {int(nid): i for i, nid in enumerate(node_ids)}
        pairs = []
        cforces = []
        for elem in self.contact_model_part.Elements:
            nodes = elem.GetNodes()
            pairs.append((id_to_idx[nodes[0].Id], id_to_idx[nodes[1].Id]))
            cf = elem.GetValue(GLOBAL_CONTACT_FORCE)
            cforces.append((cf[0], cf[1], cf[2]))
        np.savez_compressed(
            npz_path,
            node_ids=node_ids,
            positions=pos,
            radii=rad,
            contact_pairs=np.array(pairs, dtype=np.int64) if pairs else np.empty((0, 2), dtype=np.int64),
            contact_forces=np.array(cforces, dtype=float) if cforces else np.empty((0, 3), dtype=float),
            box_min=np.array([self.BoundingBoxMinX_update, self.BoundingBoxMinY_update, self.BoundingBoxMinZ_update], dtype=float),
            box_max=np.array([self.BoundingBoxMaxX_update, self.BoundingBoxMaxY_update, self.BoundingBoxMaxZ_update], dtype=float),
            box_size=np.array([lx, ly, lz], dtype=float),
            stress_tensor=np.array([[float(st[i][j]) for j in range(3)] for i in range(3)], dtype=float),
        )

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()
        if self.check_counter == self.check_freq - 1:
            if self.DEM_parameters["ContactMeshOption"].GetBool():
                self.UpdateIsTimeToPrintInModelParts(True)

    def OutputSolutionStep(self):
        # Handle Phase-B 100-step sliding-friction drop
        if self.phase == "step4_servo" and self.zero_friction_phase:
            self.zero_friction_counter += 1
            if self.zero_friction_counter >= 100:
                self.zero_friction_counter = 0
                self._set_friction(self.mu_mat)
                self.zero_friction_phase = False

        self.check_counter += 1
        # Adaptive high-stress velocity purge in early Step 3 to prevent tunneling while keeping fast relaxation
        if self.phase == "step3_relax":
            if self.last_p_mean > 2.0e6 and (self.check_counter % 10 == 0):
                self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
            elif self.last_p_mean > 5.0e5 and (self.check_counter % 25 == 0):
                self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
            elif self.last_p_mean > 5.0e4 and (self.check_counter % 50 == 0):
                self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
        if self.check_counter < self.check_freq:
            return
        self.check_counter = 0

        lx, ly, lz = self._box_lengths()
        alpha_now = float(self.total_solid_volume / (lx * ly * lz))
        st = self.MeasureSphereForGettingGlobalStressTensor()
        sxx, syy, szz = float(st[0][0]), float(st[1][1]), float(st[2][2])
        p_mean = (sxx + syy + szz) / 3.0
        self.last_p_mean = p_mean
        mcn = float(self.MeasureGlobalMeanCoordinationNumber())

        dt_win = self.check_freq * self.spheres_model_part.ProcessInfo[DELTA_TIME]
        eps_dot_max = max(
            abs(lx - self.prev_L[0]) / max(self.prev_L[0], 1e-12),
            abs(ly - self.prev_L[1]) / max(self.prev_L[1], 1e-12),
            abs(lz - self.prev_L[2]) / max(self.prev_L[2], 1e-12),
        ) / max(dt_win, 1e-15)
        self.prev_L = (lx, ly, lz)
        i_num = eps_dot_max * 0.00018 * math.sqrt(2650.0 / max(abs(p_mean), 1.0))

        # --- PHASE 3: Step 3 Stress Balance ---
        if self.phase == "step3_relax":
            ke_norm = self._compute_ke_norm()
            f_ub = float(self.MeasureSphereForGettingPackingProperties(10.0 * max(lx, ly, lz), 0.0, 0.0, 0.0, "unbalanced_force"))
            with open("stress_tensor_0.txt", "a") as sf:
                sf.write(f"{self.time:.9g} {p_mean:.4f} {alpha_now:.8f} {sxx:.4f} {syy:.4f} {szz:.4f} {mcn:.5f} {f_ub:.6g}\n")

            if (alpha_now - self.alpha_target) > self.alpha_tol and not self.is_last_try:
                self.gen_status = "rejected_density_high_step3"
                self.stop_run = True
                return

            if p_mean < self.gen_stress:
                if self.step3_restore_state is None:
                    self.step3_restore_state = {"sim_time": float(self.time), "mean_stress": p_mean, "alpha_cell": alpha_now, "f_ub_cell": f_ub}
                self._set_friction(self.mu_mat, self.mu_r_mat)
                if f_ub <= 0.01 or p_mean < self.gen_stress_tol:
                    self.servo_start_state = {"sim_time": float(self.time), "mean_stress": p_mean, "alpha_cell": alpha_now, "f_ub_cell": f_ub}
                    self.measured_stress_list.clear()
                    self.phase = "step4_servo"
                    self.bounding_box_servo_loading_option = True
                    self.DEM_parameters["BoundingBoxMoveOption"].SetBool(True)
                    self.DEM_parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                    s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
                    s_cfg["BoundingBoxServoLoadingType"].SetString("anisotropic")
                    s_cfg["BoundingBoxServoLoadingStress"].SetVector([self.gen_stress, self.gen_stress, self.gen_stress])
                    print(f"[Step 3 -> Step 4] p={p_mean:.1f} Pa alpha={alpha_now:.6f} f_ub={f_ub:.4g}", flush=True)
            elif f_ub <= 0.01:
                m_ub = self._compute_torque_unbalanced_ratio()
                if m_ub <= 0.01:
                    if p_mean > self.gen_stress and not self.is_last_try:
                        self.gen_status = "rejected_stress_high_step3"
                        self.stop_run = True
                        return
                    self._set_friction(self.mu_mat, self.mu_r_mat)
                    self.measured_stress_list.clear()
                    self.phase = "step4_servo"
                    self.bounding_box_servo_loading_option = True
                    self.DEM_parameters["BoundingBoxMoveOption"].SetBool(True)
                    self.DEM_parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                else:
                    self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
            else:
                self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)
            return

        # --- PHASE 4: Step 4 Two-Phase Affine Servo at 5 kPa ---
        if self.phase == "step4_servo":
            if self.zero_friction_phase:
                return
            ke_norm = self._compute_ke_norm()
            f_ub = float(self.MeasureSphereForGettingPackingProperties(10.0 * max(lx, ly, lz), 0.0, 0.0, 0.0, "unbalanced_force"))
            with open("stress_tensor_1.txt", "a") as sf:
                sf.write(f"{self.time:.9g} {p_mean:.4f} {alpha_now:.8f} {sxx:.4f} {syy:.4f} {szz:.4f} {mcn:.5f} {f_ub:.6g}\n")
            self.measured_stress_list.append(p_mean)

            if len(self.measured_stress_list) >= 5:
                mad = float(np.mean([abs(x - self.gen_stress) for x in self.measured_stress_list[-5:]]))
                max_comp_err = max(abs(sxx - self.gen_stress), abs(syy - self.gen_stress), abs(szz - self.gen_stress))
                if mad <= self.gen_stress_tol and max_comp_err <= self.gen_stress_tol and abs(p_mean - self.gen_stress) <= self.gen_stress_tol:
                    if f_ub <= 0.01 and ke_norm <= 1e-6:
                        m_ub = self._compute_torque_unbalanced_ratio()
                        if m_ub <= 0.01:
                            if self.allow_phase_b and (self.alpha_target - alpha_now) > self.alpha_tol and self.phase_b_cycles < 1000:
                                self._set_friction(0.0)
                                self.zero_friction_phase = True
                                self.zero_friction_counter = 0
                                self.measured_stress_list.clear()
                                self.phase_b_cycles += 1
                            else:
                                # Equilibrated at 5 kPa! Save 5 kPa state and pause for outer trial selector
                                if abs(alpha_now - self.alpha_target) <= self.alpha_tol:
                                    self.gen_status = "accepted"
                                elif (alpha_now - self.alpha_target) > self.alpha_tol:
                                    self.gen_status = "overshoot_equilibrated"
                                elif not self.allow_phase_b:
                                    self.gen_status = "frictional_floor_equilibrated"
                                else:
                                    self.gen_status = "cycle_cap_equilibrated"
                                self.final_5kpa_alpha = alpha_now
                                self._save_snapshot(Path("accepted_state.npz"), st, lx, ly, lz)
                                run_summary = {
                                    "status": self.gen_status,
                                    "prep_mode": "frictional_step2" if self.frictional_prep else "frictionless_step2",
                                    "trial_index": self.trial_index,
                                    "n_particles": int(self.spheres_model_part.NumberOfNodes()),
                                    "n_contacts": int(self.contact_model_part.NumberOfElements()),
                                    "alpha_cell": alpha_now,
                                    "target_alpha": self.alpha_target,
                                    "alpha_residual": alpha_now - self.alpha_target,
                                    "void_ratio": (1.0 - alpha_now) / alpha_now,
                                    "Dr_DEM_pct": 100.0 * (0.76 - (1.0 - alpha_now) / alpha_now) / 0.26,
                                    "box_size": [lx, ly, lz],
                                    "stress_tensor": [[float(st[i][j]) for j in range(3)] for i in range(3)],
                                    "mean_stress": p_mean,
                                    "f_ub_cell": f_ub,
                                    "m_ub_cell": m_ub,
                                    "normalized_kinetic_energy": ke_norm,
                                    "mcn_global": mcn,
                                    "phase_b_cycles": self.phase_b_cycles,
                                    "step3_restore_state": self.step3_restore_state,
                                    "servo_start_state": self.servo_start_state,
                                    "servo_i_max": self.servo_i_max,
                                    "servo_p_min_Pa": self.servo_p_min_Pa,
                                    "step4_peak_inertial_number": self.step4_peak_inertial_num,
                                    "step4_qs_clamped_updates": self.step4_qs_clamped,
                                    "sim_time_5kPa": float(self.time),
                                    "wall_time_5kPa_sec": float(time.perf_counter() - self.wall_t0),
                                }
                                Path("run_summary.json").write_text(json.dumps(run_summary, indent=2) + "\n")
                                print(
                                    f"[5 kPa {self.gen_status.upper()}] trial={self.trial_index} alpha={alpha_now:.6f} "
                                    f"p={p_mean:.1f} Pa Z={mcn:.4f} k={self.phase_b_cycles} "
                                    f"wall={run_summary['wall_time_5kPa_sec']/60:.1f}m",
                                    flush=True,
                                )
                                self.stop_run = True
            return

        # --- PHASE 5: In-Memory Isotropic Consolidation 5 -> 100 kPa (B5 exact history) ---
        if self.phase == "phase5_consol":
            self.consol_peak_strain_rate = max(self.consol_peak_strain_rate, eps_dot_max)
            self.consol_peak_inertial_num = max(self.consol_peak_inertial_num, i_num)

            ke_norm = self._compute_ke_norm()
            f_ub = float(self.MeasureSphereForGettingPackingProperties(10.0 * max(lx, ly, lz), 0.0, 0.0, 0.0, "unbalanced_force"))
            with open("consolidation_trace.txt", "a") as cf:
                cf.write(f"{self.time:.9g} {alpha_now:.8f} {p_mean:.2f} {sxx:.2f} {syy:.2f} {szz:.2f} {f_ub:.6g} {ke_norm:.6g} {mcn:.5f} {i_num:.6g}\n")

            max_err = max(abs(sxx - self.consol_stress), abs(syy - self.consol_stress), abs(szz - self.consol_stress))
            if max_err <= 500.0 and f_ub <= 0.01 and ke_norm <= 1e-6:
                m_ub = self._compute_torque_unbalanced_ratio()
                if m_ub <= 0.01:
                    self.Lx0, self.Ly0, self.Lz0 = lx, ly, lz
                    e_c = (1.0 - alpha_now) / alpha_now
                    dr_c = 100.0 * (0.76 - e_c) / 0.26
                    consol_summary = {
                        "alpha_cell": alpha_now,
                        "void_ratio": e_c,
                        "Dr_DEM_pct": dr_c,
                        "mean_stress_Pa": p_mean,
                        "stress_tensor": [[float(st[i][j]) for j in range(3)] for i in range(3)],
                        "f_ub_cell": f_ub,
                        "m_ub_cell": m_ub,
                        "ke_norm": ke_norm,
                        "Z_cell": mcn,
                        "box_lengths_m": [lx, ly, lz],
                        "peak_strain_rate_s_inv": self.consol_peak_strain_rate,
                        "peak_inertial_number": self.consol_peak_inertial_num,
                        "vmax_clamped_polls": self.consol_vmax_clamped,
                        "sim_time_s": float(self.time),
                        "wall_time_sec": float(time.perf_counter() - self.wall_t0),
                    }
                    Path("consolidation_summary.json").write_text(json.dumps(consol_summary, indent=2) + "\n")
                    self._save_snapshot(Path("consolidated_state.npz"), st, lx, ly, lz)
                    print(
                        f"[100 kPa CONSOLIDATED] alpha={alpha_now:.5f} e={e_c:.4f} Dr={dr_c:.2f}% "
                        f"p={p_mean:.1f} Pa Z={mcn:.4f} I_peak={self.consol_peak_inertial_num:.3e} -> starting drained shear",
                        flush=True,
                    )
                    self.phase = "phase6_shear"
                    self.shear_v_int_x = 0.0
                    self.shear_v_int_z = 0.0
                    s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
                    s_cfg["BoundingBoxServoLoadingType"].SetString("triaxail_loading")
                    s_cfg["TriaxialLoadingVelocity"].SetDouble(self.triaxial_v_command)
                    with open("triaxial_curve.txt", "w") as tf:
                        tf.write("# time eps_a_eng eps_a_log eps_v_eng eps_v_log q_Pa p_Pa sxx syy szz Lx Ly Lz Z_cell I_num\n")
            return

        # --- PHASE 6: In-Memory Drained Periodic Triaxial Shear (0 -> 20.5%) ---
        if self.phase == "phase6_shear":
            self.shear_peak_inertial_num = max(self.shear_peak_inertial_num, i_num)
            eps_a_eng = (self.Ly0 - ly) / self.Ly0
            eps_a_log = -math.log(ly / self.Ly0)
            v0 = self.Lx0 * self.Ly0 * self.Lz0
            v_now = lx * ly * lz
            eps_v_eng = (v0 - v_now) / v0
            eps_v_log = -math.log(v_now / v0)
            s3_pa = 0.5 * (sxx + szz)
            q_pa = syy - s3_pa
            if eps_a_eng >= 0.001:
                self.shear_s3_samples.append(s3_pa)
            with open("triaxial_curve.txt", "a") as tf:
                tf.write(
                    f"{self.time:.9g} {eps_a_eng:.8f} {eps_a_log:.8f} {eps_v_eng:.8f} {eps_v_log:.8f} "
                    f"{q_pa:.3f} {p_mean:.3f} {sxx:.3f} {syy:.3f} {szz:.3f} "
                    f"{lx:.8f} {ly:.8f} {lz:.8f} {mcn:.5f} {i_num:.6g}\n"
                )
            if eps_a_eng >= self.target_axial_strain:
                s3_arr = np.array(self.shear_s3_samples, dtype=float) if self.shear_s3_samples else np.array([s3_pa])
                triax_summary = {
                    "terminal_eps_a_eng": eps_a_eng,
                    "terminal_eps_v_eng": eps_v_eng,
                    "terminal_q_Pa": q_pa,
                    "terminal_p_Pa": p_mean,
                    "terminal_s3_Pa": s3_pa,
                    "s3_mean_Pa": float(np.mean(s3_arr)),
                    "s3_min_Pa": float(np.min(s3_arr)),
                    "s3_max_Pa": float(np.max(s3_arr)),
                    "s3_max_abs_err_Pa": float(np.max(np.abs(s3_arr - self.consol_stress))),
                    "shear_servo_beta": self.shear_servo_beta,
                    "shear_servo_ni": self.shear_servo_ni,
                    "terminal_Z_cell": mcn,
                    "shear_peak_inertial_number": self.shear_peak_inertial_num,
                    "triaxial_v_command": self.triaxial_v_command,
                    "total_wall_time_sec": float(time.perf_counter() - self.wall_t0),
                }
                Path("triaxial_summary.json").write_text(json.dumps(triax_summary, indent=2) + "\n")
                print(
                    f"[TRIAXIAL DONE] eps_a={100*eps_a_eng:.2f}% eps_v={100*eps_v_eng:.2f}% "
                    f"q={q_pa/1000:.1f} kPa s3_mean={triax_summary['s3_mean_Pa']/1000:.3f} kPa "
                    f"(max_err={triax_summary['s3_max_abs_err_Pa']:.1f} Pa) I_peak={self.shear_peak_inertial_num:.3e}",
                    flush=True,
                )
                self.stop_run = True

    def ContinueConsolidationAndShear(self) -> None:
        """Continue in-memory from accepted/fallback 5 kPa state through Phase 5 (100 kPa) and Phase 6 (shear)."""
        self.stop_run = False
        self.phase = "phase5_consol"
        self.aniso_v_int = [0.0, 0.0, 0.0]
        s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
        s_cfg["BoundingBoxServoLoadingType"].SetString("anisotropic")
        s_cfg["BoundingBoxServoLoadingStress"].SetVector([self.consol_stress, self.consol_stress, self.consol_stress])
        print(
            f"[CONTINUING IN-MEMORY] trial={self.trial_index} alpha_5kPa={self.final_5kpa_alpha:.6f} -> 100 kPa consolidation & shear",
            flush=True,
        )
        self.RunSolutionLoop()

    def RunSolutionLoop(self):
        while self.KeepAdvancingSolutionLoop():
            self.time = self._GetSolver().AdvanceInTime(self.time)
            self.InitializeSolutionStep()
            self._GetSolver().Predict()
            self._GetSolver().SolveSolutionStep()
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()
            if self.stop_run:
                break


class FastKernel100AStage:
    """In-memory IEEE-754 float64 PeriodicSphereFastKernel driver matching ExpansionStage + Full100AStage
    physics, servo laws, convergence gates, and output files without ASCII .mdpa reload round-trips.
    """

    PHASE_EXPANSION = 1
    PHASE_STEP3_RELAX = 2
    PHASE_STEP4_SERVO = 3
    PHASE_CONSOL = 4
    PHASE_SHEAR = 5

    SERVO_NONE = 0
    SERVO_ANISO_QS = 1
    SERVO_TRIAXIAL_PI = 2

    def __init__(
        self,
        *,
        positions_init: np.ndarray,
        radii_target: np.ndarray,
        trial_dir: Path,
        box_length: float = 0.005,
        dt: float = 2.0e-8,
        final_time: float = 10.0,
        neighbour_search_freq: int = 10,
        search_tolerance: float = 0.0,
        verlet_skin: float = 2.0e-6,
        alpha_target: float,
        alpha_tol: float = 0.001,
        gen_stress_Pa: float = 5000.0,
        gen_stress_tol_Pa: float = 100.0,
        consol_stress_Pa: float = 100000.0,
        target_axial_strain: float = 0.205,
        triaxial_v_command: float = 0.3655,
        trial_index: int = 1,
        is_last_try: bool = False,
        mu_mat: float = 0.40,
        mu_r_mat: float = 0.35,
        young: float = 5.0e9,
        poisson: float = 0.20,
        restitution: float = 0.545,
        friction_decay: float = 500.0,
        servo_beta: float = 20.0,
        n_step_servo: int = 10,
        d50: float = 0.00018,
        v_max: float = 1.0,
        shear_servo_beta: float = 100.0,
        shear_servo_ni: float = 200.0,
        ref_box_length: float = 0.005,
        servo_i_max: float = 1.0e-3,
        servo_p_min_Pa: float = 1000.0,
        rho_grain: float = 2650.0,
        frictional_prep: bool = False,
        allow_phase_b: bool = True,
        wall_t0: float | None = None,
    ):
        if _PeriodicSphereFastKernel is None:
            raise RuntimeError("PeriodicSphereFastKernel is not available in KratosDEMApplication")

        self.trial_dir = Path(trial_dir)
        self.positions_init = np.ascontiguousarray(positions_init, dtype=np.float64)
        self.radii_target = np.ascontiguousarray(radii_target, dtype=np.float64)
        self.n_particles = int(len(self.radii_target))
        self.box_length = float(box_length)
        self.dt = float(dt)
        self.final_time = float(final_time)
        self.neighbour_search_freq = int(neighbour_search_freq)
        self.search_tolerance = float(search_tolerance)
        self.verlet_skin = float(verlet_skin)

        self.alpha_target = float(alpha_target)
        self.alpha_tol = float(alpha_tol)
        self.gen_stress = float(gen_stress_Pa)
        self.gen_stress_tol = float(gen_stress_tol_Pa)
        self.consol_stress = float(consol_stress_Pa)
        self.target_axial_strain = float(target_axial_strain)
        self.triaxial_v_command = float(triaxial_v_command)
        self.trial_index = int(trial_index)
        self.is_last_try = bool(is_last_try)
        self.mu_mat = float(mu_mat)
        self.mu_r_mat = float(mu_r_mat)
        self.young = float(young)
        self.poisson = float(poisson)
        self.restitution = float(restitution)
        self.friction_decay = float(friction_decay)
        self.servo_beta = float(servo_beta)
        self.n_step_servo = int(n_step_servo)
        self.d50 = float(d50)
        self.v_max = float(v_max)
        self.shear_servo_beta = float(shear_servo_beta)
        self.shear_servo_ni = float(shear_servo_ni)
        self.ref_box_length = float(ref_box_length)
        self.servo_i_max = float(servo_i_max)
        self.servo_p_min = float(servo_p_min_Pa)
        self.rho_grain = float(rho_grain)
        self.frictional_prep = bool(frictional_prep)
        self.allow_phase_b = bool(allow_phase_b)

        self.phase = "step3_relax"
        self.check_freq = 250
        self.last_p_mean = 1.0e9
        self.measured_stress_list: list[float] = []
        self.phase_b_cycles = 0
        self.step3_restore_state = None
        self.servo_start_state = None
        self.gen_status = None
        self.final_5kpa_alpha = None
        self.stop_run = False
        self.wall_t0 = float(wall_t0) if wall_t0 is not None else time.perf_counter()

        self.consol_peak_strain_rate = 0.0
        self.consol_peak_inertial_num = 0.0
        self.shear_peak_inertial_num = 0.0
        self.shear_s3_samples: list[float] = []
        self.Lx0 = self.Ly0 = self.Lz0 = None
        self.prev_L = (self.box_length, self.box_length, self.box_length)
        self.total_solid_volume = float(np.sum((4.0 / 3.0) * math.pi * (self.radii_target**3)))
        self.step2_positions: np.ndarray | None = None
        self.kern = _PeriodicSphereFastKernel()

    def RunExpansionAnd5kPa(self) -> None:
        half_L = 0.5 * self.box_length
        f_s = self.mu_mat if self.frictional_prep else 0.0
        f_r = self.mu_r_mat if self.frictional_prep else 0.0

        # Step 2: In-memory 5-stage radius expansion (0.6, 0.7, 0.8, 0.9 -> 100 steps; 1.0 -> 500 steps)
        for idx, scale in enumerate((0.6, 0.7, 0.8, 0.9, 1.0)):
            rad_scaled = np.ascontiguousarray(self.radii_target * scale, dtype=np.float64)
            n_exp_steps = 500 if scale >= 1.0 else 100
            if idx == 0:
                self.kern.InitializeParticles(
                    self.positions_init,
                    rad_scaled,
                    -half_L, -half_L, -half_L,
                    half_L, half_L, half_L,
                    dt=self.dt,
                    rho=self.rho_grain,
                    young=self.young,
                    poisson=self.poisson,
                    restitution=self.restitution,
                    mu_static=f_s,
                    mu_dynamic=f_s,
                    friction_decay=self.friction_decay,
                    mu_rolling=f_r,
                    n_step_search=5,
                    search_tol=self.search_tolerance,
                    verlet_skin=self.verlet_skin,
                )
            else:
                self.kern.ResetStageFromCurrentPositions(rad_scaled, 5, f_s, f_s, f_r)
            self.kern.ConfigureServo(servo_mode=self.SERVO_NONE, target_sx=0.0, target_sy=0.0, target_sz=0.0)
            self.kern.ConfigureStepHooks(phase_tag=self.PHASE_EXPANSION, purge_every=10)
            self.kern.AdvanceSteps(n_exp_steps, reset_contacts_on_last_step=False)

        self.step2_positions = self.kern.ExportPositions().copy()

        # Step 3 initialization (continuous in-memory reset matching Full100AStage.Initialize)
        self.kern.ResetStageFromCurrentPositions(
            self.radii_target, self.neighbour_search_freq, f_s, f_s, f_r
        )
        self.kern.ConfigureServo(
            servo_mode=self.SERVO_NONE,
            target_sx=self.gen_stress,
            target_sy=self.gen_stress,
            target_sz=self.gen_stress,
            beta=self.servo_beta,
            n_step_servo=self.n_step_servo,
            d50=self.d50,
            v_max=self.v_max,
            servo_i_max=self.servo_i_max,
            servo_p_min=self.servo_p_min,
            ref_box_length=self.ref_box_length,
            frictional_prep=self.frictional_prep,
            apply_affine=True,
            triaxial_v_command=self.triaxial_v_command,
            shear_servo_beta=self.shear_servo_beta,
            shear_servo_ni=self.shear_servo_ni,
            reset_integrators=True,
        )
        self.last_p_mean = 1.0e9
        self.kern.ConfigureStepHooks(
            phase_tag=self.PHASE_STEP3_RELAX,
            mu_restore=self.mu_mat,
            mu_r_restore=self.mu_r_mat,
            last_p_mean=self.last_p_mean,
            purge_every=0,
        )
        self.prev_L = (self.box_length, self.box_length, self.box_length)
        self.RunLoop()

    def _enable_aniso_servo(self, target_stress: float, reset_integrators: bool = False) -> None:
        self.kern.ConfigureServo(
            servo_mode=self.SERVO_ANISO_QS,
            target_sx=target_stress,
            target_sy=target_stress,
            target_sz=target_stress,
            beta=self.servo_beta,
            n_step_servo=self.n_step_servo,
            d50=self.d50,
            v_max=self.v_max,
            servo_i_max=self.servo_i_max,
            servo_p_min=self.servo_p_min,
            ref_box_length=self.ref_box_length,
            frictional_prep=self.frictional_prep,
            apply_affine=True,
            triaxial_v_command=self.triaxial_v_command,
            shear_servo_beta=self.shear_servo_beta,
            shear_servo_ni=self.shear_servo_ni,
            reset_integrators=reset_integrators,
        )

    def _save_snapshot(self, npz_path: Path, diag: dict, lx: float, ly: float, lz: float) -> None:
        snap = self.kern.ExportSnapshot()
        node_ids = np.arange(1, self.n_particles + 1, dtype=np.int64)
        np.savez_compressed(
            npz_path,
            node_ids=node_ids,
            positions=snap["positions"],
            radii=snap["radii"],
            contact_pairs=snap["contact_pairs"],
            contact_forces=snap["contact_forces"],
            box_min=np.asarray(diag["box_min"], dtype=float),
            box_max=np.asarray(diag["box_max"], dtype=float),
            box_size=np.array([lx, ly, lz], dtype=float),
            stress_tensor=np.asarray(diag["stress"], dtype=float),
        )

    def RunLoop(self) -> None:
        self.stop_run = False
        while not self.stop_run:
            self.kern.AdvanceSteps(self.check_freq, reset_contacts_on_last_step=True)
            diag = self.kern.ComputeDiagnostics()
            sim_time = float(diag["sim_time"])
            if sim_time > self.final_time:
                break

            bmin = diag["box_min"]
            bmax = diag["box_max"]
            lx = float(bmax[0] - bmin[0])
            ly = float(bmax[1] - bmin[1])
            lz = float(bmax[2] - bmin[2])
            alpha_now = float(self.total_solid_volume / (lx * ly * lz))
            st = diag["stress"]
            sxx, syy, szz = float(st[0][0]), float(st[1][1]), float(st[2][2])
            p_mean = float(diag["p_mean"])
            self.last_p_mean = p_mean
            mcn = float(diag["Z"])
            ke_norm = float(diag["ke_norm"])
            f_ub = float(diag["f_ub"])
            m_ub = float(diag["m_ub"])

            dt_win = self.check_freq * self.dt
            eps_dot_max = max(
                abs(lx - self.prev_L[0]) / max(self.prev_L[0], 1e-12),
                abs(ly - self.prev_L[1]) / max(self.prev_L[1], 1e-12),
                abs(lz - self.prev_L[2]) / max(self.prev_L[2], 1e-12),
            ) / max(dt_win, 1e-15)
            self.prev_L = (lx, ly, lz)
            i_num = eps_dot_max * self.d50 * math.sqrt(self.rho_grain / max(abs(p_mean), 1.0))

            # --- PHASE 3: Step 3 Stress Balance ---
            if self.phase == "step3_relax":
                with open("stress_tensor_0.txt", "a") as sf:
                    sf.write(
                        f"{sim_time:.9g} {p_mean:.4f} {alpha_now:.8f} {sxx:.4f} {syy:.4f} {szz:.4f} {mcn:.5f} {f_ub:.6g}\n"
                    )
                if (alpha_now - self.alpha_target) > self.alpha_tol and not self.is_last_try:
                    self.gen_status = "rejected_density_high_step3"
                    self.stop_run = True
                    return

                if p_mean < self.gen_stress:
                    if self.step3_restore_state is None:
                        self.step3_restore_state = {
                            "sim_time": sim_time,
                            "mean_stress": p_mean,
                            "alpha_cell": alpha_now,
                            "f_ub_cell": f_ub,
                        }
                    self.kern.SetFriction(self.mu_mat, self.mu_mat, self.mu_r_mat)
                    if f_ub <= 0.01 or p_mean < self.gen_stress_tol:
                        self.servo_start_state = {
                            "sim_time": sim_time,
                            "mean_stress": p_mean,
                            "alpha_cell": alpha_now,
                            "f_ub_cell": f_ub,
                        }
                        self.measured_stress_list.clear()
                        self.phase = "step4_servo"
                        self._enable_aniso_servo(self.gen_stress, reset_integrators=False)
                        self.kern.ConfigureStepHooks(
                            phase_tag=self.PHASE_STEP4_SERVO,
                            zero_friction_phase=False,
                            zero_friction_counter=0,
                            mu_restore=self.mu_mat,
                            mu_r_restore=self.mu_r_mat,
                        )
                        print(f"[Step 3 -> Step 4] p={p_mean:.1f} Pa alpha={alpha_now:.6f} f_ub={f_ub:.4g}", flush=True)
                    else:
                        self.kern.ConfigureStepHooks(
                            phase_tag=self.PHASE_STEP3_RELAX,
                            mu_restore=self.mu_mat,
                            mu_r_restore=self.mu_r_mat,
                            last_p_mean=self.last_p_mean,
                        )
                elif f_ub <= 0.01:
                    if m_ub <= 0.01:
                        if p_mean > self.gen_stress and not self.is_last_try:
                            self.gen_status = "rejected_stress_high_step3"
                            self.stop_run = True
                            return
                        self.kern.SetFriction(self.mu_mat, self.mu_mat, self.mu_r_mat)
                        self.measured_stress_list.clear()
                        self.phase = "step4_servo"
                        self._enable_aniso_servo(self.gen_stress, reset_integrators=False)
                        self.kern.ConfigureStepHooks(
                            phase_tag=self.PHASE_STEP4_SERVO,
                            zero_friction_phase=False,
                            zero_friction_counter=0,
                            mu_restore=self.mu_mat,
                            mu_r_restore=self.mu_r_mat,
                        )
                    else:
                        self.kern.ZeroVelocities()
                        self.kern.ConfigureStepHooks(
                            phase_tag=self.PHASE_STEP3_RELAX,
                            mu_restore=self.mu_mat,
                            mu_r_restore=self.mu_r_mat,
                            last_p_mean=self.last_p_mean,
                        )
                else:
                    self.kern.ZeroVelocities()
                    self.kern.ConfigureStepHooks(
                        phase_tag=self.PHASE_STEP3_RELAX,
                        mu_restore=self.mu_mat,
                        mu_r_restore=self.mu_r_mat,
                        last_p_mean=self.last_p_mean,
                    )
                continue

            # --- PHASE 4: Step 4 Two-Phase Affine Servo at 5 kPa ---
            if self.phase == "step4_servo":
                if diag["zero_friction_phase"]:
                    continue
                with open("stress_tensor_1.txt", "a") as sf:
                    sf.write(
                        f"{sim_time:.9g} {p_mean:.4f} {alpha_now:.8f} {sxx:.4f} {syy:.4f} {szz:.4f} {mcn:.5f} {f_ub:.6g}\n"
                    )
                self.measured_stress_list.append(p_mean)

                if len(self.measured_stress_list) >= 5:
                    mad = float(np.mean([abs(x - self.gen_stress) for x in self.measured_stress_list[-5:]]))
                    max_comp_err = max(
                        abs(sxx - self.gen_stress), abs(syy - self.gen_stress), abs(szz - self.gen_stress)
                    )
                    if (
                        mad <= self.gen_stress_tol
                        and max_comp_err <= self.gen_stress_tol
                        and abs(p_mean - self.gen_stress) <= self.gen_stress_tol
                    ):
                        if f_ub <= 0.01 and ke_norm <= 1e-6 and m_ub <= 0.01:
                            if (
                                self.allow_phase_b
                                and (self.alpha_target - alpha_now) > self.alpha_tol
                                and self.phase_b_cycles < 1000
                            ):
                                self.kern.SetFriction(0.0, 0.0, -1.0)
                                self.kern.ConfigureStepHooks(
                                    phase_tag=self.PHASE_STEP4_SERVO,
                                    zero_friction_phase=True,
                                    zero_friction_counter=0,
                                    mu_restore=self.mu_mat,
                                    mu_r_restore=self.mu_r_mat,
                                )
                                self.measured_stress_list.clear()
                                self.phase_b_cycles += 1
                            else:
                                if abs(alpha_now - self.alpha_target) <= self.alpha_tol:
                                    self.gen_status = "accepted"
                                elif (alpha_now - self.alpha_target) > self.alpha_tol:
                                    self.gen_status = "overshoot_equilibrated"
                                elif not self.allow_phase_b:
                                    self.gen_status = "frictional_floor_equilibrated"
                                else:
                                    self.gen_status = "cycle_cap_equilibrated"
                                self.final_5kpa_alpha = alpha_now
                                if self.step2_positions is not None:
                                    write_mdpa(self.trial_dir / "inletPGDEM.mdpa", self.step2_positions, self.radii_target)
                                self._save_snapshot(Path("accepted_state.npz"), diag, lx, ly, lz)
                                run_summary = {
                                    "status": self.gen_status,
                                    "prep_mode": "frictional_step2" if self.frictional_prep else "frictionless_step2",
                                    "trial_index": self.trial_index,
                                    "n_particles": self.n_particles,
                                    "n_contacts": int(diag["n_contacts"]),
                                    "alpha_cell": alpha_now,
                                    "target_alpha": self.alpha_target,
                                    "alpha_residual": alpha_now - self.alpha_target,
                                    "void_ratio": (1.0 - alpha_now) / alpha_now,
                                    "Dr_DEM_pct": 100.0 * (0.76 - (1.0 - alpha_now) / alpha_now) / 0.26,
                                    "box_size": [lx, ly, lz],
                                    "stress_tensor": [[float(st[i][j]) for j in range(3)] for i in range(3)],
                                    "mean_stress": p_mean,
                                    "f_ub_cell": f_ub,
                                    "m_ub_cell": m_ub,
                                    "normalized_kinetic_energy": ke_norm,
                                    "mcn_global": mcn,
                                    "phase_b_cycles": self.phase_b_cycles,
                                    "step3_restore_state": self.step3_restore_state,
                                    "servo_start_state": self.servo_start_state,
                                    "servo_i_max": self.servo_i_max,
                                    "servo_p_min_Pa": self.servo_p_min,
                                    "step4_peak_inertial_number": float(diag["step4_peak_inertial_num"]),
                                    "step4_qs_clamped_updates": int(diag["step4_qs_clamped"]),
                                    "sim_time_5kPa": sim_time,
                                    "wall_time_5kPa_sec": float(time.perf_counter() - self.wall_t0),
                                }
                                Path("run_summary.json").write_text(json.dumps(run_summary, indent=2) + "\n")
                                print(
                                    f"[5 kPa {self.gen_status.upper()}] trial={self.trial_index} alpha={alpha_now:.6f} "
                                    f"p={p_mean:.1f} Pa Z={mcn:.4f} k={self.phase_b_cycles} "
                                    f"wall={run_summary['wall_time_5kPa_sec']/60:.1f}m",
                                    flush=True,
                                )
                                self.stop_run = True
                continue

            # --- PHASE 5: In-Memory Isotropic Consolidation 5 -> 100 kPa ---
            if self.phase == "phase5_consol":
                self.consol_peak_strain_rate = max(self.consol_peak_strain_rate, eps_dot_max)
                self.consol_peak_inertial_num = max(self.consol_peak_inertial_num, i_num)
                with open("consolidation_trace.txt", "a") as cf:
                    cf.write(
                        f"{sim_time:.9g} {alpha_now:.8f} {p_mean:.2f} {sxx:.2f} {syy:.2f} {szz:.2f} "
                        f"{f_ub:.6g} {ke_norm:.6g} {mcn:.5f} {i_num:.6g}\n"
                    )
                max_err = max(
                    abs(sxx - self.consol_stress), abs(syy - self.consol_stress), abs(szz - self.consol_stress)
                )
                if max_err <= 500.0 and f_ub <= 0.01 and ke_norm <= 1e-6 and m_ub <= 0.01:
                    self.Lx0, self.Ly0, self.Lz0 = lx, ly, lz
                    e_c = (1.0 - alpha_now) / alpha_now
                    dr_c = 100.0 * (0.76 - e_c) / 0.26
                    consol_summary = {
                        "alpha_cell": alpha_now,
                        "void_ratio": e_c,
                        "Dr_DEM_pct": dr_c,
                        "mean_stress_Pa": p_mean,
                        "stress_tensor": [[float(st[i][j]) for j in range(3)] for i in range(3)],
                        "f_ub_cell": f_ub,
                        "m_ub_cell": m_ub,
                        "ke_norm": ke_norm,
                        "Z_cell": mcn,
                        "box_lengths_m": [lx, ly, lz],
                        "peak_strain_rate_s_inv": self.consol_peak_strain_rate,
                        "peak_inertial_number": self.consol_peak_inertial_num,
                        "vmax_clamped_polls": int(diag["consol_vmax_clamped"]),
                        "sim_time_s": sim_time,
                        "wall_time_sec": float(time.perf_counter() - self.wall_t0),
                    }
                    Path("consolidation_summary.json").write_text(json.dumps(consol_summary, indent=2) + "\n")
                    self._save_snapshot(Path("consolidated_state.npz"), diag, lx, ly, lz)
                    print(
                        f"[100 kPa CONSOLIDATED] alpha={alpha_now:.5f} e={e_c:.4f} Dr={dr_c:.2f}% "
                        f"p={p_mean:.1f} Pa Z={mcn:.4f} I_peak={self.consol_peak_inertial_num:.3e} -> starting drained shear",
                        flush=True,
                    )
                    self.phase = "phase6_shear"
                    self.kern.ConfigureServo(
                        servo_mode=self.SERVO_TRIAXIAL_PI,
                        target_sx=self.consol_stress,
                        target_sy=self.consol_stress,
                        target_sz=self.consol_stress,
                        beta=self.servo_beta,
                        n_step_servo=self.n_step_servo,
                        d50=self.d50,
                        v_max=self.v_max,
                        servo_i_max=self.servo_i_max,
                        servo_p_min=self.servo_p_min,
                        ref_box_length=self.ref_box_length,
                        frictional_prep=self.frictional_prep,
                        apply_affine=True,
                        triaxial_v_command=self.triaxial_v_command,
                        shear_servo_beta=self.shear_servo_beta,
                        shear_servo_ni=self.shear_servo_ni,
                        reset_integrators=True,
                    )
                    self.kern.ConfigureStepHooks(phase_tag=self.PHASE_SHEAR)
                    with open("triaxial_curve.txt", "w") as tf:
                        tf.write(
                            "# time eps_a_eng eps_a_log eps_v_eng eps_v_log q_Pa p_Pa sxx syy szz Lx Ly Lz Z_cell I_num\n"
                        )
                continue

            # --- PHASE 6: In-Memory Drained Periodic Triaxial Shear (0 -> 20.5%) ---
            if self.phase == "phase6_shear":
                self.shear_peak_inertial_num = max(self.shear_peak_inertial_num, i_num)
                eps_a_eng = (self.Ly0 - ly) / self.Ly0
                eps_a_log = -math.log(ly / self.Ly0)
                v0 = self.Lx0 * self.Ly0 * self.Lz0
                v_now = lx * ly * lz
                eps_v_eng = (v0 - v_now) / v0
                eps_v_log = -math.log(v_now / v0)
                s3_pa = 0.5 * (sxx + szz)
                q_pa = syy - s3_pa
                if eps_a_eng >= 0.001:
                    self.shear_s3_samples.append(s3_pa)
                with open("triaxial_curve.txt", "a") as tf:
                    tf.write(
                        f"{sim_time:.9g} {eps_a_eng:.8f} {eps_a_log:.8f} {eps_v_eng:.8f} {eps_v_log:.8f} "
                        f"{q_pa:.3f} {p_mean:.3f} {sxx:.3f} {syy:.3f} {szz:.3f} "
                        f"{lx:.8f} {ly:.8f} {lz:.8f} {mcn:.5f} {i_num:.6g}\n"
                    )
                if eps_a_eng >= self.target_axial_strain:
                    s3_arr = (
                        np.array(self.shear_s3_samples, dtype=float)
                        if self.shear_s3_samples
                        else np.array([s3_pa], dtype=float)
                    )
                    triax_summary = {
                        "terminal_eps_a_eng": eps_a_eng,
                        "terminal_eps_v_eng": eps_v_eng,
                        "terminal_q_Pa": q_pa,
                        "terminal_p_Pa": p_mean,
                        "terminal_s3_Pa": s3_pa,
                        "s3_mean_Pa": float(np.mean(s3_arr)),
                        "s3_min_Pa": float(np.min(s3_arr)),
                        "s3_max_Pa": float(np.max(s3_arr)),
                        "s3_max_abs_err_Pa": float(np.max(np.abs(s3_arr - self.consol_stress))),
                        "shear_servo_beta": self.shear_servo_beta,
                        "shear_servo_ni": self.shear_servo_ni,
                        "terminal_Z_cell": mcn,
                        "shear_peak_inertial_number": self.shear_peak_inertial_num,
                        "triaxial_v_command": self.triaxial_v_command,
                        "total_wall_time_sec": float(time.perf_counter() - self.wall_t0),
                    }
                    Path("triaxial_summary.json").write_text(json.dumps(triax_summary, indent=2) + "\n")
                    print(
                        f"[TRIAXIAL DONE] eps_a={100*eps_a_eng:.2f}% eps_v={100*eps_v_eng:.2f}% "
                        f"q={q_pa/1000:.1f} kPa s3_mean={triax_summary['s3_mean_Pa']/1000:.3f} kPa "
                        f"(max_err={triax_summary['s3_max_abs_err_Pa']:.1f} Pa) I_peak={self.shear_peak_inertial_num:.3e}",
                        flush=True,
                    )
                    self.stop_run = True

    def ContinueConsolidationAndShear(self) -> None:
        self.phase = "phase5_consol"
        self._enable_aniso_servo(self.consol_stress, reset_integrators=True)
        self.kern.ConfigureStepHooks(phase_tag=self.PHASE_CONSOL)
        print(
            f"[CONTINUING IN-MEMORY] trial={self.trial_index} alpha_5kPa={self.final_5kpa_alpha:.6f} -> 100 kPa consolidation & shear",
            flush=True,
        )
        self.RunLoop()

    def Finalize(self) -> None:
        self.step2_positions = None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--alpha-target", type=float, required=True)
    parser.add_argument("--mu", type=float, default=0.451)
    parser.add_argument("--mu-r", type=float, default=0.55)
    parser.add_argument("--triaxial-v-command", type=float, default=0.3655)
    parser.add_argument("--neighbour-search-freq", type=int, default=10)
    parser.add_argument("--search-tolerance", type=float, default=0.0)
    parser.add_argument("--deltas", type=str, default="0.00025,0.0005,0.001,0.0025,0.005,0.01")
    parser.add_argument("--box-length", type=float, default=0.005)
    parser.add_argument("--target-axial-strain", type=float, default=0.205)
    parser.add_argument("--shear-servo-beta", type=float, default=100.0)
    parser.add_argument("--shear-servo-ni", type=float, default=200.0)
    parser.add_argument("--servo-i-max", type=float, default=1.0e-3)
    parser.add_argument("--servo-p-min", type=float, default=1000.0)
    parser.add_argument("--rho", type=float, default=2650.0)
    parser.add_argument("--frictional-fallback-delta", type=float, default=0.00025)
    parser.add_argument("--no-frictional-fallback", action="store_true")
    parser.add_argument("--prior-pass1-summary", type=Path, default=None)
    parser.add_argument("--seed", type=int, default=None)
    parser.add_argument(
        "--use-fast-kernel",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Use SoA PeriodicSphereFastKernel + C++ periodic RSA (default: True when compiled).",
    )
    parser.add_argument(
        "--verlet-skin",
        type=float,
        default=2.0e-6,
        help="Exact Verlet skin in meters for PeriodicSphereFastKernel (0.0 disables skin).",
    )
    args = parser.parse_args()
    use_fast = bool(args.use_fast_kernel and _PeriodicSphereFastKernel is not None)

    Logger.GetDefaultOutput().SetSeverity(Logger.Severity.WARNING)
    args.work_dir = args.work_dir.resolve()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work_dir)
    rng = np.random.default_rng(args.seed)

    mat_json = {
        "materials": [{
            "material_name": "sand_100A",
            "material_id": 1,
            "Variables": {
                "PARTICLE_DENSITY": float(args.rho),
                "YOUNG_MODULUS": 5.0e9,
                "POISSON_RATIO": 0.2,
                "PARTICLE_SPHERICITY": 1.0,
                "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_D_Hertz_viscous_Coulomb",
                "DEM_CONTINUUM_CONSTITUTIVE_LAW_NAME": "DEMContinuumConstitutiveLaw",
            },
        }],
        "material_relations": [{
            "material_names_list": ["sand_100A", "sand_100A"],
            "material_ids_list": [1, 1],
            "Variables": {
                "STATIC_FRICTION": float(args.mu),
                "DYNAMIC_FRICTION": float(args.mu),
                "FRICTION_DECAY": 500.0,
                "COEFFICIENT_OF_RESTITUTION": 0.545,
                "ROLLING_FRICTION": float(args.mu_r),
                "ROLLING_FRICTION_WITH_WALLS": float(args.mu_r),
                "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_D_Hertz_viscous_Coulomb",
                "DEM_ROLLING_FRICTION_MODEL_NAME": "DEMRollingFrictionModelBounded",
            },
        }],
        "material_assignation_table": [["SpheresPart.DEMParts_Body", "sand_100A"]],
    }
    (args.work_dir / "MaterialsDEM.json").write_text(json.dumps(mat_json, indent=4) + "\n")

    proj_base = {
        "Dimension": 3,
        "PeriodicDomainOption": True,
        "BoundingBoxOption": True,
        "AutomaticBoundingBoxOption": False,
        "BoundingBoxEnlargementFactor": 1.0,
        "BoundingBoxStartTime": 0.0,
        "BoundingBoxStopTime": 1000.0,
        "BoundingBoxMaxX": 0.5 * float(args.box_length),
        "BoundingBoxMaxY": 0.5 * float(args.box_length),
        "BoundingBoxMaxZ": 0.5 * float(args.box_length),
        "BoundingBoxMinX": -0.5 * float(args.box_length),
        "BoundingBoxMinY": -0.5 * float(args.box_length),
        "BoundingBoxMinZ": -0.5 * float(args.box_length),
        "BoundingBoxMoveOption": False,
        "BoundingBoxMoveVelocity": [1.0, 1.0, 1.0],
        "BoundingBoxMoveOptionDetail": [1, 1, 1, 1, 1, 1],
        "BoundingBoxServoLoadingOption": False,
        "BoundingBoxServoLoadingSettings": {
            "BoundingBoxServoLoadingType": "anisotropic",
            "BoundingBoxServoLoadingStress": [5000.0, 5000.0, 5000.0],
            "BoundingBoxServoLoadingFactor": 20,
            "BoundingBoxServoLoadingFrequency": 10,
            "BoundingBoxServoLoadingVelocityMax": 1.0,
            "BoundingBoxServoInertialNumberMax": float(args.servo_i_max),
            "MeanParticleDiameterD50": 0.00018,
            "ParticleYoungsModulus": 5.0e9,
            "BoundingBoxServoLoadingApplyAffineToParticles": True,
            "TriaxialLoadingVelocity": float(args.triaxial_v_command),
        },
        "GravityX": 0.0,
        "GravityY": 0.0,
        "GravityZ": 0.0,
        "RotationOption": True,
        "CleanIndentationsOption": False,
        "EnergyCalculationOption": True,
        "ComputeStressTensorOption": False,
        "ShiftParticlesOption": False,
        "solver_settings": {
            "RemoveBallsInitiallyTouchingWalls": False,
            "strategy": "sphere_strategy",
            "material_import_settings": {"materials_filename": "MaterialsDEM.json"},
        },
        "VirtualMassCoefficient": 1.0,
        "RollingFrictionOption": True,
        "GlobalDamping": 0.0,
        "ContactMeshOption": True,
        "OutputFileType": "Ascii",
        "Multifile": "multiple_files",
        "ElementType": "SphericPartDEMElement3D",
        "TranslationalIntegrationScheme": "Symplectic_Euler",
        "RotationalIntegrationScheme": "Direct_Integration",
        "MaxTimeStep": 2e-8,
        "FinalTime": 2e-6,
        "NeighbourSearchFrequency": int(args.neighbour_search_freq),
        "SearchTolerance": float(args.search_tolerance),
        "GraphExportFreq": 5e-6,
        "VelTrapGraphExportFreq": 5e-6,
        "OutputTimeStep": 100.0,
        "PostBoundingBox": False,
        "PostLocalContactForce": False,
        "PostDisplacement": False,
        "PostRadius": False,
        "PostVelocity": False,
        "PostContactForces": False,
        "PostStressStrainOption": False,
        "problem_name": "inletPG",
        "post_vtk_option": False,
    }
    (args.work_dir / "ProjectParametersDEM.json").write_text(json.dumps(proj_base, indent=4) + "\n")

    deltas = [float(x) for x in args.deltas.split(",") if x.strip()]
    best_model = None
    best_stage = None
    best_trial_dir = None
    best_abs_err = float("inf")
    trial_history = []
    gen_wall_t0 = time.perf_counter()

    def run_single_trial(trial_idx: int, alpha_trial: float, is_last: bool, frictional_prep: bool, allow_phase_b: bool):
        mode_tag = "frictional_step2" if frictional_prep else "frictionless_step2"
        with open(args.work_dir / "generation_marker.txt", "a") as mf:
            mf.write(f"Trial {trial_idx} ({mode_tag}) - {alpha_trial:.6f}\n")
        print(
            f"=== 100A Sand (alpha*={args.alpha_target:.4f}) Trial {trial_idx} [{mode_tag}]: alpha_trial={alpha_trial:.6f} ===",
            flush=True,
        )
        trial_dir = args.work_dir / f"trial_{trial_idx:02d}"
        if trial_dir.exists():
            shutil.rmtree(trial_dir)
        trial_dir.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(args.work_dir / "MaterialsDEM.json", trial_dir / "MaterialsDEM.json")
        shutil.copyfile(args.work_dir / "ProjectParametersDEM.json", trial_dir / "ProjectParametersDEM.json")
        os.chdir(trial_dir)

        pos, rad_target = seed_100a_particles(
            alpha_trial,
            box_length=float(args.box_length),
            rng=rng,
            use_cpp_rsa=use_fast,
        )
        print(f"Seeded N={len(rad_target)} particles (fast_kernel={use_fast})", flush=True)

        if use_fast:
            stage = FastKernel100AStage(
                positions_init=pos,
                radii_target=rad_target,
                trial_dir=trial_dir,
                box_length=float(args.box_length),
                dt=2.0e-8,
                final_time=10.0,
                neighbour_search_freq=int(args.neighbour_search_freq),
                search_tolerance=float(args.search_tolerance),
                verlet_skin=float(args.verlet_skin),
                alpha_target=args.alpha_target,
                trial_index=trial_idx,
                is_last_try=is_last,
                mu_mat=args.mu,
                mu_r_mat=args.mu_r,
                triaxial_v_command=args.triaxial_v_command,
                target_axial_strain=args.target_axial_strain,
                shear_servo_beta=args.shear_servo_beta,
                shear_servo_ni=args.shear_servo_ni,
                servo_i_max=args.servo_i_max,
                servo_p_min_Pa=args.servo_p_min,
                rho_grain=args.rho,
                frictional_prep=frictional_prep,
                allow_phase_b=allow_phase_b,
                wall_t0=gen_wall_t0,
            )
            stage.RunExpansionAnd5kPa()
            return None, stage, trial_dir

        proj_exp = dict(proj_base)
        proj_exp["NeighbourSearchFrequency"] = 5
        for scale in (0.6, 0.7, 0.8, 0.9, 1.0):
            proj_exp["FinalTime"] = 1.0e-5 if scale >= 1.0 else 2.0e-6
            write_mdpa(trial_dir / "inletPGDEM.mdpa", pos, rad_target * scale)
            params = KratosMultiphysics.Parameters(json.dumps(proj_exp))
            exp_model = KratosMultiphysics.Model()
            exp_stage = ExpansionStage(
                exp_model,
                params,
                purge_every=10,
                frictional=frictional_prep,
                mu=args.mu,
                mu_r=args.mu_r,
            )
            exp_stage.Initialize()
            exp_stage.RunSolutionLoop()
            pos = exp_stage.ExportPositions()
            exp_stage.Finalize()

        write_mdpa(trial_dir / "inletPGDEM.mdpa", pos, rad_target)
        proj_run = dict(proj_base)
        proj_run["FinalTime"] = 10.0
        params = KratosMultiphysics.Parameters(json.dumps(proj_run))
        model = KratosMultiphysics.Model()
        stage = Full100AStage(
            model,
            params,
            alpha_target=args.alpha_target,
            trial_index=trial_idx,
            is_last_try=is_last,
            mu_mat=args.mu,
            mu_r_mat=args.mu_r,
            triaxial_v_command=args.triaxial_v_command,
            target_axial_strain=args.target_axial_strain,
            shear_servo_beta=args.shear_servo_beta,
            shear_servo_ni=args.shear_servo_ni,
            servo_i_max=args.servo_i_max,
            servo_p_min_Pa=args.servo_p_min,
            rho_grain=args.rho,
            frictional_prep=frictional_prep,
            allow_phase_b=allow_phase_b,
        )
        stage.wall_t0 = gen_wall_t0
        stage.Initialize()
        stage.RunSolutionLoop()
        return model, stage, trial_dir

    if args.prior_pass1_summary is not None and args.prior_pass1_summary.exists():
        p1 = json.loads(args.prior_pass1_summary.read_text())
        for rec in p1.get("trial_history", []):
            r_copy = dict(rec)
            r_copy.setdefault("prep_mode", "frictionless_step2")
            trial_history.append(r_copy)
        best_abs_err = abs(float(p1["alpha_cell"]) - args.alpha_target)
        pass1_overshot = (float(p1["alpha_cell"]) - args.alpha_target) > 0.001
    else:
        for trial_idx, delta in enumerate(deltas, 1):
            alpha_trial = args.alpha_target - delta
            is_last = trial_idx == len(deltas)
            model, stage, trial_dir = run_single_trial(
                trial_idx, alpha_trial, is_last, frictional_prep=False, allow_phase_b=True
            )
            trial_history.append({
                "trial_index": trial_idx,
                "prep_mode": "frictionless_step2",
                "alpha_trial": alpha_trial,
                "status": stage.gen_status,
                "alpha_5kPa": stage.final_5kpa_alpha,
            })
            if stage.gen_status == "accepted":
                if best_stage is not None:
                    best_stage.Finalize()
                best_model, best_stage, best_trial_dir = model, stage, trial_dir
                break
            elif stage.final_5kpa_alpha is not None:
                abs_err = abs(stage.final_5kpa_alpha - args.alpha_target)
                if abs_err < best_abs_err:
                    if best_stage is not None:
                        best_stage.Finalize()
                    best_model, best_stage, best_trial_dir = model, stage, trial_dir
                    best_abs_err = abs_err
                else:
                    stage.Finalize()
            else:
                stage.Finalize()
        pass1_overshot = (
            best_stage is not None
            and best_stage.gen_status != "accepted"
            and (best_stage.final_5kpa_alpha - args.alpha_target) > best_stage.alpha_tol
        )

    # Pass 2: Frictional-expansion Phase-A anchor when all frictionless trials overshoot alpha* + alpha_t
    if not args.no_frictional_fallback and (pass1_overshot or best_stage is None):
        f_idx = len(trial_history) + 1
        alpha_trial_f = args.alpha_target - float(args.frictional_fallback_delta)
        model_f, stage_f, trial_dir_f = run_single_trial(
            f_idx, alpha_trial_f, True, frictional_prep=True, allow_phase_b=False
        )
        trial_history.append({
            "trial_index": f_idx,
            "prep_mode": "frictional_step2",
            "alpha_trial": alpha_trial_f,
            "status": stage_f.gen_status,
            "alpha_5kPa": stage_f.final_5kpa_alpha,
        })
        if stage_f.gen_status == "accepted":
            if best_stage is not None:
                best_stage.Finalize()
            best_model, best_stage, best_trial_dir = model_f, stage_f, trial_dir_f
        elif stage_f.final_5kpa_alpha is not None:
            abs_err_f = abs(stage_f.final_5kpa_alpha - args.alpha_target)
            if abs_err_f < best_abs_err or best_stage is None:
                if best_stage is not None:
                    best_stage.Finalize()
                best_model, best_stage, best_trial_dir = model_f, stage_f, trial_dir_f
                best_abs_err = abs_err_f
            else:
                stage_f.Finalize()
        else:
            stage_f.Finalize()

    if best_stage is None:
        raise RuntimeError(f"All trials failed to equilibrate at 5 kPa: {trial_history}")

    # Promote winning trial's 5 kPa artifacts to work_dir and continue IN-MEMORY to 100 kPa + shear
    for fname in ("inletPGDEM.mdpa", "stress_tensor_0.txt", "stress_tensor_1.txt", "accepted_state.npz", "run_summary.json"):
        src_f = best_trial_dir / fname
        if src_f.exists():
            shutil.copyfile(src_f, args.work_dir / fname)

    rsum_path = args.work_dir / "run_summary.json"
    rsum = json.loads(rsum_path.read_text())
    if rsum["status"] != "accepted":
        rsum["status"] = "fallback"
        best_stage.gen_status = "fallback"
    rsum["trial_history"] = trial_history
    rsum["seed"] = args.seed
    rsum["wall_time_5kPa_total_sec"] = float(time.perf_counter() - gen_wall_t0)
    rsum_path.write_text(json.dumps(rsum, indent=2) + "\n")

    os.chdir(args.work_dir)
    best_stage.ContinueConsolidationAndShear()
    best_stage.Finalize()
    for tdir in args.work_dir.glob("trial_*"):
        shutil.rmtree(tdir, ignore_errors=True)

    sys.path.insert(0, "/Users/guillermocasasgonzalez/repos/DEMGen/src/utilities")
    import provenance_utils as pu
    prov = pu.collect_provenance(args.work_dir)
    (args.work_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")


if __name__ == "__main__":
    main()
