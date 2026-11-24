#!/usr/bin/env python3
"""Fixed-volume frictionless mono-sized sphere relaxation for Appendix B (Fig. 14).

Generates a random mono-sized sphere assembly (d = 0.1 mm) at a prescribed target solid fraction
alpha_target in a periodic cubic cell via 5-step frictionless radius expansion (S_r = 0.5) followed
by velocity-purged fixed-volume equilibration until whole-cell f_ub <= 0.01 & KE_norm <= 1e-6
(or max_sim_time for unjammed states below RCP). Saves run_summary.json and provenance.json.
"""

import argparse
import json
import math
import os
import random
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


class MonoStage(DEMAnalysisStage):
    def __init__(self, model, params, radii_target, scale_factor, relax_mode=False, max_relax_time=0.004):
        super().__init__(model, params)
        self.radii_target = radii_target
        self.scale_factor = scale_factor
        self.relax_mode = relax_mode
        self.max_relax_time = max_relax_time
        self.check_freq = int(round(params["GraphExportFreq"].GetDouble() / params["MaxTimeStep"].GetDouble()))
        self.check_counter = 0
        self.equilibrated = False
        self.last_mean_stress = 0.0
        self.last_f_ub = 1e9
        self.last_ke_norm = 1e9
        self.last_mcn = 0.0

    def Initialize(self):
        super().Initialize()
        for idx, node in enumerate(self.spheres_model_part.Nodes):
            node.SetSolutionStepValue(RADIUS, float(self.radii_target[idx] * self.scale_factor))
        self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)

    def OutputSolutionStep(self):
        if not self.relax_mode:
            return
        self.check_counter += 1
        if self.check_counter < self.check_freq:
            return
        self.check_counter = 0

        L = self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update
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
        ke_norm = self.DEMEnergyCalculator.CalculateNormalizedKinematicEnergy()
        f_ub = self.MeasureSphereForGettingPackingProperties(10.0 * L, 0.0, 0.0, 0.0, "unbalanced_force")
        st = self.MeasureSphereForGettingGlobalStressTensor()
        p_mean = (st[0][0] + st[1][1] + st[2][2]) / 3.0
        mcn = self.MeasureGlobalMeanCoordinationNumber()

        self.last_mean_stress = float(p_mean)
        self.last_f_ub = float(f_ub)
        self.last_ke_norm = float(ke_norm)
        self.last_mcn = float(mcn)

        with open("relax_trace.txt", "a") as tf:
            tf.write(f"{self.time:.9g} {p_mean:.9g} {f_ub:.9g} {ke_norm:.9g} {mcn:.6f}\n")

        if (f_ub <= 0.01 and ke_norm <= 1e-6) or (mcn < 1e-6 and self.time >= 0.0005):
            self.equilibrated = True
            self.end_time = self.time
        elif self.time >= self.max_relax_time:
            self.end_time = self.time
        else:
            self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)

    def RunSolutionLoop(self):
        while self.KeepAdvancingSolutionLoop():
            self.time = self._GetSolver().AdvanceInTime(self.time)
            self.InitializeSolutionStep()
            self._GetSolver().Predict()
            self._GetSolver().SolveSolutionStep()
            self.FinalizeSolutionStep()
            self.OutputSolutionStep()
            if self.equilibrated or (self.relax_mode and self.time >= self.max_relax_time):
                break

    def ExportPositions(self) -> np.ndarray:
        return np.array([[n.X, n.Y, n.Z] for n in self.spheres_model_part.Nodes], dtype=float)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--alpha", type=float, required=True)
    parser.add_argument("--diameter", type=float, default=0.0001)
    parser.add_argument("--box-length", type=float, default=0.0015)
    parser.add_argument("--dt", type=float, default=1e-8)
    parser.add_argument("--max-relax-time", type=float, default=0.004)
    args = parser.parse_args()

    Logger.GetDefaultOutput().SetSeverity(Logger.Severity.WARNING)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    os.chdir(args.work_dir)
    t0 = time.perf_counter()

    r_target = 0.5 * args.diameter
    v_sphere = (4.0 / 3.0) * math.pi * (r_target**3)
    v_box = args.box_length**3
    n_particles = int(round(args.alpha * v_box / v_sphere))
    actual_alpha = n_particles * v_sphere / v_box
    actual_e = (1.0 - actual_alpha) / actual_alpha

    # Unseeded OS entropy for independent realizations
    rng = np.random.default_rng()
    half_L = 0.5 * args.box_length
    pos = rng.uniform(-half_L, half_L, size=(n_particles, 3))
    rad_target = np.full(n_particles, r_target, dtype=float)

    # Frictionless HM+D MaterialsDEM.json (E=2 GPa, nu=0.3, rho=2605, e_res=0.545, mu=mu_r=0)
    mat_json = {
        "materials": [{
            "material_name": "mat_mono",
            "material_id": 1,
            "Variables": {
                "PARTICLE_DENSITY": 2605.0,
                "YOUNG_MODULUS": 2.0e9,
                "POISSON_RATIO": 0.3,
                "PARTICLE_SPHERICITY": 1.0,
                "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_D_Hertz_viscous_Coulomb",
                "DEM_CONTINUUM_CONSTITUTIVE_LAW_NAME": "DEMContinuumConstitutiveLaw",
            },
        }],
        "material_relations": [{
            "material_names_list": ["mat_mono", "mat_mono"],
            "material_ids_list": [1, 1],
            "Variables": {
                "STATIC_FRICTION": 0.0,
                "DYNAMIC_FRICTION": 0.0,
                "FRICTION_DECAY": 500.0,
                "COEFFICIENT_OF_RESTITUTION": 0.545,
                "ROLLING_FRICTION": 0.0,
                "ROLLING_FRICTION_WITH_WALLS": 0.0,
                "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME": "DEM_D_Hertz_viscous_Coulomb",
                "DEM_ROLLING_FRICTION_MODEL_NAME": "DEMRollingFrictionModelBounded",
            },
        }],
        "material_assignation_table": [["SpheresPart.DEMParts_Body", "mat_mono"]],
    }
    (args.work_dir / "MaterialsDEM.json").write_text(json.dumps(mat_json, indent=4) + "\n")

    proj_json = {
        "Dimension": 3,
        "PeriodicDomainOption": True,
        "BoundingBoxOption": True,
        "AutomaticBoundingBoxOption": False,
        "BoundingBoxEnlargementFactor": 1.0,
        "BoundingBoxStartTime": 0.0,
        "BoundingBoxStopTime": 1000.0,
        "BoundingBoxMaxX": half_L,
        "BoundingBoxMaxY": half_L,
        "BoundingBoxMaxZ": half_L,
        "BoundingBoxMinX": -half_L,
        "BoundingBoxMinY": -half_L,
        "BoundingBoxMinZ": -half_L,
        "BoundingBoxMoveOption": False,
        "BoundingBoxMoveVelocity": [0.0, 0.0, 0.0],
        "BoundingBoxMoveOptionDetail": [1, 1, 1, 1, 1, 1],
        "BoundingBoxServoLoadingOption": False,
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
        "RollingFrictionOption": False,
        "GlobalDamping": 0.0,
        "ContactMeshOption": True,
        "OutputFileType": "Ascii",
        "Multifile": "multiple_files",
        "ElementType": "SphericPartDEMElement3D",
        "TranslationalIntegrationScheme": "Symplectic_Euler",
        "RotationalIntegrationScheme": "Direct_Integration",
        "MaxTimeStep": args.dt,
        "FinalTime": 100.0 * args.dt,
        "NeighbourSearchFrequency": 20,
        "SearchTolerance": 0.0,
        "GraphExportFreq": 250.0 * args.dt,
        "VelTrapGraphExportFreq": 250.0 * args.dt,
        "OutputTimeStep": 100.0,
        "PostBoundingBox": False,
        "PostLocalContactForce": False,
        "PostDisplacement": False,
        "PostRadius": False,
        "PostVelocity": False,
        "PostContactForces": False,
        "PostStressStrainOption": False,
        "problem_name": "monoPG",
        "post_vtk_option": False,
    }
    (args.work_dir / "ProjectParametersDEM.json").write_text(json.dumps(proj_json, indent=4) + "\n")

    # Step 2: 5-step frictionless radius expansion (S_r = 0.5 -> scale 0.5, 0.6, 0.7, 0.8, 0.9, 1.0)
    for scale in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        write_mdpa(args.work_dir / "monoPGDEM.mdpa", pos, rad_target * scale)
        params = KratosMultiphysics.Parameters(json.dumps(proj_json))
        model = KratosMultiphysics.Model()
        stage = MonoStage(model, params, rad_target, scale, relax_mode=False)
        stage.Initialize()
        stage.RunSolutionLoop()
        pos = stage.ExportPositions()
        stage.Finalize()

    # Step 3: Velocity-purged fixed-volume equilibration
    write_mdpa(args.work_dir / "monoPGDEM.mdpa", pos, rad_target)
    proj_relax = dict(proj_json)
    proj_relax["FinalTime"] = args.max_relax_time
    params = KratosMultiphysics.Parameters(json.dumps(proj_relax))
    model = KratosMultiphysics.Model()
    stage = MonoStage(model, params, rad_target, 1.0, relax_mode=True, max_relax_time=args.max_relax_time)
    stage.Initialize()
    stage.RunSolutionLoop()
    stage.Finalize()

    # Provenance & summary
    sys.path.insert(0, "/Users/guillermocasasgonzalez/repos/DEMGen/src/utilities")
    import provenance_utils as pu
    prov = pu.collect_provenance(args.work_dir)
    (args.work_dir / "provenance.json").write_text(json.dumps(prov, indent=2) + "\n")

    summary = {
        "status": "equilibrated" if stage.equilibrated else "max_time_unjammed",
        "alpha_target": float(args.alpha),
        "alpha_actual": float(actual_alpha),
        "void_ratio": float(actual_e),
        "N_particles": int(n_particles),
        "box_length_m": float(args.box_length),
        "mean_stress_Pa": float(stage.last_mean_stress),
        "mean_stress_MPa": float(stage.last_mean_stress / 1e6),
        "f_ub_cell": float(stage.last_f_ub),
        "ke_norm": float(stage.last_ke_norm),
        "Z_cell": float(stage.last_mcn),
        "sim_time_s": float(stage.time),
        "wall_time_sec": float(time.perf_counter() - t0),
    }
    (args.work_dir / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"[mono alpha={args.alpha:.2f} e={actual_e:.3f}] status={summary['status']} "
        f"p={summary['mean_stress_Pa']:.4e} Pa Z={summary['Z_cell']:.3f} wall={summary['wall_time_sec']:.1f}s",
        flush=True,
    )


if __name__ == "__main__":
    main()
