#/////////////////////////////////////////////////
__author__      = "Chengshun Shang (CIMNE)"
__copyright__   = "Copyright (C) 2023-present by Chengshun Shang"
__version__     = "0.0.1"
__maintainer__  = "Chengshun Shang"
__email__       = "cshang@cimne.upc.edu"
__status__      = "development"
__date__        = "June 07, 2025"
__license__     = "BSD 2-Clause License"
#/////////////////////////////////////////////////

import time
import sys
import shutil
import math
import numpy as np
import pathlib

import KratosMultiphysics
from KratosMultiphysics import *
from KratosMultiphysics.DEMApplication import *
from KratosMultiphysics.DEMApplication.DEM_analysis_stage import DEMAnalysisStage
from KratosMultiphysics import Logger

if os.path.exists("normalized_kinematic_energy.txt"):
    os.remove("normalized_kinematic_energy.txt")
if os.path.exists("inletPGDEM.mdpa"):
    os.remove("inletPGDEM.mdpa")
if os.path.exists("stress_tensor_0.txt"):
    os.remove("stress_tensor_0.txt")
if os.path.exists("inletPGDEM_post_1.mdpa"):
    os.remove("inletPGDEM_post_1.mdpa")
''' 
TODO: granular temperature should be made optional
if os.path.exists("granular_temperature_0.txt"):
    os.remove("granular_temperature_0.txt")
'''

def GetParticleDataFromMdpa(aim_mdpa_file_name):

    p_id = 1
    p_record_nodes = False
    p_record_elements = False
    p_record_radius = False
    p_pram_list = []

    if os.path.isfile(aim_mdpa_file_name):

        with open(aim_mdpa_file_name, 'r') as mdpa_data:

            for line in mdpa_data:

                p_pram_dict = {
                "id" : 0,
                "p_x" : 0.0,
                "p_y" : 0.0,
                "p_z" : 0.0,
                "radius" : 0.0,
                "p_v_x" : 0.0,
                "p_v_y" : 0.0,
                "p_v_z" : 0.0,
                "p_ele_id": 0,
                "p_group_id": 0
                }

                values = [str(s) for s in line.split()]

                if len(values) > 1:
                    if values[0] == 'Begin' and values[1] == 'Nodes':
                        p_record_nodes = True
                        continue
                    elif values[0] == 'End' and values[1] == 'Nodes':
                        p_record_nodes = False

                    if values[0] == 'Begin' and values[1] == 'Elements':
                        p_record_elements = True
                        continue
                    elif values[0] == 'End' and values[1] == 'Elements':
                        p_record_elements = False

                if len(values) > 2:
                    if values[0] == 'Begin' and values[2] == 'RADIUS':
                        p_record_radius = True
                        continue
                if len(values) > 1:
                    if values[0] == 'End' and values[1] == 'NodalData' and p_record_radius == True:
                        p_record_radius = False

                if p_record_nodes:
                    p_pram_dict["id"] = int(values[0])
                    p_pram_dict["p_x"] = float(values[1])
                    p_pram_dict["p_y"] = float(values[2])
                    p_pram_dict["p_z"] = float(values[3])

                if p_record_elements:
                    #only modify the values, not add new one
                    temp_p_pram_dict = next(old_p_pram_dict for old_p_pram_dict in p_pram_list if old_p_pram_dict['id'] == int(values[2]))
                    temp_p_pram_dict["p_ele_id"] = int(values[0])

                if p_record_radius:
                    #only modify the values, not add new one
                    temp_p_pram_dict = next(old_p_pram_dict for old_p_pram_dict in p_pram_list if old_p_pram_dict['id'] == int(values[0]))
                    temp_p_pram_dict["radius"] = float(values[2])

                if not (p_record_elements and p_record_radius):
                    if p_record_nodes:
                        p_pram_list.append(p_pram_dict)
                        p_id = p_id + 1

    p_pram_list = sorted(p_pram_list, key=lambda d: d['id'])

    return p_pram_list

class DEMAnalysisStageWithFlush(DEMAnalysisStage):

    def __init__(self, model, project_parameters, radius_multiplier, ini_p_pram_list, flush_frequency=10.0):
        super().__init__(model, project_parameters)
        self.flush_frequency = flush_frequency
        self.last_flush = time.time()
        self.parameters = parameters
        self.radius_multiplier = radius_multiplier
        self.normalized_kinematic_energy = 1e10
        self.ini_p_pram_list = ini_p_pram_list
        self.start_reset_velocity = False
        self.second_stage_flag = False
        self.is_in_inaccessibale_region2 = False
        self.is_start_servo_control = False

    def Initialize(self):
        super().Initialize()
        self.dt = self.spheres_model_part.ProcessInfo[DELTA_TIME]
        self.final_check_frequency  = int(self.parameters["GraphExportFreq"].GetDouble()/self.parameters["MaxTimeStep"].GetDouble())
        self.final_check_counter = 0
        self.final_check_counter_ini = 0
        self.measured_stress_list = []
        self.target_packing_density = 0.64
        self.tolerance_of_packing_density = 0.0001
        self.tolerance_of_unbalanced_force = 0.01
        self.tolerance_of_target_mean_stress = 100
        self.minimum_mean_confining_stress = 1000
        self.ZeroFrictionPhase = False
        self.zero_friction_phase_counter = 0
        self.convergence_data_count = 5
        self.phase_b_cycles = 0
        self.step3_restore_state = None
        self.servo_start_state = None
        self.servo_i_max = 1.0e-3
        if self.DEM_parameters["BoundingBoxServoLoadingSettings"].Has("BoundingBoxServoInertialNumberMax"):
            self.servo_i_max = self.DEM_parameters["BoundingBoxServoLoadingSettings"]["BoundingBoxServoInertialNumberMax"].GetDouble()
        self.wall_t0 = time.perf_counter()

    def CalculateBoundingBoxMoveVelocityAnisotropic(self, measured_global_stress):
        s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
        servo_stress = s_cfg["BoundingBoxServoLoadingStress"].GetVector()
        beta = s_cfg["BoundingBoxServoLoadingFactor"].GetDouble()
        n_servo = s_cfg["BoundingBoxServoLoadingFrequency"].GetInt()
        d50 = s_cfg["MeanParticleDiameterD50"].GetDouble()
        young = s_cfg["ParticleYoungsModulus"].GetDouble()
        v_max_cfg = s_cfg["BoundingBoxServoLoadingVelocityMax"].GetDouble()
        dt = self.spheres_model_part.ProcessInfo.GetValue(DELTA_TIME)
        rho = self.DEM_material_parameters["materials"][0]["Variables"]["PARTICLE_DENSITY"].GetDouble()

        box_L = (
            float(self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update),
            float(self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update),
            float(self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update),
        )
        p_meas = (
            float(measured_global_stress[0][0])
            + float(measured_global_stress[1][1])
            + float(measured_global_stress[2][2])
        ) / 3.0
        p_eff = max(p_meas, float(self.minimum_mean_confining_stress))
        eps_dot_qs = (self.servo_i_max / d50) * math.sqrt(p_eff / rho)
        coeff = beta * d50 / (dt * young)

        for i in range(3):
            v_cmd = (float(servo_stress[i]) - float(measured_global_stress[i][i])) * coeff
            v_qs = min(0.5 * n_servo * box_L[i] * eps_dot_qs, v_max_cfg)
            self.bounding_box_move_velocity[i] = float(np.clip(v_cmd, -v_qs, v_qs))

    def CalculateBoundingBoxMoveVelocityIsotropic(self, measured_global_stress):
        s_cfg = self.DEM_parameters["BoundingBoxServoLoadingSettings"]
        servo_stress = s_cfg["BoundingBoxServoLoadingStress"].GetVector()
        beta = s_cfg["BoundingBoxServoLoadingFactor"].GetDouble()
        n_servo = s_cfg["BoundingBoxServoLoadingFrequency"].GetInt()
        d50 = s_cfg["MeanParticleDiameterD50"].GetDouble()
        young = s_cfg["ParticleYoungsModulus"].GetDouble()
        v_max_cfg = s_cfg["BoundingBoxServoLoadingVelocityMax"].GetDouble()
        dt = self.spheres_model_part.ProcessInfo.GetValue(DELTA_TIME)
        rho = self.DEM_material_parameters["materials"][0]["Variables"]["PARTICLE_DENSITY"].GetDouble()

        box_L = (
            float(self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update),
            float(self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update),
            float(self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update),
        )
        p_target = (
            float(servo_stress[0])
            + float(servo_stress[1])
            + float(servo_stress[2])
        ) / 3.0
        p_meas = (
            float(measured_global_stress[0][0])
            + float(measured_global_stress[1][1])
            + float(measured_global_stress[2][2])
        ) / 3.0
        p_eff = max(p_meas, float(self.minimum_mean_confining_stress))
        eps_dot_qs = (self.servo_i_max / d50) * math.sqrt(p_eff / rho)
        coeff = beta * d50 / (dt * young)

        v_cmd = (p_target - p_meas) * coeff
        v_qs = min(min(0.5 * n_servo * L_i * eps_dot_qs, v_max_cfg) for L_i in box_L)
        v_clipped = float(np.clip(v_cmd, -v_qs, v_qs))
        for i in range(3):
            self.bounding_box_move_velocity[i] = v_clipped

    def ComputeTorqueUnbalancedRatio(self):
        n_nodes = self.spheres_model_part.NumberOfNodes()
        n_contacts = self.contact_model_part.NumberOfElements()
        if n_nodes == 0 or n_contacts == 0:
            return 0.0
        sum_m_over_r_sq = 0.0
        for node in self.spheres_model_part.Nodes:
            r = node.GetSolutionStepValue(RADIUS)
            if r > 0.0:
                m = node.GetSolutionStepValue(PARTICLE_MOMENT)
                sum_m_over_r_sq += (m[0]*m[0] + m[1]*m[1] + m[2]*m[2]) / (r * r)
        sum_fc_sq = 0.0
        for elem in self.contact_model_part.Elements:
            fc = elem.GetValue(GLOBAL_CONTACT_FORCE)
            sum_fc_sq += fc[0]*fc[0] + fc[1]*fc[1] + fc[2]*fc[2]
        mean_fc_sq = sum_fc_sq / float(n_contacts)
        if mean_fc_sq <= 0.0:
            return 0.0
        return math.sqrt((sum_m_over_r_sq / float(n_nodes)) / mean_fc_sq)

    def ExportAcceptedSnapshot(self, stress_tensor):
        serializer = KratosMultiphysics.FileSerializer("accepted_spheres", KratosMultiphysics.SerializerTraceType.SERIALIZER_NO_TRACE)
        serializer.Save("SpheresPart", self.spheres_model_part)

        n_nodes = self.spheres_model_part.NumberOfNodes()
        node_ids = np.empty(n_nodes, dtype=np.int64)
        positions = np.empty((n_nodes, 3), dtype=np.float64)
        radii = np.empty(n_nodes, dtype=np.float64)
        velocities = np.empty((n_nodes, 3), dtype=np.float64)
        angular_velocities = np.empty((n_nodes, 3), dtype=np.float64)
        particle_total_forces = np.empty((n_nodes, 3), dtype=np.float64)
        particle_moments = np.empty((n_nodes, 3), dtype=np.float64)
        id_to_idx = {}
        for idx, node in enumerate(self.spheres_model_part.Nodes):
            nid = int(node.Id)
            id_to_idx[nid] = idx
            node_ids[idx] = nid
            positions[idx, 0] = node.X
            positions[idx, 1] = node.Y
            positions[idx, 2] = node.Z
            radii[idx] = node.GetSolutionStepValue(RADIUS)
            v = node.GetSolutionStepValue(VELOCITY)
            velocities[idx, 0], velocities[idx, 1], velocities[idx, 2] = v[0], v[1], v[2]
            w = node.GetSolutionStepValue(ANGULAR_VELOCITY)
            angular_velocities[idx, 0], angular_velocities[idx, 1], angular_velocities[idx, 2] = w[0], w[1], w[2]
            tf = node.GetSolutionStepValue(TOTAL_FORCES)
            particle_total_forces[idx, 0], particle_total_forces[idx, 1], particle_total_forces[idx, 2] = tf[0], tf[1], tf[2]
            pm = node.GetSolutionStepValue(PARTICLE_MOMENT)
            particle_moments[idx, 0], particle_moments[idx, 1], particle_moments[idx, 2] = pm[0], pm[1], pm[2]

        n_contacts = self.contact_model_part.NumberOfElements()
        contact_pairs = np.empty((n_contacts, 2), dtype=np.int64)
        contact_forces = np.empty((n_contacts, 3), dtype=np.float64)
        for c_idx, elem in enumerate(self.contact_model_part.Elements):
            geom = elem.GetGeometry()
            contact_pairs[c_idx, 0] = id_to_idx[int(geom[0].Id)]
            contact_pairs[c_idx, 1] = id_to_idx[int(geom[1].Id)]
            fc = elem.GetValue(GLOBAL_CONTACT_FORCE)
            contact_forces[c_idx, 0], contact_forces[c_idx, 1], contact_forces[c_idx, 2] = fc[0], fc[1], fc[2]

        box_min = np.array([self.BoundingBoxMinX_update, self.BoundingBoxMinY_update, self.BoundingBoxMinZ_update], dtype=np.float64)
        box_max = np.array([self.BoundingBoxMaxX_update, self.BoundingBoxMaxY_update, self.BoundingBoxMaxZ_update], dtype=np.float64)
        np.savez_compressed(
            "accepted_state.npz",
            node_ids=node_ids,
            positions=positions,
            radii=radii,
            velocities=velocities,
            angular_velocities=angular_velocities,
            particle_total_forces=particle_total_forces,
            particle_moments=particle_moments,
            contact_pairs=contact_pairs,
            contact_forces=contact_forces,
            box_min=box_min,
            box_max=box_max,
            box_size=(box_max - box_min),
            stress_tensor=np.array(stress_tensor, dtype=np.float64),
        )

    def WriteRunSummary(self, status, stress_tensor, mean_stress, target_mean_stress, f_ub_cell, f_ub_sphere, m_ub_cell, mcn):
        import json as _json
        summary = {
            "status": status,
            "n_particles": int(self.spheres_model_part.NumberOfElements()),
            "n_contacts": int(self.contact_model_part.NumberOfElements()),
            "alpha_cell": float(self.final_packing_density),
            "target_alpha": float(self.target_packing_density),
            "alpha_residual": float(self.final_packing_density - self.target_packing_density),
            "box_min": [float(self.BoundingBoxMinX_update), float(self.BoundingBoxMinY_update), float(self.BoundingBoxMinZ_update)],
            "box_max": [float(self.BoundingBoxMaxX_update), float(self.BoundingBoxMaxY_update), float(self.BoundingBoxMaxZ_update)],
            "box_size": [
                float(self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update),
                float(self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update),
                float(self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update),
            ],
            "stress_tensor": [[float(stress_tensor[i][j]) for j in range(3)] for i in range(3)],
            "mean_stress": float(mean_stress),
            "target_mean_stress": float(target_mean_stress),
            "mean_stress_residual": float(mean_stress - target_mean_stress),
            "f_ub_cell": float(f_ub_cell),
            "f_ub_sphere": float(f_ub_sphere),
            "m_ub_cell": float(m_ub_cell),
            "normalized_kinetic_energy": float(self.normalized_kinematic_energy),
            "mcn_global": float(mcn),
            "phase_b_cycles": int(self.phase_b_cycles),
            "step3_restore_state": self.step3_restore_state,
            "servo_start_state": self.servo_start_state,
            "sim_time": float(self.time),
            "time_steps": int(self.spheres_model_part.ProcessInfo[TIME_STEPS]),
            "wall_time_sec": float(time.perf_counter() - self.wall_t0),
        }
        try:
            sys.path.insert(0, "/Users/guillermocasasgonzalez/repos/DEMGen/src/utilities")
            import provenance_utils as _prov
            prov = _prov.collect_provenance(pathlib.Path(os.getcwd()))
            summary["provenance"] = prov
            with open("provenance.json", "w") as _pf:
                _json.dump(prov, _pf, indent=2)
        except Exception as _exc:
            summary["provenance_error"] = str(_exc)
        with open("run_summary.json", "w") as _f:
            _json.dump(summary, _f, indent=2)

    def ReadMaterialsFile(self):
        adapted_to_current_os_relative_path = pathlib.Path(self.DEM_parameters["solver_settings"]["material_import_settings"]["materials_filename"].GetString())
        materials_file_abs_path = os.path.join(self.main_path, str(adapted_to_current_os_relative_path))
        with open(materials_file_abs_path, 'r') as materials_file:
            self.DEM_material_parameters = Parameters(materials_file.read())

        self.initial_friction_coefficient = self.DEM_material_parameters["material_relations"][0]["Variables"]["DYNAMIC_FRICTION"].GetDouble()
        self.initial_rolling_friction_coefficient = self.DEM_material_parameters["material_relations"][0]["Variables"]["ROLLING_FRICTION"].GetDouble()
        self.DEM_material_parameters["material_relations"][0]["Variables"]["STATIC_FRICTION"].SetDouble(0.0)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["DYNAMIC_FRICTION"].SetDouble(0.0)
        self.DEM_material_parameters["material_relations"][0]["Variables"]["ROLLING_FRICTION"].SetDouble(0.0)

    def SetResetStart(self):

        self.start_reset_velocity = True

    def SetAllParticleVelocityToZero(self):
        self.creator_destructor.ZeroAllParticleVelocities(self.spheres_model_part)

    #TODO: this should be moved to CPP, too expensive to calculate in python
    def GetGranularTemperature(self):
        vel_x = []
        vel_y = []
        vel_z = []
        volume = []
        total_volume = 0.0
        for node in self.spheres_model_part.Nodes:
            vol = 4/3*math.pi*node.GetSolutionStepValue(RADIUS)**3
            volume.append(vol)
            vel_x.append(vol*node.GetSolutionStepValue(VELOCITY_X))
            vel_y.append(vol*node.GetSolutionStepValue(VELOCITY_Y))
            vel_z.append(vol*node.GetSolutionStepValue(VELOCITY_Z))
            total_volume += vol
        mean_vel_x = sum(vel_x)/total_volume
        mean_vel_y = sum(vel_y)/total_volume
        mean_vel_z = sum(vel_z)/total_volume

        T_x = 0.0
        T_y = 0.0
        T_z = 0.0
        max_gran_temp = 0.0
        for V,u,v,w in zip(volume,vel_x,vel_y,vel_z):
            T_x += (u/V-mean_vel_x)**2
            T_y += (v/V-mean_vel_y)**2
            T_z += (w/V-mean_vel_z)**2
            T_p = 1/3*((u/V-mean_vel_x)**2 + (v/V-mean_vel_y)**2 + (w/V-mean_vel_z)**2)
            if T_p > max_gran_temp:
                max_gran_temp = T_p
        T_x /= len(vel_x)
        T_y /= len(vel_y)
        T_z /= len(vel_z)

        return (T_x+T_y+T_z)/3, max_gran_temp

    def InitializeSolutionStep(self):
        super().InitializeSolutionStep()

        if self.final_check_counter_ini == self.final_check_frequency:

            self.final_check_counter_ini = 0

            if self.DEM_parameters["ContactMeshOption"].GetBool():
                self.UpdateIsTimeToPrintInModelParts(True)

        self.final_check_counter_ini += 1

    def OutputSolutionStep(self):

        if not self.start_reset_velocity:
            super().OutputSolutionStep()

        if self.ZeroFrictionPhase and self.zero_friction_phase_counter == 100:
            self.zero_friction_phase_counter = 0
            for properties in self.spheres_model_part.Properties:
                for subproperties in properties.GetSubProperties():
                    subproperties[STATIC_FRICTION] = self.initial_friction_coefficient
                    subproperties[DYNAMIC_FRICTION] = self.initial_friction_coefficient
            self.ZeroFrictionPhase = False
        self.zero_friction_phase_counter += 1

        if self.final_check_counter == self.final_check_frequency:

            self.final_check_counter = 0

            self.UpdateFinalPackingVolume()
            self.MeasureTotalPackingDensityOfFinalPacking()

            L_X = self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update
            L_Y = self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update
            L_Z = self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update
            side_length = min(L_X, L_Y, L_Z)
            max_length = max(L_X, L_Y, L_Z)
            center_x = 0.0
            center_y = 0.0
            center_z = 0.0

            self.DEMEnergyCalculator.translational_kinematic_energy = self.DEMEnergyCalculator.SpheresEnergyUtil.CalculateTranslationalKinematicEnergy(self.spheres_model_part)
            self.DEMEnergyCalculator.rotational_kinematic_energy = self.DEMEnergyCalculator.SpheresEnergyUtil.CalculateRotationalKinematicEnergy(self.spheres_model_part)
            self.DEMEnergyCalculator.kinematic_energy = self.DEMEnergyCalculator.translational_kinematic_energy + self.DEMEnergyCalculator.rotational_kinematic_energy
            self.normalized_kinematic_energy = self.DEMEnergyCalculator.CalculateNormalizedKinematicEnergy()
            f_ub_sphere = self.MeasureSphereForGettingPackingProperties((side_length/2), center_x, center_y, center_z, 'unbalanced_force')
            f_ub_cell = self.MeasureSphereForGettingPackingProperties((10.0 * max_length), center_x, center_y, center_z, 'unbalanced_force')
            measured_unbalanced_force = f_ub_cell
            with open("normalized_kinematic_energy.txt", 'a') as file:
                file.write(str(self.time) + ' ' + str(self.normalized_kinematic_energy) + ' ' + str(f_ub_cell) + ' ' + str(f_ub_sphere) + '\n')

            stress_tensor = self.MeasureSphereForGettingGlobalStressTensor()
            mean_stress = (stress_tensor[0][0] + stress_tensor[1][1] + stress_tensor[2][2])/3

            mcn = self.MeasureGlobalMeanCoordinationNumber()

            if self.is_start_servo_control:
                with open("stress_tensor_1.txt", 'a') as file:
                    file.write(str(self.time) + ' ' + str(mean_stress) + ' ' + str(self.final_packing_density) + ' ' \
                                + str(stress_tensor[0][0]) + ' ' + str(stress_tensor[1][1]) + ' ' + str(stress_tensor[2][2]) + ' ' + str(mcn) +'\n')
            else:
                with open("stress_tensor_0.txt", 'a') as file:
                    file.write(str(self.time) + ' ' + str(mean_stress) + ' ' + str(self.final_packing_density) + ' ' \
                                + str(stress_tensor[0][0]) + ' ' + str(stress_tensor[1][1]) + ' ' + str(stress_tensor[2][2]) + ' ' + str(mcn) +'\n')

            self.measured_stress_list.append(mean_stress)

            raw_target = self.parameters["BoundingBoxServoLoadingSettings"]["BoundingBoxServoLoadingStress"].GetVector()
            target_normal_stress = [max(float(raw_target[i]), float(self.minimum_mean_confining_stress)) for i in range(3)]
            target_mean_stress = (target_normal_stress[0] + target_normal_stress[1] + target_normal_stress[2]) / 3.0

            if not self.is_start_servo_control:

                if self.start_reset_velocity:

                    if mean_stress < target_mean_stress:
                        if self.step3_restore_state is None:
                            self.step3_restore_state = {
                                "sim_time": float(self.time),
                                "mean_stress": float(mean_stress),
                                "alpha_cell": float(self.final_packing_density),
                                "f_ub_cell": float(f_ub_cell),
                                "f_ub_sphere": float(f_ub_sphere),
                            }
                        for properties in self.spheres_model_part.Properties:
                            for subproperties in properties.GetSubProperties():
                                subproperties[STATIC_FRICTION] = self.initial_friction_coefficient
                                subproperties[DYNAMIC_FRICTION] = self.initial_friction_coefficient
                                subproperties[ROLLING_FRICTION] = self.initial_rolling_friction_coefficient
                        if measured_unbalanced_force < self.tolerance_of_unbalanced_force or mean_stress < self.tolerance_of_target_mean_stress:
                            self.second_stage_flag = True
                            self.servo_start_state = {
                                "sim_time": float(self.time),
                                "mean_stress": float(mean_stress),
                                "alpha_cell": float(self.final_packing_density),
                                "f_ub_cell": float(f_ub_cell),
                                "f_ub_sphere": float(f_ub_sphere),
                                "branch": "final_trial_region_a_or_normal",
                            }
                            self.measured_stress_list.clear()
                            self.is_start_servo_control = True
                            self.bounding_box_servo_loading_option = True
                            self.parameters["BoundingBoxMoveOption"].SetBool(True)
                            self.parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                            self.DEM_parameters["BoundingBoxMoveOption"].SetBool(True)
                            self.DEM_parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                    elif measured_unbalanced_force < self.tolerance_of_unbalanced_force:
                        m_ub_cell = self.ComputeTorqueUnbalancedRatio()
                        if m_ub_cell < self.tolerance_of_unbalanced_force:
                            self.second_stage_flag = True
                            if mean_stress > target_mean_stress:
                                self.is_in_inaccessibale_region2 = True
                            self.servo_start_state = {
                                "sim_time": float(self.time),
                                "mean_stress": float(mean_stress),
                                "alpha_cell": float(self.final_packing_density),
                                "f_ub_cell": float(f_ub_cell),
                                "f_ub_sphere": float(f_ub_sphere),
                                "branch": "final_trial_region_b" if self.is_in_inaccessibale_region2 else "final_trial_equilibrated",
                            }
                            self.measured_stress_list.clear()
                            self.is_start_servo_control = True
                            self.bounding_box_servo_loading_option = True
                            self.parameters["BoundingBoxMoveOption"].SetBool(True)
                            self.parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                            self.DEM_parameters["BoundingBoxMoveOption"].SetBool(True)
                            self.DEM_parameters["BoundingBoxServoLoadingOption"].SetBool(True)
                            for properties in self.spheres_model_part.Properties:
                                for subproperties in properties.GetSubProperties():
                                    subproperties[STATIC_FRICTION] = self.initial_friction_coefficient
                                    subproperties[DYNAMIC_FRICTION] = self.initial_friction_coefficient
                                    subproperties[ROLLING_FRICTION] = self.initial_rolling_friction_coefficient
                        else:
                            self.SetAllParticleVelocityToZero()
                    else:
                        self.SetAllParticleVelocityToZero()
            elif not self.ZeroFrictionPhase: # Phase A servo control on final trial

                mad_threshold = self.tolerance_of_target_mean_stress
                if len(self.measured_stress_list) >= self.convergence_data_count:
                    mad = np.mean([abs(x - target_mean_stress) for x in self.measured_stress_list[-self.convergence_data_count:]])
                    max_comp_err = max(abs(stress_tensor[i][i] - target_normal_stress[i]) for i in range(3))
                    if mad <= mad_threshold and max_comp_err <= mad_threshold and abs(mean_stress - target_mean_stress) <= mad_threshold:
                        if measured_unbalanced_force < self.tolerance_of_unbalanced_force and self.normalized_kinematic_energy < 1e-6:
                            m_ub_cell = self.ComputeTorqueUnbalancedRatio()
                            if m_ub_cell < self.tolerance_of_unbalanced_force:
                                if not self.is_in_inaccessibale_region2 and (self.target_packing_density - self.final_packing_density) > self.tolerance_of_packing_density and self.phase_b_cycles < 2000:
                                    # Still below target density on final trial: pulse Phase B until accessible max or tolerance reached
                                    for properties in self.spheres_model_part.Properties:
                                        for subproperties in properties.GetSubProperties():
                                            subproperties[STATIC_FRICTION] = 0.0
                                            subproperties[DYNAMIC_FRICTION] = 0.0
                                    self.ZeroFrictionPhase = True
                                    self.zero_friction_phase_counter = 0
                                    self.measured_stress_list.clear()
                                    self.phase_b_cycles += 1
                                else:
                                    in_tol = abs(self.final_packing_density - self.target_packing_density) <= self.tolerance_of_packing_density
                                    status = "accepted" if in_tol else ("fallback_region_b" if self.is_in_inaccessibale_region2 else "fallback_region_a")
                                    self._GetSolver().PrepareElementsForPrinting()
                                    if self.DEM_parameters["ContactMeshOption"].GetBool():
                                        self._GetSolver().PrepareContactElementsForPrinting()
                                    self.WriteOutMdpaFileOfParticles("inletPGDEM.mdpa")
                                    self.ExportAcceptedSnapshot(stress_tensor)
                                    self.WriteRunSummary(status, stress_tensor, mean_stress, target_mean_stress, f_ub_cell, f_ub_sphere, m_ub_cell, mcn)
                                    with open("success.txt", 'w') as file:
                                        file.write(status + "\n")
                                    self.copy_files_and_run_show_results()
                                    exit(0)
        self.final_check_counter += 1

    def FinalizeSolutionStep(self):
        super().FinalizeSolutionStep()

        if self.parallel_type == "OpenMP":
            now = time.time()
            if now - self.last_flush > self.flush_frequency:
                sys.stdout.flush()
                self.last_flush = now

    def Finalize(self):
        #self.WriteOutMdpaFileOfParticles("inletPGDEM" + str(self.radius_multiplier) + ".mdpa")
        self.WriteOutMdpaFileOfParticles("inletPGDEM.mdpa")
        self.PrintResultsForGid(self.time)
        super().Finalize()

    def PassNormalizedKineticEnergy(self):

        return self.normalized_kinematic_energy

    def MeasureTotalPackingDensityOfFinalPacking(self):

        selected_element_volume = self.MeasureTotalSpheresVolume()

        self.final_packing_density = selected_element_volume / self.final_packing_volume

        print("Currently packing density is {}".format(self.final_packing_density))

    def UpdateFinalPackingVolume(self):

        self.final_packing_volume = (self.BoundingBoxMaxX_update - self.BoundingBoxMinX_update) * \
                                (self.BoundingBoxMaxY_update - self.BoundingBoxMinY_update) * \
                                (self.BoundingBoxMaxZ_update - self.BoundingBoxMinZ_update)

    def WriteOutMdpaFileOfParticles(self, output_file_name):

        if self.second_stage_flag:
            self.clear_old_and_create_new_show_packing_case_folder()
            aim_path_and_name = os.path.join(os.getcwd(), 'show_packing', output_file_name)
        else:
            aim_path_and_name = os.path.join(os.getcwd(), output_file_name)

        with open(aim_path_and_name,'w') as f:
            # write the particle information
            f.write("Begin ModelPartData \n //  VARIABLE_NAME value \n End ModelPartData \n \n Begin Properties 0 \n End Properties \n \n")
            f.write("Begin Nodes\n")
            for node in self.spheres_model_part.Nodes:
                f.write(str(node.Id) + ' ' + str(node.X) + ' ' + str(node.Y) + ' ' + str(node.Z) + '\n')
            f.write("End Nodes \n \n")

            f.write("Begin Elements SphericParticle3D// GUI group identifier: Body \n")
            for element in self.spheres_model_part.Elements:
                f.write(str(element.Id) + ' ' + ' 0 ' + str(element.GetNode(0).Id) + '\n')
            f.write("End Elements \n \n")

            f.write("Begin NodalData RADIUS // GUI group identifier: Body \n")
            for p_pram_dict in self.ini_p_pram_list:
                f.write(str(p_pram_dict["id"]) + ' ' + ' 0 ' + str(p_pram_dict["radius"] * self.radius_multiplier) + '\n')
            f.write("End NodalData \n \n")

            ''' only works for continuum DEM calculation
            f.write("Begin NodalData COHESIVE_GROUP // GUI group identifier: Body \n")
            for p_pram_dict in p_pram_list:
                f.write(str(p_pram_dict["id"]) + ' ' + ' 0 ' + " 1 " + '\n')
            f.write("End NodalData \n \n")

            f.write("Begin NodalData SKIN_SPHERE \n End NodalData \n \n")
            '''

            f.write("Begin SubModelPart DEMParts_Body // Group Body // Subtree DEMParts \n Begin SubModelPartNodes \n")
            for node in self.spheres_model_part.Nodes:
                f.write(str(node.Id) + '\n')
            f.write("End SubModelPartNodes \n Begin SubModelPartElements \n ")
            for element in self.spheres_model_part.Elements:
                f.write(str(element.Id) + '\n')
            f.write("End SubModelPartElements \n")
            f.write("Begin SubModelPartConditions \n End SubModelPartConditions \n End SubModelPart \n \n")

            f.close()

        print("Successfully write out GID DEM.mdpa file!")

    def clear_old_and_create_new_show_packing_case_folder(self):

        aim_path = os.path.join(os.getcwd(),'show_packing')

        if os.path.exists(aim_path):
            shutil.rmtree(aim_path, ignore_errors=True)
            os.makedirs(aim_path)
        else:
            os.makedirs(aim_path)

    def copy_seed_files_to_aim_folders(self):

        aim_path = os.path.join(os.getcwd(), 'show_packing')

        seed_file_name_list = ['MaterialsDEM.json', 'ProjectParametersDEM.json', 'inletPGDEM_FEM_boundary.mdpa', 'show_packing.py']
        for seed_file_name in seed_file_name_list:
            seed_file_path_and_name = os.path.join(os.getcwd(), seed_file_name)
            aim_file_path_and_name = os.path.join(aim_path, seed_file_name)

            if seed_file_name == 'ProjectParametersDEM.json':
                with open(seed_file_path_and_name, "r") as f_material:
                    with open(aim_file_path_and_name, "w") as f_material_w:
                        for line in f_material.readlines():
                            if "BoundingBoxMaxX" in line:
                                line = "    \"BoundingBoxMaxX\"                : " + str(self.BoundingBoxMaxX_update) + ', \n'
                            elif "\"BoundingBoxMaxY\"" in line:
                                line = "    \"BoundingBoxMaxY\"                : " + str(self.BoundingBoxMaxY_update) + ', \n'
                            elif "BoundingBoxMaxZ" in line:
                                line = "    \"BoundingBoxMaxZ\"                : " + str(self.BoundingBoxMaxZ_update) + ', \n'
                            elif "BoundingBoxMinX" in line:
                                line = "    \"BoundingBoxMinX\"                : " + str(self.BoundingBoxMinX_update) + ', \n'
                            elif "\"BoundingBoxMinY\"" in line:
                                line = "    \"BoundingBoxMinY\"                : " + str(self.BoundingBoxMinY_update) + ', \n'
                            elif "BoundingBoxMinZ" in line:
                                line = "    \"BoundingBoxMinZ\"                : " + str(self.BoundingBoxMinZ_update) + ', \n'
                            elif "FinalTime" in line:
                                line = "    \"FinalTime\"                      : " + str(self.dt * 2) + ', \n'
                            elif "\"GraphExportFreq\"" in line:
                                line = "    \"GraphExportFreq\"                : " + str(self.dt) + ', \n'
                            elif "VelTrapGraphExportFreq" in line:
                                line = "    \"VelTrapGraphExportFreq\"         : " + str(self.dt) + ', \n'
                            elif "OutputTimeStep" in line:
                                line = "    \"OutputTimeStep\"                 : " + str(self.dt) + ', \n'
                            f_material_w.write(line)
            else:
                if os.path.exists(seed_file_path_and_name):
                    shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)

    def copy_files_and_run_show_results(self):

        self.copy_seed_files_to_aim_folders()

        current_path = os.getcwd()
        aim_path = os.path.join(current_path,'show_packing')
        os.chdir(aim_path)
        if os.name == 'nt': # for windows
            os.system("python show_packing.py")
        else: # for linux
            os.system("python3 show_packing.py")
        os.chdir(current_path)

    def SetSecondStageFlag(self):

        self.second_stage_flag = True

if __name__ == "__main__":
    Logger.GetDefaultOutput().SetSeverity(Logger.Severity.INFO)
    radius_multiplier = 1.0
    NormalizedKineticEnergy = 1e8
    Initial_radius_scaling_factor = 0.5
    max_radius_multiplier = 1.0 / Initial_radius_scaling_factor
    radius_multiplier_delta = 0.2

    ratio = (max_radius_multiplier - radius_multiplier) / radius_multiplier_delta
    if not math.isclose(ratio, round(ratio), rel_tol=1e-9, abs_tol=1e-9):
        raise ValueError(f"max_radius_multiplier {max_radius_multiplier} is not an integer multiple of radius_multiplier_delta {radius_multiplier_delta}")

    shutil.copyfile('inletPGDEM_ini.mdpa', 'inletPGDEM.mdpa')

    ini_p_pram_list = GetParticleDataFromMdpa('inletPGDEM_ini.mdpa')

    while radius_multiplier < round(max_radius_multiplier + radius_multiplier_delta, 1):
        if os.path.exists('inletPG_Post_Files'):
            shutil.rmtree('inletPG_Post_Files', ignore_errors=True)
        with open("ProjectParametersDEM.json", 'r') as parameter_file:
            parameters = KratosMultiphysics.Parameters(parameter_file.read())

        global_model = KratosMultiphysics.Model()
        MyDemCase = DEMAnalysisStageWithFlush(global_model, parameters, radius_multiplier, ini_p_pram_list)
        MyDemCase.Initialize()
        MyDemCase.RunSolutionLoop()
        NormalizedKineticEnergy = MyDemCase.PassNormalizedKineticEnergy()
        MyDemCase.Finalize()
        print(' ')
        print("----------------------------Loop {} finished!".format(radius_multiplier))
        print(' ')
        radius_multiplier += radius_multiplier_delta
        radius_multiplier = round(radius_multiplier, 1)

    radius_multiplier = max_radius_multiplier

    if os.path.exists('inletPG_Post_Files'):
        shutil.rmtree('inletPG_Post_Files', ignore_errors=True)
    with open("ProjectParametersDEM.json", 'r') as parameter_file:
        parameters = KratosMultiphysics.Parameters(parameter_file.read())

    parameters["FinalTime"].SetDouble(10)
    global_model = KratosMultiphysics.Model()
    MyDemCase = DEMAnalysisStageWithFlush(global_model, parameters, radius_multiplier, ini_p_pram_list)
    MyDemCase.Initialize()
    MyDemCase.SetResetStart()
    MyDemCase.RunSolutionLoop()
    MyDemCase.Finalize()

