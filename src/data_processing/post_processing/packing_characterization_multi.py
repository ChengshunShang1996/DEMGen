#/////////////////////////////////////////////////
__author__      = "Chengshun Shang (CIMNE)"
__copyright__   = "Copyright (C) 2023-present by Chengshun Shang"
__version__     = "0.0.1"
__maintainer__  = "Chengshun Shang"
__email__       = "cshang@cimne.upc.edu"
__status__      = "development"
__date__        = "June 21, 2024"
__license__     = "BSD 2-Clause License"
#/////////////////////////////////////////////////

import os
import subprocess
import shutil
from data_processing.post_processing.packing_characterization import PackingCharacterization

class PackingCharacterizationMulti(PackingCharacterization):

    def __init__(self) -> None:

        pass

    def CreateInitialCases(self):

        packing_num = self.parameters["packing_num"]
        packing_cnt = 1
        while packing_cnt <= packing_num:
            cases_folder_name = "case_" + str(packing_cnt)
            self.clear_old_cases_folder(cases_folder_name)
            self.copy_seed_files_to_aim_folders(cases_folder_name)
            packing_cnt += 1

    def RunDEM(self):

        packing_num = self.parameters["packing_num"]
        packing_cnt = 1
        current_path = os.getcwd()
        cases_folder_name = 'packing_characterization'
        while packing_cnt <= packing_num:
            aim_folder_name = "case_" + str(packing_cnt)
            aim_path = os.path.join(current_path, "generated_cases", aim_folder_name, cases_folder_name)
            os.chdir(aim_path)
            if os.name == 'nt': # for windows
                subprocess.run(['python', 'packing_characterization_run.py'], check=True)
            else: # for linux
                subprocess.run(['python3', 'packing_characterization_run.py'], check=True)
            packing_cnt += 1

    def clear_old_cases_folder(self, cases_folder_name):

        aim_folder_name = 'packing_characterization'

        if self.parameters["generator_type"] =="constructive":
            cases_folder_path = aim_folder_name
        elif self.parameters["generator_type"] =="dynamic":    
            cases_folder_path = os.path.join(os.getcwd(), 'generated_cases', cases_folder_name, aim_folder_name)

        if os.path.exists(cases_folder_path):
            shutil.rmtree(cases_folder_path, ignore_errors=True)
            os.makedirs(cases_folder_path)
        else:
            os.makedirs(cases_folder_path)
    
    def copy_seed_files_to_aim_folders(self, cases_folder_name):

        aim_folder_name = 'packing_characterization'
        
        if self.parameters["generator_type"] =="constructive":
            aim_path = aim_folder_name
        elif self.parameters["generator_type"] =="dynamic":    
            aim_path = os.path.join(os.getcwd(), 'generated_cases', cases_folder_name, aim_folder_name)

        seed_file_name_list = ['MaterialsDEM.json', 'inletPGDEM_FEM_boundary.mdpa']
        for seed_file_name in seed_file_name_list:
            local_override = os.path.join(os.getcwd(), seed_file_name)
            seed_file_path_and_name = local_override if os.path.exists(local_override) else os.path.join(self.ini_path, 'src', 'utilities','rem_seed_files', seed_file_name)
            aim_file_path_and_name = os.path.join(aim_path, seed_file_name)
            if os.path.exists(seed_file_path_and_name):
                shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)

        seed_file_path_and_name = os.path.join(self.ini_path, 'src', 'data_processing', 'post_processing', 'packing_characterization_run.py')
        aim_file_path_and_name = os.path.join(aim_path, 'packing_characterization_run.py')
        shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)

        if self.parameters["generator_type"] =="constructive":
            seed_file_path_and_name = os.path.join(os.getcwd(), 'show_packing', 'inletPGDEM.mdpa')
            aim_file_path_and_name = os.path.join(aim_path, 'inletPGDEM.mdpa')
            shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)

            seed_file_path_and_name = os.path.join(os.getcwd(), 'show_packing', 'ProjectParametersDEM.json')
            aim_file_path_and_name = os.path.join(aim_path, 'ProjectParametersDEM.json')
            with open(seed_file_path_and_name, "r") as f_material:
                with open(aim_file_path_and_name, "w") as f_material_w:
                    for line in f_material.readlines():
                        if "FinalTime" in line:
                            line = "    \"FinalTime\"                      : " + str(self.dt * 2) + ', \n'
                        elif "\"GraphExportFreq\"" in line:
                            line = "    \"GraphExportFreq\"                : " + str(self.dt) + ', \n'
                        elif "VelTrapGraphExportFreq" in line:
                            line = "    \"VelTrapGraphExportFreq\"         : " + str(self.dt) + ', \n'
                        elif "OutputTimeStep" in line:
                            line = "    \"OutputTimeStep\"                 : " + str(self.dt) + ', \n'
                        elif "NeighbourSearchFrequency" in line:
                            line = "    \"NeighbourSearchFrequency\"       : " + str(1) + ', \n'
                        elif "RadiusExpansionOption" in line:
                            line = "    \"RadiusExpansionOption\"          : " + "false" + ', \n'
                        elif "RadiusExpansionRateChangeOption" in line:
                            line = "    \"RadiusExpansionRateChangeOption\": " + "false" + ', \n'
                        f_material_w.write(line)

        elif self.parameters["generator_type"] =="dynamic":
            seed_file_path_and_name = os.path.join(os.getcwd(), 'generated_cases', cases_folder_name, 'show_packing', 'inletPGDEM.mdpa')
            aim_file_path_and_name = os.path.join(aim_path, 'inletPGDEM.mdpa')
            shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)

            seed_file_path_and_name = os.path.join(os.getcwd(), 'generated_cases', cases_folder_name, 'show_packing', 'ProjectParametersDEM.json')
            aim_file_path_and_name = os.path.join(aim_path, 'ProjectParametersDEM.json')
            with open(seed_file_path_and_name, "r") as f_material:
                with open(aim_file_path_and_name, "w") as f_material_w:
                    for line in f_material.readlines():
                        if "FinalTime" in line:
                            line = "    \"FinalTime\"                      : " + str(self.dt * 2) + ', \n'
                        elif "\"GraphExportFreq\"" in line:
                            line = "    \"GraphExportFreq\"                : " + str(self.dt) + ', \n'
                        elif "VelTrapGraphExportFreq" in line:
                            line = "    \"VelTrapGraphExportFreq\"         : " + str(self.dt) + ', \n'
                        elif "OutputTimeStep" in line:
                            line = "    \"OutputTimeStep\"                 : " + str(self.dt) + ', \n'
                        elif "NeighbourSearchFrequency" in line:
                            line = "    \"NeighbourSearchFrequency\"       : " + str(1) + ', \n'
                        elif "RadiusExpansionOption" in line:
                            line = "    \"RadiusExpansionOption\"          : " + "false" + ', \n'
                        elif "RadiusExpansionRateChangeOption" in line:
                            line = "    \"RadiusExpansionRateChangeOption\": " + "false" + ', \n'
                        f_material_w.write(line)

        seed_file_path_and_name = os.path.join(os.getcwd(), 'ParametersDEMGen.json')
        aim_file_path_and_name = os.path.join(aim_path, 'ParametersDEMGen.json')
        shutil.copyfile(seed_file_path_and_name, aim_file_path_and_name)