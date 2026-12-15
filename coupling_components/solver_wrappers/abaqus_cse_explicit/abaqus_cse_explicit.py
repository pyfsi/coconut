import os
import re
import shutil
import socket
import subprocess
import time
import warnings
import xml.etree.ElementTree as ElTr
from getpass import getuser
from os.path import join, dirname, abspath
from xml.dom import minidom
import numpy as np
import psutil
from scipy.spatial import cKDTree
from coconut import data_structure
from coconut import tools
from coconut.coupling_components.solver_wrappers.solver_wrapper import SolverWrapper


def create(parameters):
    return SolverWrapperAbaqusCSEExplicit(parameters)


class SolverWrapperAbaqusCSEExplicit(SolverWrapper):
    version = None  # Abaqus version, e.g. 2024, set in subclass
    check_coupling_convergence_possible = False  # can solver check convergence after 1 iteration?

    # define input and output variables
    accepted_in_var = ['traction']
    accepted_out_var = ['displacement']

    @tools.time_initialize
    def __init__(self, parameters):
        super().__init__(parameters)

        if self.version is None:
            raise NotImplementedError(
                'Base class method called, class variable version needs to be set in the derived class')

        # set parameters
        self.settings = parameters['settings']
        self.delta_t = self.settings['delta_t']
        self.timestep_start = self.settings['timestep_start']
        self.number_of_timesteps = self.settings['number_of_timesteps']
        self.end_time = self.number_of_timesteps * self.delta_t
        self.save_results = self.settings.get('save_results', 1)
        self.save_restart = self.settings['save_restart']
        self.input_file = self.settings['input_file']
        self.disable_modification_of_input_file = self.settings.get('disable_modification_of_input_file', False)
        self.cores = self.settings['cores']  # number of CPUs Abaqus has to use
        self.dimensions = self.settings['dimensions']
        self.surfaces = self.settings['surfaces']
        self.port = self.settings.get('port', self.get_free_port())
        self.dir_csm = os.path.realpath(self.settings['working_directory'])
        self.path_src = os.path.realpath(os.path.dirname(__file__))
        self.tmp_dir = os.environ.get('TMPDIR', '/tmp')
        self.tmp_dir_unique = os.path.join(self.tmp_dir, f'coconut_{getuser()}_{os.getpid()}_abaqus')
        if self.timestep_start > 0:
            self.restart_step = None
            self.restart_inc = None
            self.dir_vault = join(self.dir_csm, 'vault')
            if not os.path.exists(self.dir_vault):
                os.mkdir(self.dir_vault)
            self.vault_suffixes = ['abq', 'mdl', 'pac', 'stt', 'res', 'prt', 'sel', 'odb', 'dat', 'msg']

        # initialize coconut messages
        self.coco_messages = tools.CocoMessages(self.dir_csm)
        self.coco_messages.remove_all_messages()

        # initialize variables
        self.env = None
        self.timestep = self.timestep_start
        self.iteration = None
        self.model = None
        self.interface_input = None
        self.interface_output = None
        self.element_lengths = {}
        self.number_of_mps = len(self.surfaces)

        # setting for compilation of solver
        self.solver = 'AbaqusWrapper'  # name of executable
        self.solver_dir = join(self.path_src, self.solver)
        self.dir_abqw = join(self.dir_csm, self.solver)  # solver Abaqus wrapper directory
        self.compile_log = os.path.join(self.dir_abqw, 'make.log')

        # directories and processes
        self.dir_cse = join(self.dir_csm, 'CSE')  # CSE directory
        if not os.path.exists(self.dir_cse):
            os.mkdir(self.dir_cse)
        if not os.path.exists(self.dir_abqw):
            os.mkdir(self.dir_abqw)
        self.cse_process = None
        self.abaqus_process = None
        self.abaqus_wrapper_process = None

        # check if port is in use and choose other one is this is the case
        if self.is_port_in_use(self.port):
            tools.print_info(f'Port {self.port} is in use, choose another port '
                             f'or omit parameter to let the OS choose a free port', layout='warning')

        # print warning related to traction
        # tools.print_info(f'WARNING: The solver wrapper {self.__class__.__name__} (version 2025) lags one timestep in '
        #                  f'applying traction', layout='warning')

    @tools.time_initialize
    def initialize(self):
        super().initialize()

        # prepare abaqus_v6.env
        with open(join(self.path_src, 'abaqus_v6.env'), 'r') as infile:
            with open(join(self.dir_csm, 'abaqus_v6.env'), 'w') as outfile:
                for line in infile:
                    line = line.replace('|TMP_DIRECTORY_NAME|', self.tmp_dir_unique)
                    line = line.replace('|LICENSE_FILE_NAME|', join(dirname(abspath(__file__)), 'DSLicSrv.txt'))
                    if '|' in line:
                        raise ValueError(f'The following line in abaqus_v6.env still contains a \'|\' after '
                                         f'substitution: \n \t{line} \nA parameter was not substituted')
                    outfile.write(line)
        shutil.copy(join(self.dir_csm, 'abaqus_v6.env'), join(self.dir_cse, 'abaqus_v6.env'))

        # clean/create tmp directory
        shutil.rmtree(join('/tmp', self.tmp_dir_unique), ignore_errors=True)
        os.mkdir(join('/tmp', self.tmp_dir_unique))

        # verify provided surface names
        self.verify_surface_names()

        # create/adapt restart.log
        if self.timestep_start == 0:
            with open(join(self.dir_csm, 'restart.log'), 'w') as outfile:
                outfile.write('#step number, timestep start\n')
                outfile.write(f'1\t 0\n')
        else:
            restart_log = np.loadtxt(join(self.dir_csm, 'restart.log'), skiprows=1, ndmin=2, dtype=int)
            # check if we can restart from last files
            if self.timestep_start > restart_log[-1, 1]:
                # start timestep is within scope of last simulation
                self.restart_step = restart_log[-1, 0]
                self.restart_inc = self.timestep_start - restart_log[-1, 1]
                # copy previous job files to the vault
                for suffix in self.vault_suffixes:
                    from_file = join(self.dir_csm, f'Abaqus.{suffix}')
                    to_file = join(self.dir_vault, f'Abaqus_Step-{self.restart_step}.{suffix}')
                    shutil.copy(from_file, to_file)
                # update restart_log
                restart_log = np.append(restart_log, np.array([[self.restart_step + 1, self.timestep_start]]), axis=0)
            else:
                # restart from older files: find which one is the most recent to restart from
                index = np.where(restart_log[:, 1] < self.timestep_start)[0][-1]
                self.restart_step = restart_log[index, 0]
                self.restart_inc = self.timestep_start - restart_log[index, 1]
                # clean up vault: remove newer files (but not from the last index, as they don't exist in the vault yet)
                obsolete_steps = restart_log[index + 1:-1, 0]
                for step in obsolete_steps:
                    for suffix in self.vault_suffixes:
                        os.unlink(join(self.dir_vault, f'Abaqus_Step-{step}.{suffix}'))
                # update restart_log
                restart_log = np.append(restart_log[:index + 1],
                                        np.array([[self.restart_step + 1, self.timestep_start]]), axis=0)
            # write adapted restart log
            np.savetxt(join(self.dir_csm, 'restart.log'), restart_log, header='#step number, timestep start', fmt='%d')
            # check if restart_step and restart_inc are found
            if self.restart_step is None:
                raise ValueError(f'Abaqus step number to restart from not found')
            if self.restart_inc is None:
                raise ValueError(f'Abaqus increment number to restart from not found')

        # prepare input file for Abaqus
        template_input_file = join(self.dir_csm, self.input_file)
        abaqus_input_file = join(self.dir_csm, 'Abaqus.inp')
        if self.disable_modification_of_input_file:
            shutil.copy(template_input_file, abaqus_input_file)
        else:
            self.prepare_input_file(template_input_file, abaqus_input_file)

        # prepare CSE config xml file
        template_xml_file = join(self.path_src, 'CSE_config.xml')
        cse_config_xml_file = join(self.dir_cse, 'CSE_config.xml')
        self.prepare_xml(template_xml_file, cse_config_xml_file)

        # compile solver AbaqusWrapper if necessary
        self.compile_solver()

        # write input for solver AbaqusWrapper
        solver_input_file = join(self.dir_abqw, 'AbaqusWrapper_input.txt')
        with open(solver_input_file, 'w') as f:
            out = f'timestep_start {self.timestep_start}\ndt {self.delta_t}\ndimensions {self.dimensions}\nnumber_of_model_parts ' \
                  f'{len(self.settings["interface_output"])}\nport {self.port}\ndebug {int(self.debug)}\n'
            f.write(out)

        # define command for debug mode
        debug_cmd = f'export ABAQUS_MPF_DIAGNOSTIC_LEVEL=1023 && ' if self.debug else ''

        # launch CSE
        cse_log_file = join(self.dir_cse, 'CSE.log')
        launch_cmd = f'abaqus cse -config {cse_config_xml_file} -listenerPort {self.port} -timeout 86400 ' \
                     f'&> {cse_log_file}'
        cmd = debug_cmd + launch_cmd
        self.cse_process = subprocess.Popen(cmd, executable='/bin/bash', shell=True, cwd=self.dir_cse, env=self.env)

        # launch Abaqus
        abq_log_file = join(self.dir_csm, 'abaqus.log')
        if self.timestep_start == 0:
            launch_cmd = f'abaqus job=Abaqus input=Abaqus.inp -cseDirector localhost:{self.port} -timeout 86400 ' \
                         f'cpus={self.cores} double=both output_precision=full interactive &> {abq_log_file}'
        else:
            # copy previous job files from vault to working directory
            for suffix in self.vault_suffixes:
                from_file = join(self.dir_vault, f'Abaqus_Step-{self.restart_step}.{suffix}')
                to_file = join(self.dir_csm, f'Abaqus_Step-{self.restart_step}.{suffix}')
                shutil.copy(from_file, to_file)
            # run analysis (restart)
            launch_cmd = f'abaqus job=Abaqus oldjob=Abaqus_Step-{self.restart_step} input=Abaqus.inp -cseDirector ' \
                         f'localhost:{self.port} -timeout 86400 cpus={self.cores} double=both output_precision=full ' \
                         f'interactive  &> {abq_log_file}'
        cmd = debug_cmd + launch_cmd
        self.abaqus_process = subprocess.Popen(cmd, executable='/bin/bash', shell=True, cwd=self.dir_csm, env=self.env)
        self.check_license(abq_log_file, ['Abaqus'])

        # launch AbaqusWrapper
        abqw_log_file = join(self.dir_abqw, f'{self.solver}.log')
        cmd = f'abaqus {join(self.solver_dir, self.solver)} &> {abqw_log_file}'
        self.abaqus_wrapper_process = subprocess.Popen(cmd, executable='/bin/bash', shell=True, cwd=self.dir_abqw,
                                                       env=self.env)
        self.check_license(cse_log_file, ['Abaqus/Cosimulation'])

        # pass on process to coco_messages for polling
        self.coco_messages.set_process(self.abaqus_wrapper_process)

        # wait for solver AbaqusWrapper to write mesh data
        self.coco_messages.wait_message('export_mesh_data_ready')

        # create Model
        self.model = data_structure.Model()

        # create input ModelParts (nodes)
        for mp_id, mp_var in enumerate(self.settings['interface_input']):
            ids_coords = np.loadtxt(join(self.dir_csm, f'initial_node_coordinates_mp{mp_id}.txt'),
                                    skiprows=2)
            ids_coords = np.hstack((ids_coords, np.zeros((ids_coords.shape[0], 4 - ids_coords.shape[1]))))
            ids, x0, y0, z0 = ids_coords.T
            self.model.create_model_part(mp_var['model_part'], x0, y0, z0, np.round(ids).astype(int))
            self.element_lengths[mp_var['model_part']] = self.compute_element_lengths(mp_id, x0, y0, z0,
                                                                                      np.round(ids).astype(
                                                                                          int)).reshape(-1, 1)

        # create output ModelParts (nodes)
        for mp_id, mp_var in enumerate(self.settings['interface_output']):
            ids_coords = np.loadtxt(join(self.dir_csm, f'initial_node_coordinates_mp{mp_id}.txt'), skiprows=2)
            ids_coords = np.hstack((ids_coords, np.zeros((ids_coords.shape[0], 4 - ids_coords.shape[1]))))
            ids, x0, y0, z0 = ids_coords.T
            self.model.create_model_part(mp_var['model_part'], x0, y0, z0, np.round(ids).astype(int))

        # create Interfaces
        self.interface_input = data_structure.Interface(self.settings['interface_input'], self.model)
        self.interface_output = data_structure.Interface(self.settings['interface_output'], self.model)

    def initialize_solution_step(self):
        super().initialize_solution_step()

        self.iteration = 0
        self.timestep += 1

        self.coco_messages.send_message('next')
        self.coco_messages.wait_message('next_ready')

    @tools.time_solve_solution_step
    def solve_solution_step(self, interface_input):
        self.iteration += 1

        # store incoming loads
        self.interface_input = interface_input.copy()

        # write loads to a file read by AbaqusWrapper
        comps = {1: '', 2: 'x y', 3: 'x y z'}
        for mp_id, mp_var in enumerate(self.settings['interface_input']):
            mp_name = mp_var['model_part']
            for var in mp_var['variables']:
                file_name = join(self.dir_csm, f'{var}_mp{mp_id}.txt')
                cols = min(data_structure.variables_dimensions[var], self.dimensions)
                data = self.interface_input.get_variable_data(mp_name, var)[:, :cols]
                np.savetxt(file_name, data * self.element_lengths[mp_name], header=f'mp{mp_id} {mp_name} {var}: '
                                                                                   f'timestep {self.timestep}, iteration {self.iteration} '
                                                                                   f'#{self.model.get_model_part(mp_name).size}\n{comps[cols]}')

        # copy input data for debugging
        if self.debug:
            for mp_id, mp_var in enumerate(self.settings['interface_input']):
                self.copy_for_debugging(join(self.dir_csm, f'traction_mp{mp_id}.txt'))

        # let AbaqusWrapper run, wait for data
        self.coco_messages.send_message('continue')
        self.coco_messages.wait_message('continue_ready')

        # TODO: implement check to see if Abaqus converged after one iteration
        # if self.check_coupling_convergence:
        #     # check if Abaqus converged after 1 iteration
        #     self.coupling_convergence = self.coco_messages.check_message('solver_converged')
        #     if self.print_coupling_convergence and self.coupling_convergence:
        #         tools.print_info(f'{self.__class__.__name__} converged')

        # read data from AbaqusWrapper
        for mp_id, mp_var in enumerate(self.settings['interface_output']):
            for var in mp_var['variables']:
                file_name = join(self.dir_csm, f'{var}_mp{mp_id}.txt')
                data = np.loadtxt(file_name, skiprows=2)
                data = np.hstack((data, np.zeros((data.shape[0], 3 - data.shape[1]))))
                self.interface_output.set_variable_data(mp_var['model_part'], var, data)

        # copy output data for debugging
        if self.debug:
            for mp_id, mp_var in enumerate(self.settings['interface_output']):
                self.copy_for_debugging(join(self.dir_csm, f'displacement_mp{mp_id}.txt'))

        # return interface_output object
        return self.interface_output

    def finalize_solution_step(self):
        super().finalize_solution_step()

        self.coco_messages.send_message('end_step')
        self.coco_messages.wait_message('end_step_ready')

    @tools.time_save
    def output_solution_step(self):
        super().output_solution_step()

    def finalize(self):
        super().finalize()
        self.coco_messages.send_message('stop')
        self.coco_messages.wait_message('stop_ready')
        self.abaqus_wrapper_process.wait()
        self.cse_process.wait()
        self.abaqus_process.wait()

        # remove unnecessary files
        shutil.rmtree(self.tmp_dir_unique, ignore_errors=True)
        if self.timestep_start > 0:  # remove files from which restart happened (duplicates are in the vault)
            for suffix in self.vault_suffixes:
                os.unlink(join(self.dir_csm, f'Abaqus_Step-{self.restart_step}.{suffix}'))

    def check_software(self):
        # Abaqus version
        result = subprocess.run(['abaqus information=release'], shell=True, stdout=subprocess.PIPE, env=self.env)
        if self.version not in str(result.stdout):
            raise RuntimeError(f'Abaqus version {self.version} is required\nCheck if the solver load commands for'
                               f' the "machine_name" are correct in solver_modules.py')

        # compiler
        try:
            result = subprocess.run('g++ --version', shell=True, capture_output=True, env=self.env, check=True,
                                    text=True)
            version = re.search(r'g\+\+ \(.*?\) (\d+)\.', result.stdout).group(1)
            if version is None or int(version) < 8:
                warnings.warn(f'The g++ compiler version is\n{result.stdout}\nThis might be insufficient to compile '
                              f'{self.solver}\nCheck {self.compile_log}', category=UserWarning)
        except subprocess.CalledProcessError:
            raise RuntimeError('Intel compiler g++ must be available')

    @staticmethod
    def check_license(log_file, licenses):
        licenses_received = 0
        counter = 0
        lim = 10000
        already_printed_info = False
        while not os.path.exists(log_file) and counter < lim:
            counter += 1
            time.sleep(0.1)
        if counter == lim:
            raise RuntimeError(f'Timed out waiting for file: {log_file}')
        with open(log_file, 'r') as f:
            while licenses_received < len(licenses):
                line = f.readline()
                if not line:  # no new line, sleep for a short period to wait for new lines
                    time.sleep(0.1)
                    continue
                if 'license' not in line and 'queue' not in line:  # not yet in relevant part, read next line
                    continue
                if line == f'Abaqus License Manager checked out the following licenses:\n':
                    line = f.readline()
                    if not line.startswith(licenses[licenses_received]):
                        raise ValueError(f'Unexpected license: {line}')
                    licenses_received += 1
                    continue
                if not already_printed_info:
                    tools.print_info(f'Waiting for Abaqus license:', layout='info')
                    already_printed_info = True
                tools.print_info(f'\t{line.strip()}', layout='info')

    @staticmethod
    def is_port_in_use(port):
        for conn in psutil.net_connections(kind='inet'):
            if conn.laddr.port == port:
                return True
        return False

    @staticmethod
    def get_free_port():
        with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
            s.bind(('localhost', 0))  # Let the OS pick an available port
            return s.getsockname()[1]

    def verify_surface_names(self):
        if self.timestep_start > 0:
            subprocess.run(f'abaqus job=datacheck input=Yarn_hold datacheck double=both',
                           shell=True, cwd=self.dir_csm, env=self.env, check=True)
        else:
            subprocess.run(f'abaqus job=datacheck input={self.input_file.removesuffix(".inp")} datacheck double=both',
                           shell=True, cwd=self.dir_csm, env=self.env, check=True)
        datacheck_log_file = join(self.dir_csm, 'datacheck.log')
        self.check_license(datacheck_log_file, ['Abaqus'])

        data_file = join(self.dir_csm, 'datacheck.dat')

        # remove data file if exists
        if os.path.exists(data_file):
            os.remove(data_file)

        # wait for data file
        file_ready = False
        counter = 0
        lim = 10000
        check_lines = 20  # check last 20 lines
        while not file_ready and counter < lim:
            if os.path.exists(datacheck_log_file):
                with open(datacheck_log_file, 'r') as f:
                    lines = f.readlines()
                    file_ready = len(lines) > check_lines and 'Abaqus JOB datacheck COMPLETED' in ''.join(
                        lines[-check_lines:])
            counter += 1
            time.sleep(0.1)
        if counter == lim:
            raise RuntimeError(f'Timed out waiting for file: {datacheck_log_file}')

        # read in surfaces defined in data file
        defined_surfaces = set()
        with open(data_file, 'r') as f:
            for line in f:
                defined_surfaces.update(re.findall(r'\s*\*surface, type=ELEMENT, name=(\S+)', line))

        # check if surfaces in parameter file exist in data file
        for surface in self.surfaces:
            if surface not in defined_surfaces:
                raise ValueError(f'Surface {surface} is not defined in Abaqus\n'
                                 f'\tAvailable surfaces are:{" ,".join(defined_surfaces)}')

        # remove datacheck files
        if not self.debug:
            to_be_removed_suffix = ['.abq', '.com', '.dat', '.env', '.log', '.mdl', '.msg', '.odb', '.pac', '.prt',
                                    '.res', '.sel', '.sim', 'sta', '.stt']
            for suffix in to_be_removed_suffix:
                file_path = join(self.dir_csm, f'datacheck{suffix}')
                if os.path.exists(file_path):
                    os.remove(file_path)

    def compile_solver(self):
        # compile abaqus wrapper
        source_file = f'{self.solver}.cpp'
        make_cmd = f'abaqus make job={source_file} &> {self.compile_log}'
        try:
            subprocess.run(make_cmd, cwd=self.solver_dir, check=True, shell=True, env=self.env)
        except subprocess.CalledProcessError:
            raise RuntimeError(f'Compilation of {source_file} failed. Check {self.compile_log}')

    def prepare_xml(self, template_xml_file, xml_file):
        tree = ElTr.parse(template_xml_file)
        root = tree.getroot()

        def add_connector(parent_element, name, component_instance, region, in_out_put, variables):
            connector_elem = ElTr.SubElement(parent_element, 'connector', name=name)
            component_instance_elem = ElTr.SubElement(connector_elem, 'componentInstance')
            component_instance_elem.text = component_instance
            variables_elem = ElTr.SubElement(connector_elem, 'variables')
            in_out_put_elem = ElTr.SubElement(variables_elem, in_out_put)
            for var in variables:
                var_elem = ElTr.SubElement(in_out_put_elem, 'variable')
                var_elem.text = f'{var}.{region}'

        def add_connection_set(parent_element, name, connector_1, connector_2):
            connection_set_elem = ElTr.SubElement(parent_element, 'connectionSet', name=name, type='FIELD')
            connection_elem = ElTr.SubElement(connection_set_elem, 'connection', mapOn='NOMAP')
            for connector in (connector_1, connector_2):
                connector_elem = ElTr.SubElement(connection_elem, 'connector')
                connector_elem.text = connector

        def add_to_connection_groups(conn_group_elem, connection_sets):
            for conn_cat_elem in conn_group_elem:
                for connection_set in connection_sets:
                    connection_set_elem = ElTr.SubElement(conn_cat_elem, 'connectionSet')
                    connection_set_elem.text = connection_set

        def replace_parameters_in_xml_attributes(xml_root: ElTr.Element, tag: str, parameter: str, value):
            # replaces all parameters (e.g. |DT|) in elements with provided tag (e.g. constantDt)
            tag_instances = xml_root.findall(f'.//{tag}')
            for tag_instance in tag_instances:
                tag_instance.text = tag_instance.text.replace(parameter, str(value))

        load_vars = ['force']
        disp_vars = ['displacement']

        connectors_elem = root.find('.//connectors')
        connection_sets_elem = root.find('.//connectionSets')
        connection_groups_elem = root.find('.//connectionGroups')

        # clear elements
        connectors_elem.clear()
        connection_sets_elem.clear()
        for conn_cat_elem in connection_groups_elem:
            while len(conn_cat_elem) > 0:
                conn_cat_elem.remove(conn_cat_elem[0])

        # add elements
        for mp_id in range(self.number_of_mps):
            add_connector(connectors_elem, f'FromAbaqusWrapper{mp_id}', 'AbaqusWrapper', f'wrapperMesh{mp_id}',
                          'output', load_vars)
            add_connector(connectors_elem, f'ToAbaqusWrapper{mp_id}', 'AbaqusWrapper', f'wrapperMesh{mp_id}', 'input',
                          disp_vars)
            add_connector(connectors_elem, f'FromAbaqus{mp_id}', 'Abaqus', self.surfaces[mp_id], 'output', disp_vars)
            add_connector(connectors_elem, f'ToAbaqus{mp_id}', 'Abaqus', self.surfaces[mp_id], 'input', load_vars)
            add_connection_set(connection_sets_elem, f'FromAbaqusWrapperToAbaqus{mp_id}', f'FromAbaqusWrapper{mp_id}',
                               f'ToAbaqus{mp_id}')
            add_connection_set(connection_sets_elem, f'FromAbaqusToAbaqusWrapper{mp_id}', f'FromAbaqus{mp_id}',
                               f'ToAbaqusWrapper{mp_id}')
            add_to_connection_groups(connection_groups_elem,
                                     (f'FromAbaqusWrapperToAbaqus{mp_id}', f'FromAbaqusToAbaqusWrapper{mp_id}'))

        # replace parameters
        replace_parameters_in_xml_attributes(root, 'constantDt', '|DT|', self.delta_t)
        replace_parameters_in_xml_attributes(root, 'duration', '|DURATION|', self.end_time)

        # pretty print with indentation
        parsed_xml = minidom.parseString(ElTr.tostring(root, xml_declaration=True, encoding='UTF-8'))
        pretty_xml = parsed_xml.toprettyxml(indent=4 * ' ')
        pretty_xml = '\n'.join(line for line in pretty_xml.split('\n') if line.strip())  # remove empty lines
        with open(xml_file, 'w') as f:
            f.write(pretty_xml)

    def prepare_input_file(self, template_input_file, input_file):
        # write cosimulation settings after step analysis definition
        export_lines = "\n".join([f'{surface}, U' for surface in self.surfaces])
        import_lines = "\n".join([f'{surface}, CF' for surface in self.surfaces])
        cosimulation_settings = f'**\n' \
                                f'** CO-SIMULATION SETTINGS\n' \
                                f'**\n' \
                                f'*CO-SIMULATION, NAME=COCONUT, PROGRAM=MULTIPHYSICS\n' \
                                f'*CO-SIMULATION REGION, TYPE=SURFACE, EXPORT\n' \
                                f'{export_lines}\n' \
                                f'*CO-SIMULATION REGION, TYPE=SURFACE, IMPORT\n' \
                                f'{import_lines}\n' \
                                f'**\n'

        # create new modified input file
        with open(template_input_file, 'r') as in_file:
            with open(input_file, 'w') as out_file:
                in_step = False
                analysis_seen = False
                cosimulation_settings_found = False
                time_step_size_seen = False
                output_found = False
                restart_found = False
                bool_restart = False
                if self.timestep_start > 0:  # write restart-file
                    out_file.write('*HEADING \n')
                    out_file.write(f'*RESTART, READ, STEP={self.restart_step}, INC={self.restart_inc}, END STEP \n')
                for line in in_file:
                    if '** --' in line:
                        bool_restart = True
                    elif line.upper().startswith('*STEP'):
                        step_info = [info.strip() for info in line.split(',')]
                        # remove "number of increments", if set
                        step_info = [p for p in step_info if 'INC' not in p.upper()]
                        # at restart: make new step name
                        if self.timestep_start > 0:
                            step_info = [p for p in step_info if 'NAME=' not in p.upper()]
                            step_info.append(f'NAME=Step-{self.restart_step + 1}')
                        # set number of increments
                        step_info.append(f'INC={self.number_of_timesteps}')
                        line = ', '.join(step_info) + '\n'
                        in_step = True
                    elif in_step and line[0] == '*' and line[1] != '*' and not analysis_seen:
                        if not (line.upper().startswith('*DYNAMIC') or line.upper().startswith('*STATIC')):
                            warnings.warn(f'Expected *DYNAMIC or *STATIC instead of\n\t{line}\nCheck resulting input '
                                          f'file {input_file} to see if insertions were done correctly',
                                          category=UserWarning)
                        elif not 'DIRECT' in line.upper():
                            line = line.rstrip() + ',DIRECT\n'
                        analysis_seen = True
                    elif in_step and analysis_seen and not line.startswith('*') and not time_step_size_seen:
                        # on data line for time increment
                        incr_info = [inc.strip() for inc in line.split(',')]
                        if not np.isclose(float(incr_info[0]), self.delta_t, atol=0):
                            warnings.warn(f'Suggested time increment {float(incr_info[0])} in input file not used '
                                          f'because increment is set by CSE: delta_t = {self.delta_t} ',
                                          category=UserWarning)
                            incr_info[0] = str(self.delta_t)
                        incr_info[1] = str(self.end_time)
                        line = ', '.join(incr_info) + '\n'
                        time_step_size_seen = True
                    elif in_step and line.upper().startswith('*CO-SIMULATION'):
                        cosimulation_settings_found = True
                    elif in_step and line.upper().startswith('*OUTPUT'):
                        line_parts = line.strip().split(',')
                        parameters = ['FREQUENCY', 'NUMBER INTERVAL', 'TIME INTERVAL', 'TIME POINTS']
                        # remove all parameters referring to when to store
                        line_parts = [p for p in line_parts if not any(param in p.upper() for param in parameters)]
                        line_parts.append(f'FREQUENCY={self.save_results}')
                        line = ', '.join(line_parts) + '\n'
                        output_found = True
                    elif in_step and line.upper().startswith('*RESTART'):
                        line_parts = line.strip().split(',')
                        if 'WRITE' in line_parts[1].upper():  # not a restart write command, so don't change
                            parameters = ['FREQUENCY', 'NUMBER INTERVAL', 'OVERLAY']
                            # remove all parameters referring to when to store
                            line_parts = [p for p in line_parts if not any(param in p.upper() for param in parameters)]
                            line_parts.append(f'FREQUENCY={abs(self.save_restart)}')
                            if self.save_restart < 0:
                                line_parts.append('OVERLAY')
                            line = ', '.join(line_parts) + '\n'
                            restart_found = True
                    elif line.upper().startswith('*END STEP'):
                        if cosimulation_settings_found:
                            tools.print_info('Co-simulation settings already defined in the Abaqus input file, '
                                             'make sure this definition is correct.\nRemove these settings to let '
                                             'CoCoNuT write the Co-simulation settings', layout='info')
                        else:
                            out_file.write(cosimulation_settings)
                        if not output_found:
                            out_file.write(f'*OUTPUT, FIELD, VARIABLE=PRESELECT, FREQUENCY={self.save_results}\n**\n')
                        if not restart_found:
                            out_file.write(f'*RESTART, WRITE, FREQUENCY={abs(self.save_restart)}')
                            if self.save_restart < 0:
                                out_file.write(', OVERLAY')
                            out_file.write('\n**\n')
                    if (self.timestep_start == 0) or bool_restart:
                        out_file.write(line)

    def copy_for_debugging(self, path):
        new_path = f'{path[:-len(".txt")]}_ts{self.timestep}_it{self.iteration}.txt'
        shutil.copy2(path, new_path)

    def compute_element_lengths(self, mp_id, x, y, z, ids):
        # file_name = join(self.dir_csm, f'connectivity_mp{mp_id}.txt')
        # data = np.loadtxt(file_name, skiprows=2, dtype=int)
        data = self.reconstruct_connectivity(mp_id, x, y, z, ids)

        # lookup dict for node labels
        id_to_index = {node_id: idx for idx, node_id in enumerate(ids)}

        # create all node pairs: they are neighbours (in both directions)
        left_nodes = data[:, :-1].ravel()
        right_nodes = data[:, 1:].ravel()
        pairs = np.column_stack((left_nodes, right_nodes))
        all_pairs = np.vstack((pairs, pairs[:, ::-1]))

        coords = np.column_stack((x, y, z))

        # map node IDs to indices
        idx_nodes = np.array([id_to_index[n] for n in all_pairs[:, 0]])
        idx_neighbours = np.array([id_to_index[n] for n in all_pairs[:, 1]])

        # compute distances in node pairs
        dists = np.linalg.norm(coords[idx_neighbours] - coords[idx_nodes], axis=1)

        # add element lengths as half the node-pair distance
        element_lengths = np.zeros(ids.shape)
        np.add.at(element_lengths, idx_nodes, dists / 2.0)

        return element_lengths

    def reconstruct_connectivity(self, mp_id, x, y, z, ids):
        coords = np.column_stack((x, y, z))

        # Build KD-tree
        tree = cKDTree(coords)

        # Retrieve self + 2 nearest neighbours
        dists, nn = tree.query(coords, k=3)

        n_nodes = len(ids)

        # graph[node] = connected neighbours
        graph = {i: set() for i in range(n_nodes)}

        for i in range(n_nodes):
            n1 = nn[i, 1]
            n2 = nn[i, 2]
            v1 = coords[n1] - coords[i]
            v2 = coords[n2] - coords[i]
            if np.dot(v1, v2) < 0.0:
                neighbours = (n1, n2)
            else:
                neighbours = (n1,)

            for j in neighbours:
                graph[i].add(j)
                graph[j].add(i)

        ends = [i for i, neigh in graph.items() if len(neigh) == 1]
        if len(ends) != 2:
            raise RuntimeError(f"Expected 2 end nodes, found {len(ends)}")

        ordering = [ends[0]]
        prev = None
        current = ends[0]
        while True:
            candidates = graph[current]
            if prev is not None:
                candidates = candidates - {prev}
            if not candidates:
                break
            nxt = candidates.pop()
            ordering.append(nxt)
            prev = current
            current = nxt

        connectivity = []
        for i in range(0, len(ordering) - 2, 2):
            connectivity.append([
                ids[ordering[i]],
                ids[ordering[i + 1]],
                ids[ordering[i + 2]]
            ])

        connectivity = np.asarray(connectivity, dtype=int)

        file_name = join(self.dir_csm, f"connectivity_mp{mp_id}.txt")
        with open(file_name, "w") as f:
            f.write(f"# connectivity_mp{mp_id}: reconstructed #{len(connectivity)}\n")
            f.write("#  x y z\n")
            np.savetxt(f, connectivity, fmt="%d")

        return connectivity
