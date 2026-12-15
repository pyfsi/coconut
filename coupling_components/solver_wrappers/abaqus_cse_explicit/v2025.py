from coconut.coupling_components.solver_wrappers.abaqus_cse_explicit.abaqus_cse_explicit import SolverWrapperAbaqusCSEExplicit
from coconut import tools


def create(parameters):
    return SolverWrapperAbaqusCSEExplicit2025(parameters)


class SolverWrapperAbaqusCSEExplicit2025(SolverWrapperAbaqusCSEExplicit):
    version = '2025'

    def __init__(self, parameters):
        super().__init__(parameters)
        self.env = tools.get_solver_env(__name__, self.dir_csm)
        self.check_software()
