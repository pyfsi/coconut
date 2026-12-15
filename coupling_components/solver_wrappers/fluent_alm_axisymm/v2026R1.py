from coconut.coupling_components.solver_wrappers.fluent_alm_axisymm.fluent_alm_axisymm import SolverWrapperFluentALMAxisymm
from coconut import tools


def create(parameters):
    return SolverWrapperFluentALM2026R1(parameters)


class SolverWrapperFluentALM2026R1(SolverWrapperFluentALMAxisymm):
    version = '2026R1'
    version_bis = '26.1.0'

    def __init__(self, parameters):
        super().__init__(parameters)
        self.env = tools.get_solver_env(__name__, self.dir_cfd)
        self.check_software()
