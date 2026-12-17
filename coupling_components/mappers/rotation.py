from coconut.coupling_components.mappers.transformer import MapperTransformer
from coconut.data_structure import variables_dimensions
from scipy.spatial.transform import Rotation
import numpy as np


def create(parameters):
    return MapperRotation(parameters)


class MapperRotation(MapperTransformer):

    def __init__(self, parameters):
        super().__init__(parameters)

        self.axis = self.settings['axis']
        self.angle = self.settings['angle']
        self.origin = self.settings['origin']

        if not isinstance(self.axis, list) or len(self.axis) != 3:
            raise ValueError('Parameter axis must be a 3D list')

        if not isinstance(self.origin, list) or len(self.origin) != 3:
            raise ValueError('Parameter origin must be a 3D list')

        self.axis = np.array(self.axis, dtype=float)
        self.origin = np.array(self.origin, dtype=float)

        if np.linalg.norm(self.axis) == 0:
            raise ValueError('Rotation axis cannot be zero')

        self.axis /= np.linalg.norm(self.axis)

        # angle in degrees
        self.R = Rotation.from_rotvec(np.radians(self.angle) * self.axis).as_matrix()

    def initialize(self, model, model_part_name_in, model_part_name_out, forward):
        super().initialize()

        # Inverse rotation for downstream transformers
        R = self.R if forward else self.R.T

        mp_in = model.get_model_part(model_part_name_in)
        coords_in = np.column_stack((mp_in.x0, mp_in.y0, mp_in.z0))

        # Rotate coordinates around the specified origin
        coords_out = (coords_in - self.origin) @ R.T + self.origin
        model.create_model_part(model_part_name_out, coords_out[:, 0], coords_out[:, 1], coords_out[:, 2],
                                np.arange(mp_in.size))

    def __call__(self, args_from, args_to):
        super().__call__(args_from, args_to)

        interface_from, mp_name_from, var = args_from
        interface_to, mp_name_to, _ = args_to

        data = interface_from.get_variable_data(mp_name_from, var)

        # Rotate vector quantities; scalar quantities remain unchanged
        if variables_dimensions[var] == 3:
            data = data @ self.R.T

        interface_to.set_variable_data(mp_name_to, var, data)
