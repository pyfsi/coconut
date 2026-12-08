from coconut.coupling_components.mappers.transformer import MapperTransformer
from coconut.data_structure import variables_dimensions

import numpy as np


def create(parameters):
    return MapperAxisymmetric2DTo3D(parameters)


# TODO: mention in docs that these mappers cannot handle singular points (i.e. with r = 0, e.g. balloon)

class MapperAxisymmetric2DTo3D(MapperTransformer):
    def __init__(self, parameters):
        super().__init__(parameters)

        # get axial and radial directions
        dirs = ['x', 'y', 'z']
        if self.settings['direction_axial'] not in dirs:
            raise ValueError(f'Invalid axial direction {self.settings["direction_axial"]}')
        if self.settings['direction_axial'] not in dirs:
            raise ValueError(f'Invalid radial direction {self.settings["direction_radial"]}')
        self.dir_a = dirs.index(self.settings['direction_axial'])
        self.dir_r = dirs.index(self.settings['direction_radial'])
        self.dir_3d = ({0, 1, 2} - {self.dir_a, self.dir_r}).pop()
        self.angle = self.settings.get('angle', 360)  # angle is set in degrees
        self.angle_min = self.settings.get("angle_min", -0.5 * self.angle)
        self.angle_max = self.settings.get("angle_max", 0.5 * self.angle)
        self.n_from = self.n_to = None
        self.theta = None

        # point on axis
        self.point_idx_on_axis = None
        self.point_idx_mapped = None

        # get number of nodes in tangential direction
        self.n_t = self.settings['n_tangential']
        limit = self.angle // 72 + 2
        if self.n_t < limit:
            raise ValueError('Minimum value for n_tangential is ' + str(limit))

    def initialize(self, model, model_part_name_in, model_part_name_out, forward):
        super().initialize()

        if forward:
            mp_in = model.get_model_part(model_part_name_in)
            n_in = mp_in.size
            n_t = self.n_t

            # initialize coordinates arrays
            coords_in = np.column_stack((mp_in.x0, mp_in.y0, mp_in.z0))

            # find and omit points that lie close to the symmetry axis
            point_idx_in = np.arange(0,n_in,1)
            axis_dir = np.zeros(3)
            axis_dir[self.dir_a] = 1
            axis_orig = np.zeros(3)
            orig_to_coords_in = coords_in - axis_orig
            cross_product = np.cross(axis_dir, orig_to_coords_in)
            distance_to_axis = np.linalg.norm(cross_product, axis=1) / np.linalg.norm(axis_dir)
            point_idx_on_axis = (distance_to_axis<1e-6).nonzero()[-1]
            point_idx_mapped = np.delete(point_idx_in, point_idx_on_axis, axis=0)

            # calculate number of output coordinates
            n_points_on_axis = len(point_idx_on_axis)
            n_out = n_t * (n_in - n_points_on_axis) + n_points_on_axis
            coords_out = np.zeros((n_out, 3))
            ids_out = np.arange(n_out)

            # store variables
            self.n_from = n_in
            self.n_to = n_out
            self.point_idx_on_axis = point_idx_on_axis
            self.point_idx_mapped = point_idx_mapped

            # create theta arrays
            angle_min = self.angle_min
            angle_max = self.angle_max
            theta = np.radians(np.linspace(angle_min, angle_max, n_t))
            self.theta = np.repeat(theta, n_in - n_points_on_axis)

            # map to coordinates out
            n_mapped = n_out - n_points_on_axis
            coords_out[:n_mapped, self.dir_a] = np.tile(coords_in[point_idx_mapped, self.dir_a], n_t)
            coords_in_radial = np.tile(coords_in[point_idx_mapped, self.dir_r], n_t)
            coords_out[:n_mapped, self.dir_r] = np.cos(self.theta) * coords_in_radial
            coords_out[:n_mapped, self.dir_3d] = np.sin(self.theta) * coords_in_radial
            coords_out[n_mapped:,:] = coords_in[point_idx_on_axis,:]

            model.create_model_part(model_part_name_out, coords_out[:, 0],
                                    coords_out[:, 1], coords_out[:, 2], ids_out)
        else:
            raise NotImplementedError('Backward Initialization not implemented for MapperAxisymmetric2DTo3D.')

    def __call__(self, args_from, args_to):
        super().__call__(args_from, args_to)

        interface_from, mp_name_from, var = args_from
        interface_to, mp_name_to, _ = args_to

        dimensions = variables_dimensions[var]
        data_from = interface_from.get_variable_data(mp_name_from, var)
        data_to = np.zeros((self.n_to, 3))
        if dimensions == 1:
            data_mapped = np.tile(data_from[self.point_idx_mapped,:], (self.n_t,1))
            data_on_axis = data_from[self.point_idx_on_axis,:]
            data_to = np.vstack(data_mapped, data_on_axis)
        elif dimensions == 3:
            data_mapped = np.tile(data_from[self.point_idx_mapped,:], (self.n_t,1))
            data_on_axis = data_from[self.point_idx_on_axis,:]
            n_mapped = self.n_to - len(self.point_idx_on_axis)
            data_to[:n_mapped, self.dir_r] = data_mapped[:,self.dir_r] * np.cos(self.theta)
            data_to[:n_mapped, self.dir_3d] = data_mapped[:,self.dir_r] * np.sin(self.theta)
            data_to[n_mapped:, :] = data_on_axis
        else:
            raise NotImplementedError(
                f'MapperAxisymmetric2DTo3D not implemented for variable of dimension {dimensions}')
        interface_to.set_variable_data(mp_name_to, var, data_to)

    def calculate_points_on_axis(self):
        pass