from coconut.coupling_components.mappers.transformer import MapperTransformer
import numpy as np


def create(parameters):
    return MapperTranslation(parameters)


class MapperTranslation(MapperTransformer):
    def __init__(self, parameters):
        super().__init__(parameters)

        self.translation = self.settings['translation']
        if type(self.translation) != list or len(self.translation) != 3:
            raise TypeError('Parameter translation must be a 3D list')

        self.translation = np.array(self.translation, dtype=float)
        if not np.all(np.isfinite(self.translation)):
            raise ValueError('Parameter translation must contain finite values')

    def initialize(self, model, model_part_name_in, model_part_name_out, forward):
        super().initialize()

        translation = self.translation if forward else self.translation * (-1.0)

        mp_in = model.get_model_part(model_part_name_in)
        coords_in = np.column_stack((mp_in.x0, mp_in.y0, mp_in.z0))
        coords_out = coords_in + translation
        model.create_model_part(model_part_name_out, coords_out[:, 0], coords_out[:, 1], coords_out[:, 2],
                                np.arange(mp_in.size))

    def __call__(self, args_from, args_to):
        super().__call__(args_from, args_to)

        interface_from, mp_name_from, var = args_from
        interface_to, mp_name_to, _ = args_to

        data = interface_from.get_variable_data(mp_name_from, var)
        # pass on data without manipulation: vectors and scalars are invariant w.r.t. translation
        interface_to.set_variable_data(mp_name_to, var, data)
