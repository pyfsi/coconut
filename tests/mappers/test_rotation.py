from coconut import data_structure
from coconut.tools import create_instance
from coconut.coupling_components.mappers.rotation import MapperRotation

import unittest
import numpy as np


class TestMapperRotation(unittest.TestCase):

    def setUp(self):
        self.parameters = {'type': 'mappers.rotation',
                           'settings': {'axis': [0, 0, 1],
                                        'angle': 90,
                                        'origin': [1, 2, 3]}}

    def test_instantiation(self):
        self.parameters['settings']['axis'] = 'some string'
        self.assertRaises(ValueError, MapperRotation, self.parameters)

        self.parameters['settings']['axis'] = [0, 1]
        self.assertRaises(ValueError, MapperRotation, self.parameters)

        self.parameters['settings']['axis'] = [0, 0, 0]
        self.assertRaises(ValueError, MapperRotation, self.parameters)

        self.parameters['settings']['axis'] = [0, 0, 1]
        self.parameters['settings']['origin'] = 'some string'
        self.assertRaises(ValueError, MapperRotation, self.parameters)

        self.parameters['settings']['origin'] = [0, 0]
        self.assertRaises(ValueError, MapperRotation, self.parameters)

        self.parameters['settings']['origin'] = [1, 2, 3]
        create_instance(self.parameters)

    def test_initialize(self):
        mp_name_in = 'wall_in'
        mp_name_out_f = 'wall_out_f'
        mp_name_out_b = 'wall_out_b'

        n = 10
        coords_in = np.random.default_rng(42).random((n, 3))
        origin = np.array(self.parameters['settings']['origin'])

        model = data_structure.Model()
        model.create_model_part(mp_name_in, *coords_in.T, np.arange(n))

        # Forward rotation: (x, y, z) -> (ox - (y - oy), oy + (x - ox), z)
        mapper = create_instance(self.parameters)
        mapper.initialize(model, mp_name_in, mp_name_out_f, forward=True)

        mp_out = model.get_model_part(mp_name_out_f)
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))
        coords_expected = np.column_stack(
            (origin[0] - (coords_in[:, 1] - origin[1]), origin[1] + (coords_in[:, 0] - origin[0]), coords_in[:, 2]))

        np.testing.assert_allclose(coords_out, coords_expected, rtol=1e-14, atol=1e-14)
        np.testing.assert_array_equal(mp_out.id, np.arange(n))

        # Backward rotation: (x, y, z) -> (ox + (y - oy), oy - (x - ox), z)
        mapper = create_instance(self.parameters)
        mapper.initialize(model, mp_name_in, mp_name_out_b, forward=False)

        mp_out = model.get_model_part(mp_name_out_b)
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))

        coords_expected = np.column_stack(
            (origin[0] + (coords_in[:, 1] - origin[1]), origin[1] - (coords_in[:, 0] - origin[0]), coords_in[:, 2]))

        np.testing.assert_allclose(coords_out, coords_expected, rtol=1e-14, atol=1e-14)
        np.testing.assert_array_equal(mp_out.id, np.arange(n))

        # Check that input coordinates remain unchanged
        mp_in = model.get_model_part(mp_name_in)
        coords_original = np.column_stack((mp_in.x0, mp_in.y0, mp_in.z0))

        np.testing.assert_array_equal(coords_original, coords_in)

    def test_initialize_reference(self):
        coords_in = np.array([[2.0, 2.0, 3.0],
                              [1.0, 3.0, 3.0],
                              [1.0, 2.0, 4.0]])

        coords_expected = np.array([[1.0, 3.0, 3.0],
                                    [0.0, 2.0, 3.0],
                                    [1.0, 2.0, 4.0]])

        model = data_structure.Model()
        model.create_model_part('wall_in', *coords_in.T, np.arange(3))

        mapper = create_instance(self.parameters)
        mapper.initialize(model, 'wall_in', 'wall_out', forward=True)

        mp_out = model.get_model_part('wall_out')
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))

        np.testing.assert_allclose(coords_out, coords_expected, rtol=1e-14, atol=1e-14)

    def test_zero_rotation(self):
        self.parameters['settings']['angle'] = 0

        n = 10
        coords_in = np.random.default_rng(42).random((n, 3))

        model = data_structure.Model()
        model.create_model_part('wall_in', *coords_in.T, np.arange(n))

        mapper = create_instance(self.parameters)
        mapper.initialize(model, 'wall_in', 'wall_out', forward=True)

        mp_out = model.get_model_part('wall_out')
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))

        np.testing.assert_allclose(coords_out, coords_in, rtol=1e-14, atol=1e-14)

    def test_axis_normalization(self):
        self.parameters['settings']['axis'] = [0, 0, 5]

        coords_in = np.array([[2.0, 2.0, 3.0]])
        coords_expected = np.array([[1.0, 3.0, 3.0]])

        model = data_structure.Model()
        model.create_model_part('wall_in', *coords_in.T, np.arange(1))

        mapper = create_instance(self.parameters)
        mapper.initialize(model, 'wall_in', 'wall_out', forward=True)

        mp_out = model.get_model_part('wall_out')
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))

        np.testing.assert_allclose(coords_out, coords_expected, rtol=1e-14, atol=1e-14)

    def test_call_1d_var(self):
        self._check_call('pressure', 1)

    def test_call_3d_var(self):
        self._check_call('displacement', 3)

    def _check_call(self, var, dimensions):
        mp_name_in = 'wall_in'

        n = 10
        rng = np.random.default_rng(123)
        coords_in = rng.random((n, 3))
        data_in = rng.random((n, dimensions))
        data_original = data_in.copy()

        model = data_structure.Model()
        model.create_model_part(mp_name_in, *coords_in.T, np.arange(n))

        parameters_in = [{'model_part': mp_name_in, 'variables': [var]}]
        interface_in = data_structure.Interface(parameters_in, model)
        interface_in.set_variable_data(mp_name_in, var, data_in)

        for forward, mp_name_out in ((True, 'wall_out_f'), (False, 'wall_out_b')):
            mapper = create_instance(self.parameters)
            mapper.initialize(model, mp_name_in, mp_name_out, forward=forward)

            parameters_out = [{'model_part': mp_name_out, 'variables': [var]}]
            interface_out = data_structure.Interface(parameters_out, model)

            mapper((interface_in, mp_name_in, var), (interface_out, mp_name_out, var))
            data_out = interface_out.get_variable_data(mp_name_out, var)

            if dimensions == 1:
                np.testing.assert_array_equal(data_out, data_original)
            else:
                # 90-degree rotation around Z-axis
                data_expected = np.column_stack((-data_original[:, 1], data_original[:, 0], data_original[:, 2]))
                np.testing.assert_allclose(data_out, data_expected, rtol=1e-14, atol=1e-14)

            # Check that input interface data remain unchanged
            np.testing.assert_array_equal(data_in, data_original)
            np.testing.assert_array_equal(interface_in.get_variable_data(mp_name_in, var), data_original)

    def test_round_trip(self):
        mp_name_in = 'wall_in'
        mp_name_intermediate = 'wall_intermediate'
        mp_name_out = 'wall_out'

        n = 10
        coords_in = np.random.default_rng(456).random((n, 3))

        model = data_structure.Model()
        model.create_model_part(mp_name_in, *coords_in.T, np.arange(n))

        # Forward rotation
        mapper = create_instance(self.parameters)
        mapper.initialize(model, mp_name_in, mp_name_intermediate, forward=True)

        # Backward rotation
        mapper = create_instance(self.parameters)
        mapper.initialize(model, mp_name_intermediate, mp_name_out, forward=False)

        # Check recovery of original coordinates
        mp_out = model.get_model_part(mp_name_out)
        coords_out = np.column_stack((mp_out.x0, mp_out.y0, mp_out.z0))

        np.testing.assert_allclose(coords_out, coords_in, rtol=1e-14, atol=1e-14)


if __name__ == '__main__':
    unittest.main()
