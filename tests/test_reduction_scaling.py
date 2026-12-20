'''
A reduced system records the scaling its reduction used, and counts its own symmetries.

`reduction_scaling_matrix` is the translator's scaling when it translated, over the
original symbols.  `num_scaling_symmetries` is the number of rows of a system's own maximal
scaling, on every system (#140).
'''
from unittest import TestCase

import numpy
import sympy

from desr import ODESystem, ODETranslator
from desr.numerics import NumericTranslator
from desr.sympy_helper import monomial_to_powers

MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                    'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
PREY_PREDATOR = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
HL64 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']
HL66 = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']


def systems():
    return {'Michaelis-Menten': ODESystem.from_equations(MICHAELIS_MENTEN),
            'prey-predator': ODESystem.from_equations(PREY_PREDATOR),
            'HL 6.4': ODESystem.from_equations(HL64),
            'HL 6.6': ODESystem.from_equations(HL66)}


OPTIONS = [{}, {'normalise_parameters': False}, {'rescale_clock': False},
           {'include_auxiliaries': False}]


def scaled(matrix, system, monomial):
    ''' Whether `matrix`, over `system`'s symbols, moves `monomial`: A e != 0. '''
    exponents = sympy.Matrix(monomial_to_powers(monomial, list(system.symbols)))
    return not (matrix * exponents).is_zero_matrix


class TestTheCountIsTheSystemsOwn(TestCase):

    def test_the_count_is_the_rows_of_the_systems_maximal_scaling(self):
        for label, system in systems().items():
            for options in OPTIONS:
                with self.subTest(system=label, **options):
                    reduced = ODETranslator(system).translate(**options)
                    for each in (system, reduced):
                        self.assertEqual(each.maximal_scaling_matrix().rows,
                                         each.num_scaling_symmetries)

    def test_michaelis_menten_has_two_and_its_reduction_none(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        self.assertEqual(2, system.num_scaling_symmetries)
        self.assertEqual(0, ODETranslator(system).translate().num_scaling_symmetries)

    def test_a_reduction_can_have_more_symmetries_than_it_removed(self):
        # HL 6.6's general reduction is dxi_1/dt = xi_1*f(nu)/t, dnu_i/dt = g_i(nu)/t.
        # Every rate is homogeneous of degree -1 in t, and xi_1 enters its own equation
        # linearly and no other.  So t alone and xi_1 alone each scale it: two symmetries,
        # where the reduction removed one.
        system = ODESystem.from_equations(HL66)
        reduced = ODETranslator(system).translate()
        self.assertEqual(1, system.num_scaling_symmetries)
        self.assertEqual(1, reduced.reduction_scaling_matrix.rows)
        self.assertEqual(2, reduced.num_scaling_symmetries)


class TestTheReductionRecordsItsScaling(TestCase):

    def test_an_original_system_records_none(self):
        for label, system in systems().items():
            with self.subTest(system=label):
                self.assertIsNone(system.reduction_scaling_matrix)

    def test_every_scheme_records_the_translators_scaling(self):
        for label, system in systems().items():
            for options in OPTIONS:
                with self.subTest(system=label, **options):
                    translator = ODETranslator(system)
                    reduced = translator.translate(**options)
                    self.assertEqual(translator.scaling_matrix,
                                     reduced.reduction_scaling_matrix)

    def test_the_record_is_a_copy(self):
        reduced = ODETranslator(ODESystem.from_equations(MICHAELIS_MENTEN)).translate()
        matrix = reduced.reduction_scaling_matrix
        matrix[0, 0] = 99
        self.assertNotEqual(99, reduced.reduction_scaling_matrix[0, 0])

    def test_the_record_survives_a_copy_and_a_substitution(self):
        reduced = ODETranslator(ODESystem.from_equations(HL66)).translate()
        self.assertEqual(reduced.reduction_scaling_matrix,
                         reduced.copy().reduction_scaling_matrix)
        self.assertEqual(reduced.reduction_scaling_matrix,
                         reduced.subs({'nu_1': 'Y'}).reduction_scaling_matrix)


class TestAPartialScaling(TestCase):
    '''
    Michaelis-Menten reduced by its concentration scaling alone.  The recorded scaling is
    one row; the original's maximal scaling has two.  A reader that took the maximal one
    would call `k_2` scaled and would split the multiplier after two columns, not one.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(MICHAELIS_MENTEN)
        self.maximal = self.system.maximal_scaling_matrix()
        self.concentration = self.maximal[1:, :]
        # The second row moves e_0, k_1, c and s, and leaves t, k_2 and k_m1 alone.
        self.assertEqual(sympy.Matrix([[1, -1, 0, 0, 0, 1, 1]]), self.concentration)
        self.assertEqual(sympy.symbols('e_0 k_1 k_2 k_m1 t c s'), self.system.symbols)
        self.translator = ODETranslator(self.system, scaling_matrix=self.concentration)
        self.reduced = self.translator.translate()

    def test_the_recorded_scaling_is_the_one_used(self):
        self.assertEqual(self.concentration, self.reduced.reduction_scaling_matrix)
        self.assertNotEqual(self.maximal.rows, self.reduced.reduction_scaling_matrix.rows)

    def test_k_2_is_scale_invariant_under_the_reduction_and_not_under_the_maximal(self):
        k_2 = sympy.Symbol('k_2')
        self.assertIn(k_2, self.reduced.symbols)
        self.assertEqual(k_2, self.reduced.named_symbols[k_2])
        self.assertFalse(scaled(self.reduced.reduction_scaling_matrix, self.system, k_2))
        self.assertTrue(scaled(self.maximal, self.system, k_2))

    def test_the_reduced_system_keeps_the_time_symmetry(self):
        self.assertEqual(1, self.reduced.num_scaling_symmetries)

    def test_the_numbers_go_there_and_back(self):
        values = {'e_0': 0.3, 'k_1': 1.5, 'k_2': 0.4, 'k_m1': 0.9, 't': 2.0,
                  'c': 0.19, 's': 1.5}
        values = {sympy.Symbol(name): value for name, value in values.items()}
        numeric = NumericTranslator(self.reduced)
        reduced_values = numeric.forward(values)
        normalised = sorted(self.reduced.normalisations, key=str)
        self.assertEqual(1, len(normalised))
        recovered = numeric.reverse(reduced_values,
                                    known_values={symbol: values[symbol]
                                                  for symbol in normalised})
        for symbol, value in values.items():
            with self.subTest(symbol=str(symbol)):
                numpy.testing.assert_allclose(float(recovered[symbol]), value, rtol=1e-12)
