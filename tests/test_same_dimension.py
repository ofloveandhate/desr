'''
Same-dimension requirements, `[lhs] = [rhs]`, and `is_dimensionless`.

A requirement narrows the scaling symmetries to those under which both sides scale
alike.  So the statements here are about dimensions: after the requirement, the two sides
have one dimension under every symmetry that remains, and without it they need not.
'''
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator

S = sympy.Symbol
TWO_DECAYS = ['dx/dt = -k*x', 'dy/dt = -k*y']


def symmetries(system):
    return system.maximal_scaling_matrix().shape[0]


class TestTheSidesHaveOneDimension(TestCase):

    def test_without_the_requirement_they_need_not(self):
        # The oracle can fail: x and y are rescaled independently.
        system = ODESystem.from_equations(TWO_DECAYS)
        self.assertNotEqual(system.dimension_of('x'), system.dimension_of('y'))

    def test_with_it_they_do(self):
        system = ODESystem.from_equations(TWO_DECAYS)
        system.require_same_dimension('x', 'y')
        self.assertEqual(system.dimension_of('x'), system.dimension_of('y'))

    def test_either_side_is_an_expression(self):
        system = ODESystem.from_equations(TWO_DECAYS)
        system.require_same_dimension('k*x', 'y/t')
        self.assertEqual(system.dimension_of('k*x'), system.dimension_of('y/t'))

    def test_a_number_is_dimensionless(self):
        # #87: a plain Python number was not sympified.
        for number in (1, sympy.Integer(1), '1', 2):
            with self.subTest(number=number):
                system = ODESystem.from_equations(TWO_DECAYS)
                system.require_same_dimension('x', number)
                self.assertTrue(system.is_dimensionless('x'))


class TestRequirementsAccumulate(TestCase):

    def test_a_second_call_adds_to_the_first(self):
        # #86: the second call replaced the first.
        system = ODESystem.from_equations(['dx/dt = -k*x'])
        system.require_same_dimension('t', 1)
        system.require_same_dimension('x', 1)
        self.assertEqual(0, symmetries(system))
        self.assertEqual(((S('t'), 1), (S('x'), 1)), system.dimension_requirements)

    def test_one_symbol_in_two_requirements(self):
        # #87: a dict keyed by symbol could hold only one requirement about x.
        system = ODESystem.from_equations(TWO_DECAYS)
        self.assertEqual(3, symmetries(system))
        system.require_same_dimension('x', 'y')
        system.require_same_dimension('x', 1)
        self.assertEqual(1, symmetries(system))
        self.assertTrue(system.is_dimensionless('x'))
        self.assertTrue(system.is_dimensionless('y'))

    def test_a_copy_and_a_rename_keep_them(self):
        system = ODESystem.from_equations(TWO_DECAYS)
        system.require_same_dimension('x', 'y')
        system.require_same_dimension('x', 1)
        self.assertEqual(system.dimension_requirements, system.copy().dimension_requirements)
        renamed = system.subs({'x': 'X'})
        self.assertEqual(((S('X'), S('y')), (S('X'), 1)), renamed.dimension_requirements)
        self.assertEqual(1, symmetries(renamed))


class TestDefinitions(TestCase):

    def test_a_defined_parameter(self):
        # #88: the requirement was written out on one side only, and refused there.
        system = ODESystem.from_equations(['dx/dt = -k*x'])
        system.add_definition('K := k*m')
        system.require_same_dimension('K', 1)
        system.maximal_scaling_matrix()
        self.assertTrue(system.is_dimensionless('k*m'))

    def test_an_abbreviation(self):
        system = ODESystem.from_equations(['dx/dt = -k*w', 'dy/dt = k*w'])
        system.add_definition('w := x + y')
        system.require_same_dimension('w', 'k')
        self.assertEqual(system.dimension_of('x'), system.dimension_of('k'))


class TestRefusals(TestCase):

    def test_a_name_the_system_does_not_have(self):
        system = ODESystem.from_equations(TWO_DECAYS)
        with self.assertRaises(ValueError) as caught:
            system.require_same_dimension('x', 'q')
        self.assertIn('names q', str(caught.exception))
        self.assertEqual((), system.dimension_requirements)

    def test_zero_has_no_dimension(self):
        system = ODESystem.from_equations(TWO_DECAYS)
        with self.assertRaises(ValueError) as caught:
            system.require_same_dimension('x', 0)
        self.assertIn('0 has no dimension', str(caught.exception))

    def test_a_substitution_that_makes_a_side_zero(self):
        system = ODESystem.from_equations(['dx/dt = -k*x + b'])
        system.require_same_dimension('b', 'k')
        with self.assertRaises(ValueError) as caught:
            system.subs({'b': 0})
        self.assertIn('0 has no dimension', str(caught.exception))

    def test_the_old_name_is_gone(self):
        self.assertFalse(hasattr(ODESystem, 'require_same_unit'))


class TestIsDimensionless(TestCase):
    '''#69.'''

    MM = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
          'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def test_every_invariant_is_dimensionless(self):
        system = ODESystem.from_equations(self.MM)
        for invariant in ODETranslator(system).invariant_monomials():
            with self.subTest(invariant=invariant):
                self.assertTrue(system.is_dimensionless(invariant))

    def test_an_auxiliary_is_not(self):
        system = ODESystem.from_equations(self.MM)
        for auxiliary in ODETranslator(system).auxiliary_monomials():
            if auxiliary.free_symbols:
                with self.subTest(auxiliary=auxiliary):
                    self.assertFalse(system.is_dimensionless(auxiliary))

    def test_a_sum_is_not_a_monomial(self):
        system = ODESystem.from_equations(self.MM)
        with self.assertRaises(ValueError):
            system.is_dimensionless('c + s')
