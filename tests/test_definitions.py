'''
Definitions, constraints and values, held to what they mean.

A **definition** names an expression.  The algorithms see it written out, so a system
with abbreviations has the symmetries, and the reduction, of its expansion written by
hand.  A definition in parameters alone names a parameter, which has a dimension and can
be used as one; a definition involving a variable names an **abbreviation**, which is
not a symbol.  A **constraint** relates parameters the system has, and narrows the
symmetries to those that keep it.  A **value** records a number and changes nothing else.
The order statements arrive in does not matter.
'''
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator
from desr.ode_system import ConflictingParameterValues


def rank(system):
    return system.maximal_scaling_matrix().rank()


def same_equations(first, second):
    '''The two systems' equations, written out and expanded, agree symbol by symbol.'''
    first, second = first.expanded(), second.expanded()
    if set(first.symbols) != set(second.symbols):
        return False
    rates = second.derivative_dict
    return all(sympy.simplify(rate - rates[symbol]) == 0
               for symbol, rate in first.derivative_dict.items())


ABBREVIATED = ['dx/dt = -k*w*x', 'dy/dt = k*w*x - c*y', 'w := x + y']
BY_HAND = ['dx/dt = -k*(x + y)*x', 'dy/dt = k*(x + y)*x - c*y']


class TestAnAbbreviationIsNotation(TestCase):

    def test_it_is_not_a_symbol(self):
        system = ODESystem.from_equations(ABBREVIATED)
        w = sympy.Symbol('w')
        self.assertNotIn(w, system.symbols)
        self.assertEqual(system.abbreviations, (w,))
        self.assertEqual(system.definitions, {w: sympy.sympify('x + y')})

    def test_the_equations_keep_it_as_written(self):
        system = ODESystem.from_equations(ABBREVIATED)
        self.assertTrue(system.derivative_dict[sympy.Symbol('x')].has(sympy.Symbol('w')))

    def test_the_symmetries_are_those_written_out_by_hand(self):
        abbreviated = ODESystem.from_equations(ABBREVIATED)
        by_hand = ODESystem.from_equations(BY_HAND)
        self.assertEqual(rank(abbreviated), rank(by_hand))
        self.assertEqual(abbreviated.maximal_scaling_matrix().rref()[0],
                         by_hand.maximal_scaling_matrix().rref()[0])

    def test_the_reduction_is_the_one_written_out_by_hand(self):
        reduced = ODETranslator(ODESystem.from_equations(ABBREVIATED)).translate()
        by_hand = ODETranslator(ODESystem.from_equations(BY_HAND)).translate()
        self.assertTrue(same_equations(reduced, by_hand))

    def test_expanded_writes_it_out_and_leaves_the_system_alone(self):
        system = ODESystem.from_equations(ABBREVIATED)
        self.assertTrue(same_equations(system.expanded(), ODESystem.from_equations(BY_HAND)))
        self.assertFalse(system.expanded().derivative_dict[sympy.Symbol('x')].has(
            sympy.Symbol('w')))
        self.assertTrue(system.derivative_dict[sympy.Symbol('x')].has(sympy.Symbol('w')))


class TestTheOrderDoesNotMatter(TestCase):

    def test_defined_before_or_after_the_equations(self):
        orders = [ABBREVIATED, [ABBREVIATED[2]] + ABBREVIATED[:2],
                  [ABBREVIATED[0], ABBREVIATED[2], ABBREVIATED[1]]]
        systems = [ODESystem.from_equations(lines) for lines in orders]
        for system in systems[1:]:
            self.assertEqual(system, systems[0])
            self.assertEqual(system.abbreviations, systems[0].abbreviations)

    def test_a_name_used_first_and_defined_later_stops_being_a_parameter(self):
        system = ODESystem.from_equations(ABBREVIATED[:2])
        self.assertIn(sympy.Symbol('w'), system.parameters)
        system.add_definition('w := x + y')
        self.assertNotIn(sympy.Symbol('w'), system.parameters)
        self.assertEqual(system, ODESystem.from_equations(ABBREVIATED))


class TestADefinedParameter(TestCase):
    '''K_m := (k_m1 + k_2)/k_1 names a constant, which can be a unit.'''

    def system(self):
        system = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + (k_1*s + k_m1)*c',
                                           'dc/dt = k_1*e_0*s - (k_1*s + k_m1 + k_2)*c'])
        system.add_definition('K_m := (k_m1 + k_2)/k_1')
        return system

    def test_it_is_a_parameter(self):
        self.assertIn(sympy.Symbol('K_m'), self.system().parameters)

    def test_it_scales_as_its_definition_does(self):
        # Its column of the scaling matrix is that of k_2/k_1.
        system = self.system()
        scaling = system.maximal_scaling_matrix()
        index = list(system.symbols).index
        K_m, k_2, k_1 = sympy.symbols('K_m k_2 k_1')
        self.assertEqual(scaling[:, index(K_m)],
                         scaling[:, index(k_2)] - scaling[:, index(k_1)])

    def test_it_adds_no_symmetry_and_removes_none(self):
        system = self.system()
        without = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + (k_1*s + k_m1)*c',
                                            'dc/dt = k_1*e_0*s - (k_1*s + k_m1 + k_2)*c'])
        self.assertEqual(rank(system), rank(without))

    def test_it_can_have_a_value_that_agrees_with_its_definition(self):
        system = self.system()
        system.update_parameter_values({'k_m1': 1, 'k_2': 1, 'k_1': 2, 'K_m': 1})
        with self.assertRaises(ConflictingParameterValues):
            system.update_parameter_values({'K_m': 3})


class TestRefusals(TestCase):

    def test_a_definition_that_does_not_scale_consistently(self):
        # dx/dt = y + w with w := z - y is dx/dt = z, and dz/dt = y: rescaling time moves
        # z and y by different factors, so w has no single dimension.
        system = ODESystem.from_equations(['dx/dt = y + w', 'dz/dt = y', 'w := z - y'])
        with self.assertRaises(ValueError) as caught:
            ODETranslator(system)
        self.assertIn('w', str(caught.exception))
        self.assertIn('scale', str(caught.exception))

    def test_a_dependent_cannot_be_defined(self):
        system = ODESystem.from_equations(ABBREVIATED)
        with self.assertRaises(ValueError):
            system.add_definition('y := 3*x')

    def test_a_cycle(self):
        system = ODESystem.from_equations(['dx/dt = -a*x'])
        system.add_definition('p := q + 1')
        with self.assertRaises(ValueError) as caught:
            system.add_definition('q := p*x')
        self.assertIn('cycle', str(caught.exception))
        # Refused whole: the system is as it was.
        self.assertEqual(system.definitions, {sympy.Symbol('p'): sympy.sympify('q + 1')})

    def test_an_abbreviation_for_a_name_the_system_holds_constant(self):
        system = ODESystem.from_equations(ABBREVIATED[:2])
        system.update_parameter_values({'w': 3})
        with self.assertRaises(ValueError) as caught:
            system.add_definition('w := x + y')
        self.assertIn('value', str(caught.exception))
        self.assertIn(sympy.Symbol('w'), system.parameters)


class TestStatedOnce(TestCase):

    def test_equal_systems_may_write_a_definition_differently(self):
        # add_definition takes a repeat that simplifies to the same expression; equality
        # agrees with it.
        first = ODESystem.from_equations(ABBREVIATED)
        second = ODESystem.from_equations(ABBREVIATED[:2] + ['w := y + x'])
        third = ODESystem.from_equations(ABBREVIATED[:2] + ['w := (x**2 - y**2)/(x - y)'])
        self.assertEqual(first, second)
        self.assertEqual(first, third)

    def test_a_definition_that_makes_a_constraint_false(self):
        system = ODESystem.from_equations(['dx/dt = -k*x*K'])
        system.add_definition('K := k + 1')
        system.add_constraint('K = k')
        with self.assertRaises(ValueError) as caught:
            system.maximal_scaling_matrix()
        self.assertIn('false', str(caught.exception))

    def test_plain_equations_refuse_with_a_plain_error(self):
        # Not a TexParseError: there is no tex.
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_equations(['dx/dt = -k*x', 'z = k + x'])
        self.assertIs(type(caught.exception), ValueError)
        self.assertIn(':=', str(caught.exception))


class TestConstraints(TestCase):

    def system(self):
        return ODESystem.from_equations(['dx/dt = -a*x', 'dy/dt = -b*y'])

    def test_a_constraint_narrows_the_symmetries(self):
        # a and b are independent rates; a = b**2 ties their dimensions together.
        constrained = self.system()
        constrained.add_constraint('a = b**2')
        self.assertLess(rank(constrained), rank(self.system()))

    def test_a_new_name_is_refused_and_pointed_to_add_definition(self):
        with self.assertRaises(ValueError) as caught:
            self.system().add_constraint('c = a + b')
        self.assertIn('add_definition', str(caught.exception))

    def test_a_variable_or_an_abbreviation_is_refused(self):
        system = ODESystem.from_equations(ABBREVIATED)
        for constraint in ('k = x', 'k = w'):
            with self.subTest(constraint=constraint):
                with self.assertRaises(ValueError):
                    system.add_constraint(constraint)

    def test_a_definition_string_is_refused_and_pointed_to_add_definition(self):
        with self.assertRaises(ValueError) as caught:
            self.system().add_constraint('c := a + b')
        self.assertIn('add_definition', str(caught.exception))


class TestSubstitutionRemembers(TestCase):
    '''
    Naming an expression by substitution records the definition, so the system keeps the
    symmetries of the model it came from.  The two-compartment model has two; written
    lumped from the start it has three, one of which the original does not.
    '''

    WRITTEN = ['dz_1/dt = -a_1*z_1 + a_12*z_2', 'dz_2/dt = -(a_2 + a_12)*z_2 + u_2']
    LUMPED = ['dz_1/dt = -a_1*z_1 + a_12*z_2', 'dz_2/dt = -b_22*z_2 + u_2']

    def test_the_oracle_lumped_from_the_start_has_one_more(self):
        self.assertEqual(rank(ODESystem.from_equations(self.WRITTEN)), 2)
        self.assertEqual(rank(ODESystem.from_equations(self.LUMPED)), 3)

    def test_lumping_by_substitution_keeps_the_original_symmetries(self):
        lumped = ODESystem.from_equations(self.WRITTEN).subs({'a_2 + a_12': 'b_22'})
        b_22 = sympy.Symbol('b_22')
        self.assertEqual(lumped.definitions, {b_22: sympy.sympify('a_2 + a_12')})
        self.assertTrue(lumped.derivative_dict[sympy.Symbol('z_2')].has(b_22))
        self.assertEqual(rank(lumped), 2)
