'''
Two systems are equal when they state the same thing: the same symbols and independent
variable, and the same equations, definitions, constraints, initial conditions, values,
same-dimension requirements and declared physical dimensions.  Expressions are compared as
functions, constraints as relations.  How a reduced system was made is not compared, and
neither is the symbol order, which is warned about instead.
'''
import warnings
from unittest import TestCase

import sympy

from desr.ode_system import ODESystem
from desr.ode_translation import ODETranslator

RATES = ['dx/dt = a*x - b*x**2']


def system(equations=RATES):
    return ODESystem.from_equations(equations)


def equal(first, second):
    '''`first == second`, with any warning it gives kept out of the way.'''
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return first == second


class TestARateWrittenTwoWaysIsOneRate(TestCase):

    def test_a_rational_rate(self):
        self.assertTrue(equal(system(['dx/dt = x/(1 + x)']),
                              system(['dx/dt = (x + x**2)/(1 + x)**2'])))

    def test_a_rate_with_a_root(self):
        self.assertTrue(equal(system(['dx/dt = sqrt(a)*sqrt(a)*x']),
                              system(['dx/dt = a*x'])))

    def test_different_rates_are_different(self):
        self.assertFalse(equal(system(['dx/dt = x/(1 + x)']),
                               system(['dx/dt = x/(1 + x)**2'])))


class TestEveryStatementIsCompared(TestCase):
    '''
    Each pair differs by one statement and nothing else, so `==` must say False; and the
    statement made the same way on both says True.
    '''

    def statements(self):
        def constraint(s):
            s.add_constraint('a', 'b')

        def initial_condition(s):
            # A symbol the system has, so that the symbols are the same on both sides.
            s.update_initial_conditions({'x': 'b'})

        def value(s):
            s.update_parameter_values({'a': 2})

        def requirement(s):
            s.require_same_dimension('a', 'b')

        def dimension(s):
            s.set_dimension('x', 'concentration')

        def definition(s):
            s.add_definition('K := a/b')

        return {'constraint': constraint, 'initial condition': initial_condition,
                'value': value, 'same-dimension requirement': requirement,
                'physical dimension': dimension, 'definition': definition}

    def test_a_statement_on_one_side_only_makes_them_unequal(self):
        for name, state in self.statements().items():
            with self.subTest(statement=name):
                stated = system()
                state(stated)
                self.assertFalse(equal(stated, system()))
                self.assertFalse(equal(system(), stated))

    def test_the_same_statement_on_both_sides_keeps_them_equal(self):
        for name, state in self.statements().items():
            with self.subTest(statement=name):
                first, second = system(), system()
                state(first)
                state(second)
                self.assertTrue(equal(first, second))

    def test_the_constraint_changes_the_scaling(self):
        # The premise: these are systems that reduce differently.
        constrained = system()
        constrained.add_constraint('a', 'b')
        self.assertNotEqual(system().maximal_scaling_matrix().rows,
                            constrained.maximal_scaling_matrix().rows)


class TestAConstraintIsARelation(TestCase):

    def constrained(self, lhs, rhs):
        s = system()
        s.add_constraint(lhs, rhs)
        return s

    def test_one_relation_written_two_ways(self):
        for lhs, rhs in (('2*a', '4*b'), ('b', 'a/2'), ('a - b', 'b')):
            with self.subTest(constraint='{} = {}'.format(lhs, rhs)):
                self.assertTrue(equal(self.constrained('a', '2*b'), self.constrained(lhs, rhs)))

    def test_a_relation_that_holds_at_more_points_is_another(self):
        # a**2 = b**4 also holds where a = -b**2.
        self.assertFalse(equal(self.constrained('a', 'b**2'),
                               self.constrained('a**2', 'b**4')))

    def test_the_order_of_the_constraints_does_not_matter(self):
        first, second = system(['dx/dt = a*x - b*x**2 + c']), system(['dx/dt = a*x - b*x**2 + c'])
        first.add_constraint('a', 'b')
        first.add_constraint('b', 'c')
        second.add_constraint('b', 'c')
        second.add_constraint('a', 'b')
        self.assertTrue(equal(first, second))


class TestTwoInitialConditionsForOneVariable(TestCase):

    def test_different_initial_conditions_are_different(self):
        first, second = system(), system()
        first.update_initial_conditions({'x': 'a'})
        second.update_initial_conditions({'x': 'b'})
        self.assertFalse(equal(first, second))


class TestAValueIsANumber(TestCase):

    def test_a_float_and_a_rational_of_the_same_value(self):
        first, second = system(), system()
        first.update_parameter_values({'a': 0.5})
        second.update_parameter_values({'a': sympy.Rational(1, 2)})
        self.assertTrue(equal(first, second))


class TestHowAReducedSystemWasMadeIsNotCompared(TestCase):

    def test_the_same_equations_made_two_ways(self):
        equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
        reduced = ODETranslator(system(equations)).translate()
        restated = ODESystem.from_dict(
            {symbol: rate for symbol, rate in reduced.derivative_dict.items()
             if symbol != reduced.independent_variable},
            indep_var=reduced.independent_variable, parameters=list(reduced.parameters))
        self.assertTrue(reduced.is_reduced)
        self.assertFalse(restated.is_reduced)
        self.assertTrue(equal(reduced, restated))


class TestTheSymbolOrder(TestCase):

    def reordered(self):
        s = system()
        s.reorder_symbols(['b', 'a', 't', 'x'])
        return s

    def test_it_is_not_compared_but_is_warned_about(self):
        with self.assertWarnsRegex(UserWarning, 'different orders.*may reduce differently'):
            self.assertTrue(system() == self.reordered())

    def test_systems_in_one_order_give_no_warning(self):
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            self.assertTrue(system() == system())

    def test_unequal_systems_give_no_warning(self):
        other = self.reordered()
        other.add_constraint('a', 'b')
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            self.assertFalse(system() == other)
