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


class TestTheReductionStatesTheDefinitions(TestCase):
    '''
    A reduction states each definition again in its own symbols, and under the parameter
    scheme writes the reduced equations with the reduced abbreviations.
    '''

    SYSTEM = ['dx/dt = k*a - c*x*w', 'dy/dt = c*x*w - d*y', 'w := e - x - y']
    BY_HAND = ['dx/dt = k*a - c*x*(e - x - y)', 'dy/dt = c*x*(e - x - y) - d*y']

    def reduction(self, lines=None, naming_scheme=None):
        system = ODESystem.from_equations(lines or self.SYSTEM)
        translator = ODETranslator(system, naming_scheme=naming_scheme)
        return system, translator, translator.translate()

    def test_the_oracle_this_is_the_parameter_scheme(self):
        _, translator, _ = self.reduction()
        self.assertEqual(translator.scheme().name, 'PARAMETER')

    def test_an_abbreviation_is_stated_in_the_reduction_s_units(self):
        # Written back in the original symbols, the reduced abbreviation is the original
        # one divided by a monomial in the parameters: the same quantity in other units.
        system, _, reduced = self.reduction()
        w_tilde = sympy.Symbol('w_tilde')
        self.assertIn(w_tilde, reduced.definitions)
        back = reduced.definitions[w_tilde].subs(reduced.named_symbols, simultaneous=True)
        unit = sympy.simplify(system.definitions[sympy.Symbol('w')] / back)
        self.assertFalse(unit.free_symbols & set(system.variables))
        self.assertNotEqual(unit, 0)

    def test_the_equations_are_written_with_it_and_are_the_ones_by_hand(self):
        _, _, reduced = self.reduction()
        by_hand = ODETranslator(ODESystem.from_equations(self.BY_HAND)).translate()
        self.assertTrue(any(rate.has(sympy.Symbol('w_tilde'))
                            for rate in reduced.derivatives if rate is not None))
        self.assertTrue(same_equations(reduced, by_hand))

    def test_the_suffix_is_the_naming_scheme_s(self):
        _, _, reduced = self.reduction(naming_scheme={'definitions': '_hat'})
        self.assertIn(sympy.Symbol('w_hat'), reduced.definitions)

    def test_a_defined_parameter_becomes_a_reduced_definition(self):
        # dx/dt = (a + b) x + b with c := a + b: the parameter scheme carried this as the
        # relation kappa1 == kappa0 + 1, and it is a definition of kappa1.
        system = ODESystem.from_equations(['dx/dt = (a + b)*x + b', 'c := a + b'])
        reduced = ODETranslator(system).translate()
        self.assertEqual(reduced.constraints, [])
        (name, expression), = reduced.definitions.items()
        back = (name - expression).subs(reduced.named_symbols, simultaneous=True)
        self.assertEqual(sympy.simplify(back.subs(sympy.Symbol('c'), sympy.sympify('a + b'))),
                         0)

    def test_under_the_general_scheme_the_definitions_are_stated_and_the_equations_true(self):
        from oracles import false_equations
        lines = ['dx/dt = x*w/t', 'dy/dt = y/t', 'w := x/y']
        system, translator, reduced = self.reduction(lines)
        self.assertNotEqual(translator.scheme().name, 'PARAMETER')
        self.assertTrue(reduced.definitions)
        self.assertEqual([], false_equations(system, reduced))


class TestADefinitionTurnedRound(TestCase):
    '''
    Substituting for a symbol a defined parameter is written in, in terms of the defined
    parameter, makes that parameter the one the other is written in: the definition is
    then a relation among parameters, a constraint, or nothing if it has become true.
    '''

    def system(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + b*x', 'dy/dt = s*y'])
        system.add_definition('e := a/(b + 1)')
        return system

    def test_it_becomes_a_constraint(self):
        turned = self.system().subs({'a': 'e*(s + 1)'})
        e, s, b = sympy.symbols('e s b')
        self.assertEqual(turned.definitions, {})
        self.assertEqual(len(turned.constraints), 1)
        (relation,) = turned.constraints
        self.assertEqual(sympy.simplify(relation.lhs - relation.rhs - (e - e * (s + 1) / (b + 1))),
                         0)

    def test_it_goes_when_it_has_become_true(self):
        turned = self.system().subs({'a': 'e*(b + 1)'})
        self.assertEqual(turned.definitions, {})
        self.assertEqual(turned.constraints, [])


class TestAConstraintThatAlwaysHolds(TestCase):
    '''
    A relation that holds whatever its symbols are says nothing about the model, so it
    narrows no symmetry and is not kept, whether it is stated so or a substitution makes
    it so.  The check is algebraic: k/(s(k + 1)) + 1/(s(k + 1)) is 1/s, though sympy does
    not see it on construction.
    '''

    def system(self):
        return ODESystem.from_equations(['dx/dt = -a*x + b*x'])

    def test_a_substitution_that_makes_a_constraint_hold_drops_it(self):
        system = self.system()
        system.add_constraint('a = b')
        made_true = system.subs({'a': 'k/(s*(k + 1)) + 1/(s*(k + 1))', 'b': '1/s'})
        self.assertEqual(made_true.constraints, [])

    def test_the_oracle_can_fail(self):
        system = self.system()
        system.add_constraint('a = b')
        still_says_something = system.subs({'a': 'k/(s*(k + 1))', 'b': '1/s'})
        self.assertEqual(len(still_says_something.constraints), 1)

    def test_a_constraint_stated_as_an_identity_is_not_kept(self):
        for lhs, rhs in [('a', 'a'), ('a*(b + 1)', 'a*b + a')]:
            with self.subTest(constraint='{} = {}'.format(lhs, rhs)):
                system = self.system()
                system.add_constraint(lhs, rhs)
                self.assertEqual(system.constraints, [])
                self.assertEqual(ODETranslator(system).num_scaling_symmetries,
                                 ODETranslator(self.system()).num_scaling_symmetries)

    def test_a_constraint_that_never_holds_is_refused(self):
        with self.assertRaisesRegex(ValueError, 'never holds'):
            self.system().add_constraint('a', 'a + 1')


class TestReplacingADefinedName(TestCase):
    '''A defined name may be replaced by what its definition becomes, and nothing else.'''

    def system(self):
        system = ODESystem.from_equations(['dx/dt = -c0*x + c1*x'])
        system.add_definition('c0 := c1 + 1')
        return system

    def test_by_what_its_definition_becomes(self):
        replaced = self.system().subs({'c0': 'sigma + 1', 'c1': 'sigma'})
        x, sigma = sympy.symbols('x sigma')
        self.assertEqual(replaced.definitions, {})
        self.assertEqual(sympy.expand(replaced.derivative_dict[x]), sympy.expand(-x))

    def test_by_anything_else_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.system().subs({'c0': 'sigma + 2', 'c1': 'sigma'})
        self.assertIn('contradict', str(caught.exception))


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
