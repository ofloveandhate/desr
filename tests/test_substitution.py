'''
ODESystem.subs, held to what a substitution means.

A substitution is one map applied to everything a system holds.  A rename is a bijection
of names: it keeps the number of equations, each symbol's place, and the scaling
symmetries.  What a substitution cannot do faithfully -- change a dependent variable
without the chain rule, make a parameter equal to something that moves, fix a unit by
substituting a value -- it refuses.
'''
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator
from desr.ode_system import ConflictingParameterValues


def symbols(names):
    return sympy.symbols(names)


def symmetries(system):
    return system.maximal_scaling_matrix().rank()


class TestRenamesAreBijections(TestCase):

    def test_a_renamed_dependent_keeps_its_equation_when_no_rate_mentions_it(self):
        # dx/dt = a mentions no x.  Renaming x is still a renaming: two equations before,
        # two after, and z's is x's.
        system = ODESystem.from_equations(['dx/dt = a', 'dy/dt = b*y'])
        renamed = system.subs({'x': 'z'})
        z, a = symbols('z a')
        self.assertEqual(len(renamed.dependents), 2)
        self.assertEqual(renamed.derivative_dict[z], a)
        self.assertEqual(renamed.symbols.index(z), system.symbols.index(symbols('x')))

    def test_a_conserved_dependent_survives_its_rename(self):
        system = ODESystem.from_equations(['dw/dt = 0', 'dx/dt = -k*x'])
        renamed = system.subs({'w': 'W'})
        self.assertIn(symbols('W'), renamed.dependents)
        self.assertEqual(renamed.derivative_dict[symbols('W')], 0)

    def test_a_swap_is_the_system_with_the_names_exchanged(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + y', 'dy/dt = b*x'])
        swapped = system.subs({'x': 'y', 'y': 'x'})
        x, y, a, b = symbols('x y a b')
        # By hand: the equation that was x's is now y's, written with the names exchanged.
        self.assertEqual(swapped.derivative_dict[y], -a * y + x)
        self.assertEqual(swapped.derivative_dict[x], b * y)
        self.assertEqual(len(swapped.symbols), len(system.symbols))

    def test_renaming_onto_a_kept_symbol_is_refused(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + y', 'dy/dt = b*x'])
        for to_sub in ({'x': 'y'}, {'x': 'a'}, {'x': 't'}):
            with self.subTest(to_sub=to_sub):
                with self.assertRaises(ValueError):
                    system.subs(to_sub)

    def test_a_rename_keeps_the_scaling_symmetries(self):
        system = ODESystem.from_equations(['dx/dt = -a*x*t + b', 'dy/dt = c*x - y'])
        for to_sub in ({'x': 'X'}, {'a': 'A'}, {'t': 's'}, {'x': 'y', 'y': 'x'}):
            with self.subTest(to_sub=to_sub):
                self.assertEqual(symmetries(system.subs(to_sub)), symmetries(system))


class TestANameTheSystemDoesNotHave(TestCase):
    '''
    A substitution names what it replaces.  A name the system does not have has nothing
    to replace, and a misspelt name, or one a reduction no longer makes, used to give the
    system back unchanged (#120).
    '''

    def setUp(self):
        self.system = ODESystem(equations=['dx/dt = -k_1*x*y + k_2*y',
                                           'dy/dt = k_1*x*y - k_2*y'])

    def test_a_misspelt_parameter_is_refused_by_name(self):
        with self.assertRaises(ValueError) as caught:
            self.system.subs({'K': 'k_1'})
        message = str(caught.exception)
        self.assertIn('K is not a symbol of this system', message)
        self.assertIn('k_1', message)

    def test_a_reduced_systems_name_written_without_its_underscore(self):
        reduced = ODETranslator(self.system).translate()
        name = next(str(symbol) for symbol in reduced.dependents)
        misspelt = name.replace('_', '')
        with self.assertRaises(ValueError) as caught:
            reduced.subs({misspelt: 'u'})
        self.assertIn(misspelt, str(caught.exception))
        # Spelt as the reduction spells it, it is made.
        self.assertIn(sympy.Symbol('u'), reduced.subs({name: 'u'}).symbols)

    def test_an_expression_with_one_unknown_name_in_it(self):
        with self.assertRaises(ValueError) as caught:
            self.system.subs({'k_1 + k_3': 'q'})
        self.assertIn('k_3 is not a symbol', str(caught.exception))

    def test_an_expression_in_the_systems_own_names_is_not_this_case(self):
        # Written in the system's names, it is a definition even where the equations do
        # not contain it as written.
        named = self.system.subs({'k_1 + k_2': 'q'})
        self.assertEqual(sympy.sympify('k_1 + k_2'), named.definitions[sympy.Symbol('q')])

    def test_a_defined_name_is_a_name_the_system_has(self):
        named = self.system.subs({'k_1 + k_2': 'q'})
        renamed = named.subs({'q': 'Q'})
        self.assertIn(sympy.Symbol('Q'), renamed.definitions)


class TestASubstitutionIsOneMap(TestCase):

    def test_the_order_of_the_pairs_does_not_matter(self):
        # Applied at once: a -> b and b -> c take -a*x + b to -b*x + c, whichever is
        # written first.  Applied one after the other they would not agree.
        system = ODESystem.from_equations(['dx/dt = -a*x + b'])
        x, b, c = symbols('x b c')
        for pairs in ([('b', 'c'), ('a', 'b')], [('a', 'b'), ('b', 'c')]):
            with self.subTest(pairs=pairs):
                result = system.subs(pairs)
                self.assertEqual(result.derivative_dict[x], -b * x + c)

    def test_a_rename_onto_a_name_the_same_substitution_rewrites_is_a_rename(self):
        # Applied at once, {a: b, b: c + d} puts b where a was and writes the old b out:
        # a keeps its place and its dimension under the new name.
        system = ODESystem.from_equations(['dx/dt = -a*x + b'])
        system.set_dimensions({'a': '1/time'})
        result = system.subs({'a': 'b', 'b': 'c + d'})
        x, b, c, d = symbols('x b c d')
        self.assertEqual(result.derivative_dict[x], -b * x + c + d)
        self.assertEqual(result.symbols.index(b), system.symbols.index(symbols('a')))
        self.assertIn(b, result._physical_dimensions)

    def test_one_symbol_given_two_replacements_is_refused(self):
        system = ODESystem.from_equations(['dx/dt = -a*x'])
        with self.assertRaises(ValueError):
            system.subs([('a', 'b'), ('a', 'c')])


class TestTheIndependentVariable(TestCase):

    def test_it_can_be_renamed(self):
        system = ODESystem.from_equations(['dx/dt = -a*x*t'])
        renamed = system.subs({'t': 's'})
        x, a, s = symbols('x a s')
        self.assertEqual(renamed.independent_variable, s)
        self.assertEqual(renamed.derivative_dict[x], -a * x * s)
        self.assertNotIn(s, renamed.parameters)

    def test_anything_else_involving_it_is_refused(self):
        system = ODESystem.from_equations(['dx/dt = -a*x*t'])
        for to_sub in ({'t': '2*tau'}, {'a': 'k*t'}, {'x': 't'}):
            with self.subTest(to_sub=to_sub):
                with self.assertRaises(ValueError):
                    system.subs(to_sub)

    def test_a_name_the_system_has_is_refused(self):
        # #92: `rename_indep_var('k')` made a system with two symbols called k.
        system = ODESystem.from_equations(['dx/dt = -k*t*x'])
        with self.assertRaises(ValueError):
            system.subs({'t': 'k'})

    def test_a_definition_follows_the_rename(self):
        # #92: `rename_indep_var` left the old name in a definition, and the system then
        # could not be scaled.
        system = ODESystem.from_equations(['dx/dt = -k*w'])
        system.add_definition('w := x*t')
        renamed = system.subs({'t': 'u'})
        x, u = symbols('x u')
        self.assertEqual({symbols('w'): x * u}, renamed.definitions)
        self.assertEqual(renamed.maximal_scaling_matrix().shape[1], len(renamed.symbols))

    def test_a_rename_keeps_a_parameter_nothing_mentions(self):
        # A substitution drops only what it takes out.  `m` is mentioned nowhere, and
        # renaming t, or k, says nothing about it.
        system = ODESystem(equations=['dx/dt = -k*x', 'dm/dt = 0'], parameters=['m'])
        m = symbols('m')
        for to_sub in ({'t': 's'}, {'k': 'K'}):
            with self.subTest(to_sub=to_sub):
                renamed = system.subs(to_sub)
                self.assertIn(m, renamed.parameters)
                self.assertEqual(len(system.symbols), len(renamed.symbols))

    def test_what_the_substitution_takes_out_still_goes(self):
        # The oracle can fail: a replaced symbol goes, and so does one that only the
        # replaced expression mentioned.
        system = ODESystem.from_equations(['dx/dt = -a*b*x + c'])
        a, b = symbols('a b')
        rewritten = system.subs({'a': '0'})
        self.assertNotIn(a, rewritten.symbols)
        self.assertNotIn(b, rewritten.symbols)

    def test_the_system_has_no_second_way_to_rename_it(self):
        self.assertFalse(hasattr(ODESystem, 'rename_indep_var'))


class TestConstantsStayConstant(TestCase):

    def test_a_parameter_cannot_become_an_expression_in_dependents(self):
        # b is a parameter and x moves: b -> x would assert dx/dt = 0.
        system = ODESystem.from_equations(['dx/dt = -a*x + b*y', 'dy/dt = x'])
        with self.assertRaises(ValueError):
            system.subs({'b': 'x'})

    def test_nor_through_a_constraint(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + b*y', 'dy/dt = c*x'])
        system.add_constraint('a = b*c')
        with self.assertRaises(ValueError):
            system.subs({'b': 'y'})

    def test_a_dependent_cannot_become_an_expression(self):
        # A change of dependent variable needs the chain rule: x -> 2*z would need
        # dz/dt = (1/2) dx/dt, which substituting into right-hand sides does not give.
        system = ODESystem.from_equations(['dx/dt = -a*x', 'dy/dt = x'])
        for to_sub in ({'x': '2*z'}, {'x': 'z + w'}, {'x': '0'}):
            with self.subTest(to_sub=to_sub):
                with self.assertRaises(ValueError):
                    system.subs(to_sub)

    def test_nor_on_a_reduced_system(self):
        system = ODESystem.from_equations(['dx/dt = -a*x*y + x', 'dy/dt = b*x*y - c*y'])
        reduced = ODETranslator(system).translate()
        dependent = reduced.dependents[0]
        with self.assertRaises(ValueError):
            reduced.subs({dependent: 2 * symbols('m')})


class TestNumbers(TestCase):
    '''
    A value holds in one choice of units.  dx/dt = -a*x + b has two scaling symmetries;
    with a -> 2 time can no longer be rescaled, so the substitution would have chosen the
    unit of time.  0 is unchanged by every rescaling.
    '''

    def system(self):
        return ODESystem.from_equations(['dx/dt = -a*x + b'])

    def test_a_nonzero_number_is_refused(self):
        for number in ('2', '1', '-3', '1/2'):
            with self.subTest(number=number):
                with self.assertRaises(ValueError) as caught:
                    self.system().subs({'a': number})
                self.assertIn('update_parameter_values', str(caught.exception))

    def test_the_oracle_a_value_by_substitution_would_lose_a_symmetry(self):
        # Why the refusal: the same statement made in the equations by hand.
        by_hand = ODESystem.from_equations(['dx/dt = -2*x + b'])
        self.assertEqual(symmetries(self.system()), 2)
        self.assertEqual(symmetries(by_hand), 1)
        recorded = self.system()
        recorded.update_parameter_values({'a': 2})
        self.assertEqual(symmetries(recorded), 2)

    def test_zero_is_allowed_for_a_parameter(self):
        zeroed = self.system().subs({'b': '0'})
        x, a = symbols('x a')
        self.assertEqual(zeroed.derivative_dict[x], -a * x)


class TestEverythingTheSystemHolds(TestCase):

    def test_same_dimension_requirements_survive(self):
        # Multiplying b by a pure number does not change its scaling weight, so the
        # symmetries cannot change; a rename takes the requirement along.
        system = ODESystem.from_equations(['dx/dt = -a*x + b', 'dy/dt = c*y'])
        system.require_same_dimension('a', 'c')
        a, c, A = symbols('a c A')
        self.assertEqual(symmetries(system.subs({'b': '2*b'})), symmetries(system))
        self.assertEqual(((A, c),), system.subs({'a': 'A'}).dimension_requirements)

    def test_merging_two_parameters_with_different_values_is_refused(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + b'])
        system.update_parameter_values({'a': 2, 'b': 5})
        with self.assertRaises(ConflictingParameterValues):
            system.subs({'a': 'b'})

    def test_merging_two_parameters_with_the_same_value_keeps_it(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + b'])
        system.update_parameter_values({'a': 2, 'b': 2})
        merged = system.subs({'a': 'b'})
        self.assertEqual(merged.parameter_values, {symbols('b'): 2})

    def test_a_constraint_made_false_is_refused(self):
        # a = b + 1 with a -> 0 and b -> 0 says 0 = 1.
        system = ODESystem.from_equations(['dx/dt = -a*x + b'])
        system.add_constraint('a = b + 1')
        with self.assertRaises(ValueError):
            system.subs({'a': '0', 'b': '0'})

    def test_a_constraint_made_true_is_dropped(self):
        system = ODESystem.from_equations(['dx/dt = -a*x + b*c'])
        system.add_constraint('a = b*c')
        self.assertEqual(system.subs({'a': '0', 'b': '0'}).constraints, [])

    def test_a_declared_parameter_with_a_value_is_not_dropped_by_an_unrelated_rename(self):
        # w appears in no expression: declared a parameter, its zero equation discarded.
        system = ODESystem.from_equations(['dx/dt = -a*x', 'dw/dt = 0'], parameters=['w'])
        system.update_parameter_values({'w': 3})
        renamed = system.subs({'x': 'X'})
        self.assertIn(symbols('w'), renamed.parameters)
        self.assertEqual(renamed.parameter_values[symbols('w')], 3)


class TestParameterRenamesKeepTheOrder(TestCase):

    def test_a_renamed_parameter_keeps_its_place_and_its_normalisation(self):
        # The order decides which parameters are normalised, so a rename must commute
        # with the reduction: the same parameters normalised, under their new names.
        system = ODESystem.from_equations(['dx/dt = -a*x + b*y', 'dy/dt = c*x - b*y'])
        renamed = system.subs({'a': 'A'})
        a, A = symbols('a A')
        self.assertEqual(renamed.symbols.index(A), system.symbols.index(a))
        before = ODETranslator(system).translate().normalisations
        after = ODETranslator(renamed).translate().normalisations
        self.assertEqual({(A if k == a else k): v for k, v in before.items()}, after)


class TestReducedRecords(TestCase):

    def test_every_symbol_has_a_kind_after_a_rewrite(self):
        system = ODESystem.from_equations(['dx/dt = -a*x*y + x', 'dy/dt = b*x*y - c*y'])
        reduced = ODETranslator(system).translate()
        parameter = reduced.parameters[0]
        rewritten = reduced.subs({parameter: 2 * parameter})
        self.assertEqual(set(rewritten.symbol_kinds), set(rewritten.symbols))
        # It no longer denotes the monomial it did, so it has no entry there.
        self.assertNotIn(parameter, rewritten.named_symbols)
