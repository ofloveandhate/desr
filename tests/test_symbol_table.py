'''
`ODESystem.symbol_table()`: one row per symbol, with kind, role and being an auxiliary as
separate columns (#135).

A kind is relative to the system.  A role, scaled or scale-invariant, is relative to a
scaling: an original system's maximal one, or the one a reduction used.  Being an auxiliary
is relative to a reduction.  The partitions are rules the table satisfies, each a test
here.
'''
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator
from desr.chemical_reaction_network import ChemicalReactionNetwork
from desr.sympy_helper import monomial_to_powers

MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                    'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
PREY_PREDATOR = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
HL64 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']
HL66 = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']
WITH_ZERO_RATE = ['dx/dt = a*x - b*w', 'dw/dt = 0']

OPTIONS = [{}, {'normalise_parameters': False}, {'rescale_clock': False},
           {'include_auxiliaries': False}]


def originals():
    return {'Michaelis-Menten': ODESystem.from_equations(MICHAELIS_MENTEN),
            'prey-predator': ODESystem.from_equations(PREY_PREDATOR),
            'HL 6.4': ODESystem.from_equations(HL64),
            'HL 6.6': ODESystem.from_equations(HL66),
            'a zero rate': ODESystem.from_equations(WITH_ZERO_RATE),
            'a catalyst': ChemicalReactionNetwork.from_diagram(
                'E + S -> E + P').to_ode_system()}


def reductions():
    for label, system in originals().items():
        for options in OPTIONS:
            yield label, options, system, ODETranslator(system).translate(**options)
    system = ODESystem.from_equations(MICHAELIS_MENTEN)
    concentration = system.maximal_scaling_matrix()[1:, :]
    yield ('Michaelis-Menten, concentration only', {}, system,
           ODETranslator(system, scaling_matrix=concentration).translate())


def every_table():
    for label, system in originals().items():
        yield label, system.symbol_table()
    for label, options, _, reduced in reductions():
        yield '{} {}'.format(label, options), reduced.symbol_table()


def moved_by(matrix, symbols, monomial):
    ''' A e != 0, for `monomial` written over `symbols`. '''
    exponents = sympy.Matrix(monomial_to_powers(monomial, list(symbols)))
    return not (matrix * exponents).is_zero_matrix


class TestTheRulesTheTableSatisfies(TestCase):

    def test_every_row_has_exactly_one_kind(self):
        for label, table in every_table():
            for row in table:
                with self.subTest(table=label, symbol=str(row['symbol'])):
                    self.assertEqual(1, [row['is_parameter'], row['is_independent'],
                                         row['is_dependent']].count(True))

    def test_an_auxiliary_is_never_scale_invariant(self):
        # A V = [H 0] with H square and nonsingular, so every auxiliary column is moved.
        for label, table in every_table():
            for row in table:
                if row['is_auxiliary']:
                    with self.subTest(table=label, symbol=str(row['symbol'])):
                        self.assertIs(False, row['is_scale_invariant'])

    def test_the_rate_is_unknown_exactly_for_the_parameters(self):
        for label, table in every_table():
            for row in table:
                with self.subTest(table=label, symbol=str(row['symbol'])):
                    self.assertEqual(row['is_parameter'], row['is_rate_zero'] is None)
                    if row['is_independent']:
                        self.assertIs(False, row['is_rate_zero'])

    def test_scale_invariant_exactly_when_the_dimension_is_1(self):
        for label, table in every_table():
            for row in table:
                with self.subTest(table=label, symbol=str(row['symbol'])):
                    self.assertEqual(row['is_scale_invariant'], row['dimension'] == 1)

    def test_every_row_has_the_same_keys_in_the_same_order(self):
        # What pandas.DataFrame takes as records: one column per key.
        for label, table in every_table():
            with self.subTest(table=label):
                self.assertEqual(1, len({tuple(row) for row in table}))
        for label, options, system, _ in reductions():
            with self.subTest(dimension_table=label, **options):
                translator = ODETranslator(system)
                table = translator.dimension_table()
                self.assertEqual(1, len({tuple(row) for row in table}))

    def test_one_row_per_symbol_in_symbol_order(self):
        for label, system in originals().items():
            with self.subTest(system=label):
                self.assertEqual(system.symbols,
                                 tuple(row['symbol'] for row in system.symbol_table()))


class TestAnOriginalSystem(TestCase):

    def test_the_role_is_read_from_the_maximal_scaling(self):
        for label, system in originals().items():
            matrix = system.maximal_scaling_matrix()
            for row in system.symbol_table():
                with self.subTest(system=label, symbol=str(row['symbol'])):
                    self.assertEqual(not moved_by(matrix, system.symbols, row['symbol']),
                                     row['is_scale_invariant'])

    def test_nothing_is_an_auxiliary_and_nothing_stands_for_a_monomial(self):
        for label, system in originals().items():
            for row in system.symbol_table():
                with self.subTest(system=label, symbol=str(row['symbol'])):
                    self.assertIs(False, row['is_auxiliary'])
                    self.assertIsNone(row['monomial'])

    def test_a_symbol_no_scaling_moves_is_scale_invariant(self):
        # In dx/dt = k*x*(1 - x), the term 1 - x fixes the scale of x.  Time and k can
        # still be scaled together.  So x is scale-invariant and t and k are scaled.
        system = ODESystem.from_equations(['dx/dt = k*x*(1 - x)'])
        rows = {str(row['symbol']): row for row in system.symbol_table()}
        self.assertIs(True, rows['x']['is_scale_invariant'])
        self.assertIs(False, rows['t']['is_scale_invariant'])
        self.assertIs(False, rows['k']['is_scale_invariant'])


class TestAReducedSystem(TestCase):

    def test_the_role_is_read_from_the_scaling_the_reduction_used(self):
        for label, options, system, reduced in reductions():
            matrix = reduced.reduction_scaling_matrix
            for row in reduced.symbol_table():
                with self.subTest(reduction=label, **options, symbol=str(row['symbol'])):
                    self.assertEqual(not moved_by(matrix, system.symbols, row['monomial']),
                                     row['is_scale_invariant'])

    def test_every_symbol_of_a_parameter_reduction_is_scale_invariant(self):
        # Every symbol of the parameter scheme's reduction is an invariant: its clock is
        # an invariant too.
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        reduced = ODETranslator(system).translate()
        self.assertEqual(reduced.symbols, reduced.scale_invariant_symbols)
        self.assertEqual((), reduced.scaled_symbols)

    def test_the_general_scheme_keeps_a_scaled_clock_that_is_not_an_auxiliary(self):
        reduced = ODETranslator(ODESystem.from_equations(HL66)).translate()
        clock = next(row for row in reduced.symbol_table() if row['is_independent'])
        self.assertEqual(sympy.Symbol('t'), clock['symbol'])
        self.assertIs(False, clock['is_scale_invariant'])
        self.assertIs(False, clock['is_auxiliary'])

    def test_the_kind_follows_the_monomial(self):
        # A reduced symbol other than the clock is a parameter exactly when its monomial
        # is in the original parameters alone.
        for label, options, system, reduced in reductions():
            parameters = set(system.parameters)
            for row in reduced.symbol_table():
                if row['is_independent']:
                    continue
                with self.subTest(reduction=label, **options, symbol=str(row['symbol'])):
                    self.assertEqual(row['monomial'].free_symbols <= parameters,
                                     row['is_parameter'])

    def test_the_auxiliaries_are_the_ones_recorded(self):
        for label, options, _, reduced in reductions():
            with self.subTest(reduction=label, **options):
                self.assertEqual(reduced.auxiliary_names,
                                 tuple(row['symbol'] for row in reduced.symbol_table()
                                       if row['is_auxiliary']))

    def test_a_partial_scaling_gives_structural_dimensions(self):
        # A declared name names a direction of the original's whole scaling.  The
        # concentration scaling alone has no time direction, so `[t] = time` cannot hold
        # under it.
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        system.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        whole = ODETranslator(system).translate_general(normalise_parameters=False)
        dimensions = {str(row['symbol']): row['dimension'] for row in whole.symbol_table()}
        self.assertEqual({'mu_1': sympy.Symbol('time'), 'mu_2': sympy.Symbol('concentration')},
                         {name: dimensions[name] for name in ('mu_1', 'mu_2')})

        concentration = system.maximal_scaling_matrix()[1:, :]
        partial = ODETranslator(system, scaling_matrix=concentration).translate_general(
            normalise_parameters=False)
        auxiliary = next(row for row in partial.symbol_table() if row['is_auxiliary'])
        self.assertNotIn(sympy.Symbol('concentration'), auxiliary['dimension'].free_symbols)
        self.assertNotEqual(1, auxiliary['dimension'])
        for row in partial.symbol_table():
            if not row['is_auxiliary']:
                with self.subTest(symbol=str(row['symbol'])):
                    self.assertEqual(1, row['dimension'])

    def test_a_reduction_without_a_record_has_no_roles(self):
        reduced = ODETranslator(ODESystem.from_equations(HL66)).translate()
        by_hand = ODESystem._from_variables(reduced.symbols, reduced.derivatives,
                                            is_reduced=True)
        for row in by_hand.symbol_table():
            with self.subTest(symbol=str(row['symbol'])):
                self.assertIsNone(row['is_scale_invariant'])
                self.assertIsNone(row['dimension'])
                self.assertIsNone(row['monomial'])


class TestTheStatedFacts(TestCase):

    def test_the_initial_values_pair_up(self):
        system = ODESystem.from_equations(['dx/dt = -k*x', 'dy/dt = k*x'])
        system.update_initial_conditions({'x': 'a', 'y': 'a'})
        rows = {str(row['symbol']): row for row in system.symbol_table()}
        self.assertEqual(sympy.Symbol('a'), rows['x']['initial_value'])
        self.assertEqual(sympy.Symbol('a'), rows['y']['initial_value'])
        self.assertEqual((sympy.Symbol('x'), sympy.Symbol('y')), rows['a']['initial_value_of'])
        self.assertEqual((), rows['k']['initial_value_of'])
        self.assertIsNone(rows['k']['initial_value'])

    def test_the_initial_values_pair_up_after_a_reduction(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        system.update_initial_conditions({'s': 's_0', 'c': 'c_0'})
        reduced = ODETranslator(system).translate()
        rows = {row['symbol']: row for row in reduced.symbol_table()}
        for variable, start in reduced.initial_conditions.items():
            with self.subTest(variable=str(variable)):
                self.assertEqual(start, rows[variable]['initial_value'])
                self.assertIn(variable, rows[start]['initial_value_of'])

    def test_a_value_and_a_definition(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        system.add_definition('K_m := (k_m1 + k_2)/k_1')
        system.update_parameter_values({'k_2': 0.4})
        rows = {str(row['symbol']): row for row in system.symbol_table()}
        self.assertEqual(sympy.Float(0.4), rows['k_2']['value'])
        self.assertIsNone(rows['k_1']['value'])
        self.assertEqual(sympy.sympify('(k_m1 + k_2)/k_1'), rows['K_m']['definition'])
        self.assertIsNone(rows['k_1']['definition'])

    def test_a_zero_rate_is_a_dependent_with_rate_zero(self):
        system = ODESystem.from_equations(WITH_ZERO_RATE)
        rows = {str(row['symbol']): row for row in system.symbol_table()}
        self.assertIs(True, rows['w']['is_rate_zero'])
        self.assertIs(False, rows['x']['is_rate_zero'])
        self.assertEqual(system.rate_zero_dependents,
                         tuple(row['symbol'] for row in system.symbol_table()
                               if row['is_rate_zero']))


class TestTheFilters(TestCase):

    def test_scaled_and_scale_invariant_split_the_symbols_with_a_role(self):
        for label, system in originals().items():
            with self.subTest(system=label):
                with_a_role = [row['symbol'] for row in system.symbol_table()
                               if row['is_scale_invariant'] is not None]
                self.assertEqual(set(with_a_role),
                                 set(system.scaled_symbols) | set(system.scale_invariant_symbols))
                self.assertEqual(set(), set(system.scaled_symbols)
                                 & set(system.scale_invariant_symbols))

    def test_the_concentration_scaling_leaves_the_rate_constants_of_time_alone(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        concentration = system.maximal_scaling_matrix()[1:, :]
        reduced = ODETranslator(system, scaling_matrix=concentration).translate()
        for name in ('k_2', 'k_m1', 't'):
            with self.subTest(symbol=name):
                self.assertIn(sympy.Symbol(name), reduced.scale_invariant_symbols)
                self.assertIn(sympy.Symbol(name), system.scaled_symbols)
