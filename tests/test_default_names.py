'''
One set of names for every reduction scheme, each kind counted from 1.

A column of the Hermite multiplier is an auxiliary or an invariant, and its monomial is
either in the parameters alone or involves a variable.  The four kinds are named
``kappa`` (an invariant in the parameters), ``nu`` (an invariant involving a variable),
``mu`` (an auxiliary in the parameters) and ``xi`` (an auxiliary involving a variable),
and the column a reduction takes as its clock is named after the clock.  A column is
named by the role it has in the default reduction, so no option renames it, and each kind
is numbered 1, 2, ... without gaps.

The statements are read off the monomials and the system's parameters -- what a column
*is* -- and never off how the names were made.
'''
import re
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator
from desr.chemical_reaction_network import ChemicalReactionNetwork
from desr.ode_translation import ReductionScheme

from oracles import false_equations, forget
from test_random_systems import CASES, case

S = sympy.Symbol

#: A name a reduction generates under the default naming scheme.
GENERATED = re.compile(r'^(kappa|nu|mu|xi)_(\d+)$')

#: Every setting of the general scheme's two further steps.
STEPS = [dict(normalise_parameters=normalise, rescale_clock=rescale)
         for normalise in (True, False) for rescale in (True, False)]

ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'


def expected_stem(column, monomial, r, parameters):
    ''' The stem the definition gives a column: block, then parameters or not. '''
    in_parameters = bool(monomial.free_symbols) and monomial.free_symbols <= parameters
    if column < r:
        return 'mu' if in_parameters else 'xi'
    return 'kappa' if in_parameters else 'nu'


def reductions(translator):
    ''' Every reduction the translator's own scheme offers, with the options it was run with. '''
    scheme = translator.scheme()
    if scheme == ReductionScheme.PARAMETER:
        yield {}, translator.translate_parameter()
    elif scheme == ReductionScheme.DEP_VAR:
        for normalise in (True, False):
            options = dict(normalise_parameters=normalise)
            yield options, translator.translate_dep_var(**options)
    else:
        for options in STEPS:
            yield options, translator.translate_general(**options)


class TestEveryNameSaysWhatItsColumnIs(TestCase):

    def test_over_the_random_systems(self):
        for shape, seed in CASES:
            system, translator = case(shape, seed)
            with self.subTest(shape=shape, seed=seed):
                reduced = translator.translate()
                parameters = set(system.parameters)
                originals = set(system.symbols)
                for column, (name, monomial) in enumerate(zip(
                        translator.column_names(), translator.forward_monomials())):
                    match = GENERATED.match(str(name))
                    if match:
                        self.assertEqual(
                            expected_stem(column, monomial, translator.r, parameters),
                            match.group(1), '{} = {}'.format(name, monomial))
                    elif name == reduced.independent_variable:
                        self.assertEqual(reduced.named_symbols[name], monomial)
                    else:
                        # Kept under its own name: an invariant that is that symbol.
                        self.assertIn(name, originals)
                        self.assertEqual(name, monomial)
                        self.assertGreaterEqual(column, translator.r)

    def test_the_sweep_meets_every_kind(self):
        # Otherwise a kind the sweep never meets would never be checked.
        seen = set()
        for shape, seed in CASES:
            for name in case(shape, seed)[1].column_names():
                match = GENERATED.match(str(name))
                if match:
                    seen.add(match.group(1))
        self.assertEqual({'kappa', 'nu', 'mu', 'xi'}, seen)


class TestEachKindIsNumberedFromOneWithoutGaps(TestCase):

    def assert_gapless(self, names):
        indices = {}
        for name in names:
            match = GENERATED.match(str(name))
            if match:
                indices.setdefault(match.group(1), []).append(int(match.group(2)))
        for stem, numbers in indices.items():
            self.assertEqual(list(range(1, len(numbers) + 1)), sorted(numbers), stem)

    def test_every_reduction_of_the_random_systems(self):
        for shape, seed in CASES:
            system, translator = case(shape, seed)
            for options, reduced in reductions(translator):
                with self.subTest(shape=shape, seed=seed, **options):
                    self.assert_gapless(reduced.symbols)

    def test_the_column_reports(self):
        for shape, seed in CASES:
            with self.subTest(shape=shape, seed=seed):
                self.assert_gapless(case(shape, seed)[1].column_names())

    def test_a_kept_name_uses_up_no_number(self):
        # `a` is its own invariant, so the generated invariant after it is the first.
        system = ODESystem.from_equations(['dz_1/dt = a*z_1*(1+z_1*z_2)',
                                           'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        reduced = ODETranslator(system).translate()
        self.assertEqual((S('t'), S('xi_1'), S('a'), S('nu_1')), tuple(reduced.symbols))

    def test_the_first_index_can_be_chosen(self):
        system = ODESystem.from_equations(['dx/dt = a - b*x - c*x**2'])
        reduced = ODETranslator(system, new_indices_start_at=0).translate()
        self.assertEqual((S('kappa_0'), S('tau'), S('nu_0')), tuple(reduced.symbols))


class TestAnOptionRenamesNothing(TestCase):
    '''
    A symbol a reduction keeps has the name its column has in the column reports, which
    describe the default reduction, whatever the options.
    '''

    def test_over_the_random_systems(self):
        for shape, seed in CASES:
            system, translator = case(shape, seed)
            by_monomial = dict(zip(translator.forward_monomials(),
                                   translator.column_names()))
            for options, reduced in reductions(translator):
                with self.subTest(shape=shape, seed=seed, **options):
                    clock = reduced.independent_variable
                    for name, monomial in reduced.named_symbols.items():
                        if name == clock:
                            continue
                        if monomial == system.independent_variable:
                            # An auxiliary that is `t` itself, kept beside the clock;
                            # see TestAKeptClockAuxiliary.
                            continue
                        self.assertEqual(by_monomial[monomial], name)


class TestAClockAuxiliary(TestCase):
    '''
    ``dz/dt = c*z**3``: the auxiliary block holds `t` itself.  The reduction takes it as
    the clock, which keeps the name `t`, whether or not it rescales the clock: nothing is
    rescaled, and keeping it beside the clock would be a second time.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dz/dt = c*z**3'])
        self.translator = ODETranslator(self.system)

    def test_the_premise(self):
        self.assertIn(self.system.independent_variable,
                      list(self.translator.auxiliary_monomials()))

    def test_it_is_the_clock_either_way(self):
        t = self.system.independent_variable
        for options in ({}, {'rescale_clock': False}):
            with self.subTest(**options):
                reduced = self.translator.translate_general(**options)
                self.assertEqual(t, reduced.independent_variable)
                self.assertEqual({S('xi_1'): S('z')},
                                 {name: monomial
                                  for name, monomial in reduced.named_symbols.items()
                                  if name in reduced.auxiliary_names})
                self.assertEqual([], false_equations(self.system, reduced))

    def test_the_others_keep_their_names(self):
        default = self.translator.translate().named_symbols
        kept = self.translator.translate_general(rescale_clock=False).named_symbols
        for name, monomial in default.items():
            self.assertEqual(monomial, kept[name])


class TestTheSchemesAgree(TestCase):

    def test_a_parameter_scheme_system_reduced_by_the_general_scheme(self):
        # The general scheme takes the parameter scheme's clock column as its clock, so
        # the two reductions are one reduction, and they name it alike.
        checked = 0
        for shape, seed in CASES:
            system, translator = case(shape, seed)
            if translator.scheme() != ReductionScheme.PARAMETER:
                continue
            with self.subTest(shape=shape, seed=seed):
                self.assertEqual(translator.translate_parameter().named_symbols,
                                 translator.translate_general().named_symbols)
                checked += 1
        self.assertGreater(checked, 10)

    def test_a_column_operation_renames_only_what_it_changes(self):
        # It changes what two columns are, and the column after them moves up among
        # the `nu`.  Before #117 every name changed with the scheme.
        translator = ODETranslator(ODESystem.from_equations(['dx/dt = a - b*x - c*x**2']))
        self.assertEqual({S('kappa_1'): sympy.sympify('a*c/b**2'), S('tau'): sympy.sympify('b*t'),
                          S('nu_1'): sympy.sympify('b*x/a')},
                         translator.translate().named_symbols)
        translator.multiplier_add_columns(translator.column_of('a*c/b**2'),
                                          translator.column_of('b*t'))
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        self.assertEqual({S('tau'): sympy.sympify('a*c*t/b'), S('nu_1'): sympy.sympify('b*t'),
                          S('nu_2'): sympy.sympify('b*x/a')},
                         translator.translate().named_symbols)


class TestTheColumnReportsDescribeTheReduction(TestCase):
    '''
    The names and kinds per column are those of the system `translate()` returns (#100).
    '''

    def assert_agree(self, translator):
        reduced = translator.translate()
        by_monomial = {monomial: (name, kind) for monomial, name, kind in zip(
            translator.forward_monomials(), translator.column_names(),
            translator.column_kinds())}
        for name, monomial in reduced.named_symbols.items():
            if monomial not in by_monomial:
                # The general scheme can keep its own `t` with no column of it, as in
                # Hubert & Labahn 6.6.
                self.assertEqual(reduced.independent_variable, name)
                continue
            column_name, column_kind = by_monomial[monomial]
            self.assertEqual(column_name, name)
            # An auxiliary column's kind says which block it is in; the symbol's kind
            # is the role it has.
            if column_kind != 'auxiliary':
                self.assertEqual(reduced.symbol_kinds[name], column_kind)
        # The column called 'independent' is exactly the one the reduced clock denotes,
        # from either block.
        clock = reduced.independent_variable
        self.assertEqual(
            [name for name, kind in zip(translator.column_names(),
                                        translator.column_kinds())
             if kind == 'independent'],
            [name for name, monomial in zip(translator.column_names(),
                                            translator.forward_monomials())
             if name == clock and monomial == reduced.named_symbols[clock]])

    def test_an_auxiliary_that_is_the_clock(self):
        translator = ODETranslator(ODESystem.from_equations(['dz/dt = c*z**3']))
        self.assertEqual((S('t'), S('xi_1'), S('nu_1')), translator.column_names())
        self.assertEqual(('independent', 'auxiliary', 'dependent'),
                         translator.column_kinds())
        self.assert_agree(translator)

    def test_the_reproducer_with_a_clock_invariant(self):
        system = ODESystem.from_equations(['du/dt = 2*b**2*u + 1/a**2'])
        system.reorder_symbols(['t', 'u', 'a', 'b'])
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        self.assertEqual((S('mu_1'), S('mu_2'), S('nu_1'), S('tau')),
                         translator.column_names())
        self.assertEqual(('auxiliary', 'auxiliary', 'dependent', 'independent'),
                         translator.column_kinds())
        self.assert_agree(translator)

    def test_the_reproducer_with_a_column_operation(self):
        translator = ODETranslator(ODESystem.from_equations(['dx/dt = a - b*x - c*x**2']))
        translator.multiplier_add_columns(translator.column_of('a*c/b**2'),
                                          translator.column_of('b*t'))
        self.assert_agree(translator)

    def test_over_the_random_systems(self):
        for shape, seed in CASES:
            with self.subTest(shape=shape, seed=seed):
                self.assert_agree(case(shape, seed)[1])


class TestTheDependentVariableSchemesClockColumn(TestCase):
    ''' Hubert & Labahn 6.4: the scaling leaves `t` alone, so `t` is a column of its own. '''

    EQUATIONS = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    def test_the_unit_table_pairs_each_name_with_its_column(self):
        translator = ODETranslator(ODESystem.from_equations(self.EQUATIONS))
        self.assertEqual(ReductionScheme.DEP_VAR, translator.scheme())
        rows = {row['symbol']: row['denotes'] for row in translator.unit_table()}
        self.assertEqual(dict(zip(translator.column_names(),
                                  translator.forward_monomials())), rows)
        self.assertEqual(sympy.sympify('z_1*z_2'), rows[S('nu_1')])

    def test_the_clock_column_is_named_as_the_reduced_clock(self):
        translator = ODETranslator(ODESystem.from_equations(self.EQUATIONS),
                                   naming_scheme={'independent': 's'})
        reduced = translator.translate()
        self.assertEqual(S('s'), reduced.independent_variable)
        self.assertIn(S('s'), translator.column_names())
        self.assertEqual(S('s'), translator.substitutions()[S('t')])


class TestOneClockRule(TestCase):
    '''
    The clock keeps its name exactly while it denotes the original clock, under every
    scheme; ``rename_unchanged_symbols`` is about invariants and does not touch it.
    '''

    def test_under_the_switch_every_scheme_keeps_an_unrescaled_clock(self):
        system = ODESystem.from_equations(['dx/dt = -k*x + y', 'dy/dt = x*y - y'])
        translator = ODETranslator(system, naming_scheme={'rename_unchanged_symbols': True})
        self.assertEqual(ReductionScheme.PARAMETER, translator.scheme())
        for method in ('translate_parameter', 'translate_general'):
            with self.subTest(method):
                reduced = getattr(translator, method)()
                self.assertEqual(S('t'), reduced.independent_variable)
                self.assertEqual(S('t'), reduced.named_symbols[S('t')])

    def test_a_list_of_dependents_and_a_kept_clock_column_is_refused_clearly(self):
        # Told to keep the clock column beside a clock of the same name, with a list
        # that cannot name it.
        system = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                                           'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        translator = ODETranslator(system, naming_scheme={'dependents': ['C', 'S'],
                                                          'independent': None})
        with self.assertRaises(ValueError) as caught:
            translator.translate_general(rescale_clock=False)
        self.assertIn("'dependents' as a pattern", str(caught.exception))
        # With a pattern it is the next of its kind.
        named = ODETranslator(system, naming_scheme={'dependents': 'w', 'independent': None})
        reduced = named.translate_general(rescale_clock=False)
        self.assertEqual(sympy.sympify('e_0*k_1*t'), reduced.named_symbols[S('w_3')])
        self.assertEqual([], false_equations(system, reduced))


class TestAColumnOperationThatBuildsTheClockIntoAnotherColumn(TestCase):
    '''
    Hubert & Labahn 6.4's scaling leaves `t` alone.  Adding the `t` column to the
    auxiliary puts `t` into two columns, and the dependent-variable scheme, which sets
    the clock aside, no longer applies to that multiplier; the general scheme does.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
                                                'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        self.translator = ODETranslator(self.system)
        self.assertEqual(ReductionScheme.DEP_VAR, self.translator.scheme())
        self.translator.multiplier_add_columns(self.translator.column_of('1/z_1'),
                                               self.translator.column_of('t'))

    def test_the_general_scheme_reduces_it(self):
        self.assertEqual(ReductionScheme.GENERAL, self.translator.scheme())
        reduced = self.translator.translate()
        self.assertEqual([], false_equations(self.system, reduced))
        self.assertEqual(sympy.sympify('t/z_1'), reduced.named_symbols[S('xi_1')])

    def test_the_dependent_variable_scheme_says_why_it_cannot(self):
        with self.assertRaises(ValueError) as caught:
            self.translator.translate_dep_var()
        self.assertIn('the columns involving it are t/z_1, t', str(caught.exception))


class TestAColumnOperationThatBuildsIntoTheClocksColumn(TestCase):
    '''
    #89.  The scaling of this system leaves `t` alone and `b` is an invariant, so `b*t`
    is a clock one may ask for, by adding `b`'s column into `t`'s.  `t` is then in one
    column still, but that column is not `t` alone, and setting it aside would lose `b`
    with it: the general scheme reduces this multiplier, with `b*t` as its clock.
    Negating the clock's column is the same case, with the column `1/t`.
    '''

    EQUATIONS = ['dx/dt = b*x - x*y/a', 'dy/dt = a - y', 'dz/dt = g*y - z']

    def translator_after(self, operation):
        system = ODESystem.from_equations(self.EQUATIONS)
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.DEP_VAR, translator.scheme())
        operation(translator)
        return system, translator

    def test_the_clock_b_t(self):
        system, translator = self.translator_after(
            lambda tr: tr.multiplier_add_columns(tr.column_of('t'), tr.column_of('b')))
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        reduced = translator.translate()
        self.assertEqual([], false_equations(system, reduced))
        self.assertEqual(S('tau'), reduced.independent_variable)
        self.assertEqual(sympy.sympify('b*t'), reduced.named_symbols[S('tau')])
        self.assertIn(S('b'), reduced.parameters)
        self.assertEqual(sympy.sympify('tau/b'), translator.substitutions()[S('t')])

    def test_the_clock_negated(self):
        system, translator = self.translator_after(
            lambda tr: tr.multiplier_negate_column(tr.column_of('t')))
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        self.assertEqual([], false_equations(system, translator.translate()))

    def test_the_dependent_variable_scheme_says_why_it_cannot(self):
        _, translator = self.translator_after(
            lambda tr: tr.multiplier_add_columns(tr.column_of('t'), tr.column_of('b')))
        with self.assertRaises(ValueError) as caught:
            translator.translate_dep_var()
        self.assertIn('the columns involving it are b*t', str(caught.exception))


class TestOneNameForTwoColumnsIsRefused(TestCase):
    '''
    A naming scheme can give a unit's name to something else.  The unit is not a symbol
    of the reduced system, but it is a named column, and the parameter scheme set it to 1
    by that name, which made the other symbol's equation false.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dx/dt = a - b*x - c*x**2'])

    def test_a_dependent_named_like_a_unit(self):
        with self.assertRaises(ValueError) as caught:
            ODETranslator(self.system, naming_scheme={'dependents': ['mu_1']}).translate()
        self.assertIn('mu_1', str(caught.exception))

    def test_a_clock_named_like_a_unit(self):
        with self.assertRaises(ValueError):
            ODETranslator(self.system, naming_scheme={'independent': 'mu_1'}).translate()

    def test_under_every_scheme(self):
        enzyme = ChemicalReactionNetwork.from_diagram(ENZYME_CHAIN).to_ode_system()
        translator = ODETranslator(enzyme, naming_scheme={'dependents': [
            'mu_1', 'b', 'c', 'd']})
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        with self.assertRaises(ValueError):
            translator.translate()


class TestTwoKindsCannotShareAPattern(TestCase):

    def setUp(self):
        self.system = ODESystem.from_equations(['dx/dt = a - b*x - c*x**2'])

    def test_a_default_and_a_setting(self):
        with self.assertRaises(ValueError) as caught:
            ODETranslator(self.system, naming_scheme={'auxiliaries': 'kappa'})
        message = str(caught.exception)
        self.assertIn("'parameters'", message)
        self.assertIn("'auxiliaries'", message)

    def test_a_trailing_underscore_is_the_same_pattern(self):
        # `k` and `k_` both number as `k_1`, `k_2`, ...
        with self.assertRaises(ValueError):
            ODETranslator(self.system, naming_scheme={'parameters': 'k',
                                                      'dependents': 'k_'})

    def test_set_later_too(self):
        translator = ODETranslator(self.system)
        with self.assertRaises(ValueError):
            translator.set_naming_scheme({'parameter_auxiliaries': 'xi'})

    def test_a_list_is_not_a_pattern(self):
        reduced = ODETranslator(self.system, naming_scheme={'dependents': ['kappa']}).translate()
        self.assertEqual((S('kappa_1'), S('tau'), S('kappa')), tuple(reduced.symbols))

    def test_distinct_patterns_pass(self):
        reduced = ODETranslator(self.system, naming_scheme={
            'parameters': 'p', 'dependents': 'v', 'parameter_auxiliaries': 'u',
            'auxiliaries': 'w'}).translate()
        self.assertEqual((S('p_1'), S('tau'), S('v_1')), tuple(reduced.symbols))


class TestOneSpellingForTwoQuantitiesIsRefused(TestCase):
    ''' The three cases of #94. '''

    def test_a_clock_named_like_a_unit(self):
        # The parameter scheme keeps no auxiliary, but its units are named in the
        # column reports and the unit table, and here the clock is called `mu_1`.
        system = ODESystem(equations=['dn/dmu_1 = a - b*n - c*n**2'], indep_var='mu_1')
        translator = ODETranslator(system)
        self.assertIn(S('mu_1'), translator.column_names())
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        self.assertIn('mu_1', str(caught.exception))

    def test_a_symbol_named_like_a_reduced_abbreviation(self):
        system = ODESystem(equations=['dx/dw_tilde = -k*w*x', 'dy/dw_tilde = k*w*x - m*y'],
                           indep_var='w_tilde')
        system.add_definition('w := x + y')
        with self.assertRaises(ValueError) as caught:
            ODETranslator(system).translate()
        self.assertIn('w_tilde', str(caught.exception))

    def test_two_symbols_with_one_name(self):
        with self.assertRaises(ValueError) as caught:
            ODESystem(equations=['dx/ds = -k*s*x'], indep_var=S('s', positive=True))
        self.assertIn('positive=True', str(caught.exception))

    def test_two_symbols_with_one_name_added_later(self):
        system = ODESystem.from_equations(['dx/dt = -k*x + c'])
        with self.assertRaises(ValueError):
            system.update_initial_conditions({S('x'): S('k', positive=True)})
        self.assertEqual((S('c'), S('k')), system.parameters)
        self.assertEqual({}, dict(system.initial_conditions))

    def test_one_spelling_for_one_quantity_passes(self):
        # A name a reduction gives a symbol it denotes is not a clash: reducing a reduced
        # system is how that arises.
        reduced = ODETranslator(ODESystem.from_equations(['dx/dt = a - b*x - c*x**2'])).translate()
        again = ODETranslator(forget(reduced)).translate()
        self.assertEqual(set(reduced.symbols), set(again.symbols))


class TestReducingAReducedSystemChangesNothing(TestCase):
    '''
    Idempotence: every symbol of the second reduction denotes itself, the symbols are
    the same, and so are the equations.
    '''

    def assert_fixed_point(self, first):
        second = ODETranslator(forget(first)).translate()
        self.assertEqual({symbol: symbol for symbol in second.symbols},
                         dict(second.named_symbols))
        self.assertEqual(set(first.symbols), set(second.symbols))
        for symbol, rate in first.derivative_dict.items():
            self.assertEqual(0, sympy.simplify(second.derivative_dict[symbol] - rate))

    def test_the_enzyme_chain_which_keeps_an_auxiliary(self):
        enzyme = ChemicalReactionNetwork.from_diagram(ENZYME_CHAIN).to_ode_system()
        first = ODETranslator(enzyme).translate()
        self.assertEqual((S('xi_1'),), first.auxiliary_names)
        self.assert_fixed_point(first)

    def test_over_the_random_systems(self):
        several = 0
        for shape, seed in CASES:
            system, translator = case(shape, seed)
            with self.subTest(shape=shape, seed=seed):
                first = translator.translate()
                several += len(first.auxiliary_names) > 1
                self.assert_fixed_point(first)
        # The sweep reaches reductions that keep more than one auxiliary, whose order is
        # the one thing a second reduction could get wrong.
        self.assertGreater(several, 5)
