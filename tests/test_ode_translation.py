from unittest import TestCase

import sympy

from desr.chemical_reaction_network import ChemicalReactionNetwork
from desr.ode_system import ConflictingParameterValues, ODESystem
from desr.ode_translation import ODETranslator, ReductionScheme, scale_action
from desr.matrix_normal_forms import smith_normal_form
from desr.sympy_helper import monomial_to_powers, sympify_expression


class TestODETranslatorTraps(TestCase):
    ''' Things that used to fail silently, or somewhere other than where the mistake was. '''

    def test_non_unimodular_multiplier_is_refused_at_construction(self):
        system = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K) - h'])
        doubled = ODETranslator(system).herm_mult
        doubled[:, 2] = 2 * doubled[:, 2]
        self.assertEqual(2, abs(doubled.det()))
        with self.assertRaises(ValueError) as caught:
            ODETranslator(system, hermite_multiplier=doubled)
        self.assertIn('not unimodular', str(caught.exception))
        self.assertIn('roots of degree 2', str(caught.exception))

    def test_a_conserved_variable_does_not_depend_on_its_name(self):
        # A catalyst gets a derivative of identically zero straight from the stoichiometry.
        # That expression has no monomials, so it used to contribute a 0x0 block to the
        # exponent matrix; sympy's hstack absorbs such a block on the left but raises on
        # the right, so the same network reduced or crashed according to where the catalyst
        # fell in the variable ordering -- that is, according to what it was called.
        scalings = {}
        for catalyst in ('e', 'z'):
            network = ChemicalReactionNetwork.from_diagram(
                'x + {c} -> y + {c}'.format(c=catalyst))
            system = network.to_ode_system()
            self.assertEqual(system.derivative_dict[sympy.Symbol(catalyst)],
                             sympy.sympify(0))
            scalings[catalyst] = (list(system.symbols), system.maximal_scaling_matrix())

        # The two differ only by the name of the catalyst, so permuting the columns of one
        # into the other's variable order must give the same scaling action.
        first_variables, first = scalings['e']
        other_variables, other = scalings['z']
        renamed = [sympy.Symbol('z') if v == sympy.Symbol('e') else v
                   for v in first_variables]
        order = [other_variables.index(v) for v in renamed]
        permuted = other[:, order]
        self.assertEqual(first.rref()[0], permuted.rref()[0])

    def test_invariant_constant_that_cancels_is_still_a_variable(self):
        # Hubert & Labahn 6.6, with initial-condition constants adjoined so that each z_i0
        # scales like its z_i.  kappa_1 = t_0*z10**3 is the reduced initial time: it appears
        # in no right-hand side, but it is one of the n - r coordinates of the reduced
        # system, and substitutions() names it.  Building the reduced
        # system from the symbols surviving into the equations used to lose it.
        eq1 = 'dz_1/dt = z_1/t * (-2/3 + 1/3 *z_1**5 *z_2 )'
        eq2 = 'dz_2/dt = z_2/t * ( 10/3 - 2/3 *z_1**5 *z_2 + z_1**2*z_2/t )'
        system = ODESystem.from_equations([eq1, eq2])
        t0, z10, z20 = sympy.symbols('t_0 z10 z20')
        extended = ODESystem._from_variables(list(system.symbols) + [t0, z10, z20],
                             list(system.derivatives) + [None, None, None],
                             indep_var=system.indep_var)
        # Parameters, then the independent variable, then the dependents.  The scaling
        # matrix below is unchanged by the move because its pattern repeats with period 3.
        extended.reorder_symbols(['t_0', 'z10', 'z20', 't', 'z_1', 'z_2'])
        # Each constant is a starting value, measured in the unit of its variable.
        extended.require_same_dimension('t_0', 't')
        extended.require_same_dimension('z10', 'z_1')
        extended.require_same_dimension('z20', 'z_2')
        translator = ODETranslator(extended)
        # The one symmetry: t, z_1, z_2 scale as 3, -1, 5, and each constant as its variable.
        self.assertEqual(1, translator.r)
        self.assertIn(translator.scaling_matrix,
                      (sympy.Matrix([[3, -1, 5, 3, -1, 5]]), -sympy.Matrix([[3, -1, 5, 3, -1, 5]])))
        reduced = translator.translate()

        self.assertEqual(len(reduced.symbols),
                         len(extended.symbols) - translator.r)
        # Every symbol the substitutions mention must exist in the reduced system.
        mentioned = set()
        for value in translator.substitutions().values():
            mentioned |= value.free_symbols
        self.assertFalse(mentioned - set(reduced.symbols))

    def test_rational_section_returns_its_result(self):
        equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
        system = ODESystem.from_equations(equations)
        translator = ODETranslator(system)
        section = translator.rational_section()
        self.assertIsNotNone(section)
        self.assertEqual(section.shape, (1, translator.r))

    def test_reverse_translate_parameter_reads_values_in_column_order(self):
        # Hubert & Labahn's predator-prey, ordered as the paper normalises it.  The reverse
        # map is the inverse multiplier, so it takes values in the multiplier's column
        # order: the auxiliaries, then the invariants as forward_monomials lists them.
        system = ODESystem.from_equations(['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                                           'dp/dt = s*p*(1 - h*p / n)'])
        system.reorder_symbols(['K', 'h', 'r', 'd', 'k', 's', 't', 'n', 'p'])
        translator = ODETranslator(system, naming_scheme={
            'parameters': 'c', 'independent': 't', 'dependents': ['n', 'p']})
        self.assertEqual(translator.scheme(), ReductionScheme.PARAMETER)

        # Fed the forward monomials, it gives back the original symbols: V times V^-1.
        recovered = translator.reverse_translate_parameter(translator.forward_monomials())
        self.assertEqual([sympy.simplify(value) for value in recovered],
                         list(system.symbols))

        # With every auxiliary 1, it is what substitutions() says each symbol is.
        auxiliaries = sympy.symbols('x_1:{}'.format(translator.r + 1))
        reduced = list(auxiliaries) + list(sympy.symbols('c_1 c_2 c_3 t n p'))
        values = translator.reverse_translate_parameter(reduced)
        ones = {x: 1 for x in auxiliaries}
        substitutions = translator.substitutions()
        for symbol, value in zip(system.symbols, values):
            with self.subTest(symbol=symbol):
                self.assertEqual(sympy.simplify(value.subs(ones) - substitutions[symbol]), 0)

    def test_reverse_translate_dispatches_by_scheme(self):
        hl_6_4 = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
                                           'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        translator = ODETranslator(hl_6_4, scaling_matrix=sympy.Matrix([[0, 1, -1]]),
                                     hermite_multiplier=sympy.Matrix([[0, 1, 0],
                                                                      [1, 0, 1],
                                                                      [0, 0, 1]]))
        t, x0, y0 = sympy.symbols('t x_0 y_0')
        self.assertEqual(translator.reverse_translate((x0, y0)), (x0, y0 / x0))
        self.assertEqual(translator.reverse_translate((x0, t, y0)), (t, x0, y0 / x0))
        # The general branch checks its inputs are genuine solutions, so use the exact one.
        hl_6_6 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
            'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        general = ODETranslator(hl_6_6, scaling_matrix=sympy.Matrix([[3, -1, 5]]),
                                 hermite_multiplier=sympy.Matrix([[1, 1, -1],
                                                                  [2, 3, 2],
                                                                  [0, 0, 1]]))
        exact = (t,
                 sympy.sympify('c_3/(t**(1/3)*(ln(t-c_1)-ln(t)+c_2)**(2/3))'),
                 sympy.sympify('c_1/(t*(ln(t-c_1)-ln(t)+c_2))'),
                 sympy.sympify('t/(c_1 - t)'))
        self.assertEqual(general.reverse_translate(exact),
                         general.reverse_translate_general(exact))

    MM = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
          'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    HL_6_6 = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
              'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']

    def test_reverse_translate_reverses_the_parameter_scheme(self):
        translator = ODETranslator(ODESystem.from_equations(self.MM))
        self.assertEqual(ReductionScheme.PARAMETER, translator.scheme())
        names = translator.column_names()
        self.assertEqual(translator.reverse_translate(names),
                         tuple(translator.reverse_translate_parameter(names)))
        # Going out and coming back is the identity.
        back = translator.reverse_translate(translator.forward_monomials())
        self.assertEqual([sympy.simplify(value) for value in back],
                         list(translator.symbols_domain))

    def test_a_count_another_scheme_takes_is_refused_by_this_one(self):
        # The count does not choose the scheme: a number of values some other scheme's
        # reverse takes is refused, and the message names the translator's own scheme.
        for equations, scheme, wrong in ((self.MM, 'parameter', (-1, 1)),
                                         (self.HL_6_6, 'general', (-1, 0))):
            translator = ODETranslator(ODESystem.from_equations(equations))
            n = translator.scaling_matrix.cols
            for offset in wrong:
                with self.subTest(scheme=scheme, count=n + offset):
                    values = sympy.symbols('v_1:{}'.format(n + offset + 1))
                    with self.assertRaises(ValueError) as caught:
                        translator.reverse_translate(values)
                    message = str(caught.exception)
                    self.assertIn('the {} scheme'.format(scheme), message)
                    self.assertNotIn('dependent-variable', message)


class TestATranslatorIsBuiltFromItsSystem(TestCase):
    '''
    A translator is the reduction of one system.  It is built from that system, holds a
    copy of it, and no method takes another.
    '''

    PREDATOR_PREY = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                     'dp/dt = s*p*(1 - h*p / n)']
    HL_6_4 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    def test_no_public_method_takes_a_system(self):
        import inspect
        offenders = [name for name, method in inspect.getmembers(ODETranslator,
                                                                 inspect.isfunction)
                     if not name.startswith('_')
                     and 'system' in inspect.signature(method).parameters]
        self.assertEqual([], offenders)
        self.assertFalse(hasattr(ODETranslator, 'from_ode_system'))

    def test_the_constructor_takes_a_system_and_not_a_matrix(self):
        system = ODESystem.from_equations(self.PREDATOR_PREY)
        with self.assertRaises(TypeError) as caught:
            ODETranslator(system.maximal_scaling_matrix())
        self.assertIn('ODETranslator(system', str(caught.exception))

    def test_changing_the_system_afterwards_changes_nothing(self):
        # The translator holds a copy, taken when it was built.  Reordering the system
        # afterwards used to re-point every column; now it cannot reach the translator.
        system = ODESystem.from_equations(self.PREDATOR_PREY)
        translator = ODETranslator(system)
        before = translator.translate()
        system.reorder_symbols(['K', 'h', 'r', 'd', 'k', 's', 't', 'n', 'p'])
        self.assertEqual(before, translator.translate())
        self.assertNotEqual(tuple(system.symbols), tuple(translator.system.symbols))

    def test_a_scaling_matrix_of_ones_own(self):
        system = ODESystem.from_equations(self.PREDATOR_PREY)
        maximal = system.maximal_scaling_matrix()
        # The maximal matrix, given, is the default.
        self.assertEqual(ODETranslator(system).translate(),
                         ODETranslator(system, scaling_matrix=maximal).translate())
        # One row of it is a scaling too, by fewer symmetries.
        one = ODETranslator(system, scaling_matrix=maximal[:1, :])
        self.assertEqual(1, one.r)
        # A matrix for some other number of symbols is refused.
        with self.assertRaises(ValueError) as caught:
            ODETranslator(system, scaling_matrix=maximal[:, :-2])
        self.assertIn('needs one column for each symbol', str(caught.exception))

    def test_a_system_passed_where_one_used_to_go_is_refused(self):
        # The options are keyword-only, so a system in the old first place is refused
        # rather than read as a flag and ignored.
        system = ODESystem.from_equations(self.PREDATOR_PREY)
        translator = ODETranslator(system)
        for method in (translator.translate, translator.translate_general,
                       translator.translate_dep_var, translator.translate_parameter,
                       translator.isolate_clock):
            with self.subTest(method=method.__name__):
                with self.assertRaises(TypeError):
                    method(system)

    def test_a_scaling_written_without_the_independent_variable(self):
        # Hubert & Labahn write example 6.4's scaling as [1, -1] on (z1, z2).  It does not
        # act on t, so it is the scaling with a zero column there.
        system = ODESystem.from_equations(self.HL_6_4)
        short = ODETranslator(system, scaling_matrix=sympy.Matrix([[1, -1]]))
        column = sympy.zeros(1, 1)
        full = sympy.Matrix([[1, -1]]).col_insert(system.independent_variable_index, column)
        self.assertEqual(full, short.scaling_matrix)
        self.assertEqual(ODETranslator(system, scaling_matrix=full).invariant_monomials(),
                         short.invariant_monomials())
        # Its dependent-variable multiplier is the short matrix's own normal multiplier,
        # so the short form chooses the auxiliaries and invariants it would on its own.
        alone = ODETranslator._from_matrix(sympy.Matrix([[1, -1]]))
        self.assertEqual(alone.herm_mult,
                         short.dep_var_herm_mult())
        # A plain list is a matrix too, and a multiplier for the wrong width is refused.
        self.assertEqual(short.scaling_matrix,
                         ODETranslator(system, scaling_matrix=[[1, -1]]).scaling_matrix)
        with self.assertRaises(ValueError) as caught:
            ODETranslator(system, scaling_matrix=[[1, -1]], hermite_multiplier=sympy.eye(3))
        self.assertIn('2 by 2', str(caught.exception))


class TestColumnLookup(TestCase):
    '''
    The column numbers a reduction depends on, derived rather than hardcoded.

    They stay numbers -- the author reports them in the paper -- but where each one came
    from is now in the code that uses it, instead of being a magic constant.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        self.translator = ODETranslator(self.system)

    def test_the_index_is_an_int(self):
        ''' Reportable, and what the multiplier operations take. '''
        column = self.translator.column_of('e_0*k_1*t')
        self.assertIsInstance(column, int)

    def test_forward_monomials_is_indexed_by_column(self):
        monomials = self.translator.forward_monomials()
        self.assertEqual(self.translator.herm_mult.cols, len(monomials))
        for column, monomial in enumerate(monomials):
            with self.subTest(column=column):
                self.assertEqual(column, self.translator.column_of(monomial))

    def test_column_names_is_indexed_the_same_way(self):
        names = self.translator.column_names()
        self.assertEqual(self.translator.herm_mult.cols, len(names))
        for column, name in enumerate(names):
            with self.subTest(column=column):
                self.assertEqual(column, self.translator.column_of(name))

    def test_the_auxiliary_columns_come_first(self):
        ''' V_i then V_n, which is the multiplier's own column order. '''
        names = self.translator.column_names()
        self.assertEqual(('mu_1', 'mu_2'), tuple(map(str, names[:self.translator.r])))

    def test_auxiliary_columns_are_named_even_under_the_parameter_scheme(self):
        '''
        The reduced system keeps none of them, so `auxiliary_names` is empty -- but the
        columns exist in the multiplier, and naming them is what lets an operation refer
        to one.
        '''
        self.assertEqual((), self.translator.auxiliary_names())
        names = self.translator.column_names()
        self.assertEqual(self.translator.r,
                         len([n for n in names if str(n).startswith('mu_')]))

    def test_a_monomial_lookup_needs_no_system(self):
        ''' The monomial is what the mathematics points at; it resolves on its own. '''
        self.assertEqual(4, self.translator.column_of('e_0*k_1*t'))

    def test_a_name_lookup_uses_the_system_the_translator_holds(self):
        # A name only means something under a naming scheme, which needs a system.  A
        # translator built from a system has one, so the lookup works and cannot be
        # asked to guess against a different one.
        self.assertEqual(4, self.translator.column_of('tau'))

    def test_an_unknown_column_says_what_the_columns_are(self):
        with self.assertRaises(ValueError) as caught:
            self.translator.column_of('nonsense')
        message = str(caught.exception)
        self.assertIn('nonsense', message)
        self.assertIn('e_0*k_1*t', message)

    def test_a_sympy_expression_works_as_well_as_a_string(self):
        self.assertEqual(self.translator.column_of('c/e_0'),
                         self.translator.column_of(sympify_expression('c/e_0')))

    def test_derived_indices_reproduce_a_hand_indexed_reduction(self):
        '''
        The Segel (21a-d) reduction from `docs/source/examples/segel_slemrod.rst`, whose
        five column operations carry the indices 7, 2, 6, 9, 3, 5 and 4.  Each is recovered
        by naming the monomial it refers to, and the resulting invariants match the page.
        '''
        system = ODESystem.from_tex(
            r'''\frac{ds}{dt} &= - k_1 e_0 s + k_1 c s + k_{-1} c \\
                \frac{dc}{dt} &= k_1 e_0 s - k_1 c s - k_{-1} c - k_2 c''')
        system.update_initial_conditions({'s': 's_0'})
        system.add_definition('K_m', '(k_2 + k_m1) / k_1')
        system.add_definition('epsilon', 'e_0 / (s_0 + K_m)')
        system.reorder_symbols(['s_0', 'e_0', 'K_m', 'k_1', 'k_2', 'k_m1', 'epsilon',
                                  't', 's', 'c'])
        translator = ODETranslator(system, naming_scheme={
            'parameters': 'c', 'independent': 'tau', 'dependents': ['s', 'c']})

        columns = {text: translator.column_of(text) for text in
                   ('k_1*s_0*t', 'e_0/s_0', 'epsilon', 'c/s_0', 'K_m/s_0',
                    'k_m1/(k_1*s_0)', 'k_2/(k_1*s_0)')}
        self.assertEqual({'k_1*s_0*t': 7, 'e_0/s_0': 2, 'epsilon': 6, 'c/s_0': 9,
                          'K_m/s_0': 3, 'k_m1/(k_1*s_0)': 5, 'k_2/(k_1*s_0)': 4},
                         columns)

        translator.multiplier_add_columns(columns['k_1*s_0*t'], columns['e_0/s_0'])
        translator.multiplier_add_columns(columns['k_1*s_0*t'], columns['epsilon'],
                                          power=-1)
        translator.multiplier_add_columns(columns['c/s_0'], columns['epsilon'], power=-1)
        translator.multiplier_negate_column(columns['K_m/s_0'])
        translator.multiplier_add_columns(columns['k_m1/(k_1*s_0)'],
                                          columns['k_2/(k_1*s_0)'], power=-1)

        self.assertEqual(
            ['e_0/s_0', 's_0/K_m', 'k_2/(k_1*s_0)', 'k_m1/k_2', 'epsilon',
             'e_0*k_1*t/epsilon', 's/s_0', 'c/(epsilon*s_0)'],
            [str(m) for m in translator.invariant_monomials()])


class TestInvariantClassification(TestCase):
    '''
    Each invariant is a parameter or a dependent variable, decided **structurally** from
    the exponents in the Hermite multiplier and never from its rate of change.

    The rate cannot decide it.  A reduced parameter always has rate zero, and a reduced
    dependent may have rate zero because it is conserved, so both print as `dy/dt = 0`.
    '''

    def setUp(self):
        self.prey_predator = ODESystem.from_equations(
            'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'.split(';'))
        self.hl66 = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])

    def test_a_parameter_monomial_is_a_parameter(self):
        translator = ODETranslator(self.prey_predator)
        self.assertEqual((sympy.sympify('d/K'), sympy.sympify('h*r/k'),
                          sympy.sympify('h*s/k')),
                         translator.parameter_invariants())

    def test_an_invariant_touching_a_dependent_row_is_a_dependent(self):
        translator = ODETranslator(self.prey_predator)
        self.assertEqual((sympy.sympify('n/K'), sympy.sympify('h*p/K')),
                         translator.dependent_invariants())

    def test_there_are_as_many_dependent_invariants_as_dependents(self):
        '''
        The clock is reported separately, so this count is exactly the user's remark that
        the loss of symbols is among the parameters only.
        '''
        translator = ODETranslator(self.prey_predator)
        self.assertEqual(self.prey_predator.num_dependents,
                         len(translator.dependent_invariants()))

    def test_the_kinds_partition_the_invariants(self):
        for system in (self.prey_predator, self.hl66):
            with self.subTest(system=repr(system).splitlines()[1]):
                translator = ODETranslator(system)
                groups = [translator.parameter_invariants(),
                          translator.dependent_invariants()]
                groups.append(translator.indep_var_invariants())
                found = [invariant for group in groups for invariant in group]
                self.assertEqual(len(translator.invariant_monomials()), len(found))
                self.assertEqual(set(translator.invariant_monomials()), set(found))

    def test_a_system_with_no_parameters_has_no_parameter_invariants(self):
        translator = ODETranslator(self.hl66)
        self.assertEqual((), translator.parameter_invariants())

    def test_an_entangled_clock_is_reported_as_empty(self):
        '''
        HL 6.6's invariants are t*z_1**3 and z_1**2*z_2/t.  Both move, so there is no
        invariant that is a function of t and the parameters alone, and saying so is
        better than handing back one that also moves.
        '''
        translator = ODETranslator(self.hl66)
        self.assertEqual((), translator.indep_var_invariants())

    def test_the_clock_is_found_when_there_is_one(self):
        translator = ODETranslator(self.prey_predator)
        self.assertEqual((sympy.sympify('k*t/h'),),
                         translator.indep_var_invariants())

    def test_every_clock_invariant_is_reported_not_just_the_first(self):
        '''
        Multiplying a clock invariant by one that is a monomial in the parameters alone
        gives another clock invariant, so one column operation reaches two.  The singular
        method this replaced returned the first in column order, which here is
        d*k*t/(K*h) -- so it reported the one that is *not* the system's clock while
        hiding k*t/h, which is.
        '''
        translator = ODETranslator(self.prey_predator)
        translator.multiplier_add_columns(translator.r + 0, translator.r + 3, 1)
        self.assertEqual((sympy.sympify('d*k*t/(K*h)'), sympy.sympify('k*t/h')),
                         translator.indep_var_invariants())

    def test_the_counting_law_holds_exactly_for_the_parameter_scheme(self):
        '''
        The user's remark, made testable: "the loss of symbols is in the parameters only,
        and the invariant dependents involve the new invariant parameters but there's the
        same number of them."
        '''
        catalyst = ChemicalReactionNetwork.from_diagram(
            'E + S -> E + P \n P -> ').to_ode_system()
        for system in (self.prey_predator, self.hl66, catalyst):
            with self.subTest(system=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                law = (len(translator.parameter_invariants())
                       == system.num_parameters - translator.r
                       and len(translator.indep_var_invariants()) == 1
                       and len(translator.dependent_invariants())
                       == system.num_dependents)
                self.assertEqual(translator.scheme() == 'parameter', law)

    def test_a_catalyst_invariant_is_conserved_and_still_a_dependent(self):
        '''
        The case this rule exists for, and the one hand-written ODEs do not produce.  A
        catalyst in a reaction network gives an invariant E*k_0_1/k_2_3 whose rate is zero
        -- because the catalyst is conserved -- and which must stay a dependent variable.
        Calling it a parameter would say it is a constant of the model rather than a
        quantity conserved along the trajectory.
        '''
        system = ChemicalReactionNetwork.from_diagram(
            'E + S -> E + P \n P -> ').to_ode_system()
        translator = ODETranslator(system)
        reduced = translator.translate_general()

        # sympify_expression, not sympy.sympify: E is Exp1 to the latter.
        conserved = sympify_expression('E*k_0_1/k_2_3')
        self.assertIn(conserved, list(translator.invariant_monomials()))
        self.assertIn(conserved, translator.dependent_invariants())
        self.assertNotIn(conserved, translator.parameter_invariants())

        # And its rate really is zero, so the rate could not have told us.  Paired through
        # the reduced system's own record of what its symbols mean, rather than by slicing
        # at an offset -- which is only right while every column survives the reduction.
        rates = {monomial: reduced.derivative_dict.get(name)
                 for name, monomial in reduced.named_symbols.items()}
        self.assertEqual(0, rates[conserved])

    def test_the_two_faces_of_an_invariant_share_their_keys(self):
        '''
        An invariant is both a new symbol and the monomial that symbol stands for, so the
        map saying what it means and the map saying what kind it is are keyed alike and
        join without reconstruction.
        '''
        translator = ODETranslator(self.prey_predator)
        meanings = translator.named_symbols()
        kinds = translator.symbol_kinds()
        self.assertEqual(list(meanings), list(kinds))
        self.assertEqual({'kappa_1': ('d/K', 'parameter'),
                          'kappa_2': ('h*r/k', 'parameter'),
                          'kappa_3': ('h*s/k', 'parameter'),
                          'tau': ('k*t/h', 'independent'),
                          'nu_1': ('n/K', 'dependent'),
                          'nu_2': ('h*p/K', 'dependent')},
                         {str(name): (str(meanings[name]), kinds[name])
                          for name in meanings})

    def test_the_names_are_the_reduced_systems_own_variables(self):
        ''' The keys must be lookup-friendly: the symbols the reduced system actually has. '''
        for system in (self.prey_predator, self.hl66):
            with self.subTest(variables=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                reduced = translator.translate()
                meanings = translator.named_symbols()
                self.assertEqual(tuple(reduced.symbols), tuple(meanings))

    def test_exactly_one_variable_is_the_one_to_integrate_against(self):
        '''
        The reason the 'independent' kind exists: it says which variable to hand a solver.
        There is one under every scheme, even where no invariant is a rescaled clock.
        '''
        for system in (self.prey_predator, self.hl66):
            with self.subTest(variables=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                kinds = translator.symbol_kinds()
                clocks = [name for name, kind in kinds.items() if kind == 'independent']
                # Whichever symbol the reduced system integrates against: the system's
                # own `t` where the clock comes through the reduction meaning `t`, and
                # `tau` where an invariant was identified with it and it means that
                # invariant instead.  Checked against the reduction rather than spelled
                # out, so that the report and the reduction cannot drift apart.
                self.assertEqual([translator.translate().independent_variable], clocks)

    def test_a_rescaled_clock_is_a_dependent_until_it_is_identified(self):
        '''
        A kind is the variable's role in the reduced system, not the shape of its monomial.
        The monomial k*t/h is the same in all three readings below.

        Told not to identify it, the general scheme carries it as a variable with an
        equation while t is what the system is integrated against, so it is a *dependent*
        there.  Identified, it is the reduced system's own clock, and there is no second
        variable left to give a role to -- which is also what the parameter scheme does,
        and the sense in which that scheme is this one with both steps taken.
        '''
        translator = ODETranslator(self.prey_predator)
        clock, = translator.indep_var_invariants()
        self.assertEqual(sympify_expression('k*t/h'), clock)

        reductions = (
            ('parameter', {}, 'independent'),
            ('general, not identified', {'rescale_clock': False}, 'dependent'),
            ('general', {}, 'independent'))
        for label, options, expected in reductions:
            with self.subTest(reduction=label):
                if label == 'parameter':
                    reduced = translator.translate_parameter()
                else:
                    reduced = translator.translate_general(**options)
                name = next(n for n, monomial in reduced.named_symbols.items()
                            if monomial == clock)
                self.assertEqual(expected, reduced.symbol_kinds[name])

    def test_the_general_schemes_extra_variable_is_the_retained_clock(self):
        '''
        n + 1 = 1 (the original independent variable, kept) + r (auxiliaries)
                  + (n - r) (invariants).

        The parameter scheme has no such extra, because it keeps nothing: the auxiliaries
        are normalised away and the clock invariant becomes the new independent variable
        instead of joining one.

        Stated with both further steps off, which is Hubert & Labahn's reduction.  With
        them on, the extra one goes wherever a clock invariant is identified with it,
        which is what `test_the_extra_variable_goes_to_the_identification` checks.
        '''
        catalyst = ChemicalReactionNetwork.from_diagram(
            'E + S -> E + P \n P -> ').to_ode_system()
        faithful = {'normalise_parameters': False, 'rescale_clock': False}
        for system in (self.prey_predator, self.hl66, catalyst):
            with self.subTest(variables=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                n, r = len(system.symbols), translator.r
                reduced = translator.translate_general(**faithful)
                kinds = reduced.symbol_kinds
                tally = {kind: list(kinds.values()).count(kind)
                         for kind in set(kinds.values())}
                self.assertEqual(1, tally['independent'])
                self.assertEqual(r, len(reduced.auxiliary_names))
                # The r auxiliaries and the n - r invariants, each a parameter or a
                # dependent.
                self.assertEqual(n, tally.get('parameter', 0) + tally.get('dependent', 0))
                self.assertEqual(n + 1, len(kinds))
                self.assertEqual(n + 1, translator.expected_symbol_count(scheme='general', **faithful))

    def test_the_extra_variable_goes_to_the_identification(self):
        '''
        The general scheme's `+1` is the retained independent variable.  Where a clock
        invariant is identified *with* it the two are one quantity, so the `+1` becomes a
        `+0` and the count drops by one more than normalisation alone accounts for.

        The parameter scheme is the case where that always happens; here it is computed.
        '''
        for system, normalised, identified in ((self.prey_predator, 3, 1),
                                          (self.hl66, 0, 0)):
            with self.subTest(variables=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                n = len(system.symbols)
                self.assertEqual(
                    normalised, len(translator.parameter_auxiliaries()))
                reduced = translator.translate_general()
                self.assertEqual(n + 1 - normalised - identified,
                                 len(reduced.symbols))
                self.assertEqual(len(reduced.symbols),
                                 translator.expected_symbol_count(scheme='general'))

    def test_an_auxiliary_is_not_a_kind(self):
        # Prey-predator's three auxiliaries are monomials in its parameters, so kept, they
        # are parameters.
        translator = ODETranslator(self.prey_predator)
        reduced = translator.translate_general(normalise_parameters=False)
        self.assertEqual(('mu_1', 'mu_2', 'mu_3'), tuple(map(str, reduced.auxiliary_names)))
        self.assertEqual(translator.r, len(reduced.auxiliary_names))
        for name in reduced.auxiliary_names:
            self.assertEqual('parameter', reduced.symbol_kinds[name])
        self.assertEqual({'parameter', 'independent', 'dependent'},
                         set(reduced.symbol_kinds.values()))

    def test_a_surviving_auxiliary_is_always_one_that_moves(self):
        '''
        With normalisation on, every auxiliary that is a monomial in the parameters alone
        is normalised, so the ones a reduction still carries are exactly the ones that
        move.
        Prey-predator's three are all parameter monomials and none survive; Hubert &
        Labahn 6.6's single auxiliary is t*z_1**2, which moves, and does.
        '''
        for system, surviving in ((self.prey_predator, ()), (self.hl66, ('xi_1',))):
            with self.subTest(variables=tuple(map(str, system.symbols))):
                translator = ODETranslator(system)
                reduced = translator.translate_general()
                self.assertEqual(surviving, tuple(map(str, reduced.auxiliary_names)))
                for name in reduced.auxiliary_names:
                    self.assertEqual('dependent', reduced.symbol_kinds[name])

    def test_dropping_the_auxiliaries_drops_them_from_both_maps(self):
        translator = ODETranslator(self.prey_predator)
        reduced = translator.translate_general(include_auxiliaries=False)
        self.assertEqual(tuple(reduced.symbols), tuple(reduced.named_symbols))
        self.assertEqual((), reduced.auxiliary_names)

    def test_the_general_scheme_pairs_hubert_labahns_monomials_with_desrs_names(self):
        # Their x, y_1, y_2 are the same monomials, under desr's names.
        translator = ODETranslator(self.hl66)
        self.assertEqual({'t': 't', 'xi_1': 't*z_1**2', 'nu_1': 't*z_1**3', 'nu_2': 'z_1**2*z_2/t'},
                         {str(name): str(monomial) for name, monomial
                          in translator.named_symbols().items()})

    def test_another_scheme_is_asked_by_running_it(self):
        '''
        The report describes `translate()`.  A caller who runs `translate_general` on a
        system `translate` gives to the parameter scheme reads that reduction's names off
        its result, and the names do not depend on the scheme.
        '''
        translator = ODETranslator(self.prey_predator)
        inferred = translator.named_symbols()
        general = translator.translate_general().named_symbols
        self.assertEqual(('kappa_1', 'kappa_2', 'kappa_3', 'tau', 'nu_1', 'nu_2'),
                         tuple(str(n) for n in inferred))
        # The same names for the same monomials under both: the general scheme takes the
        # clock invariant `k*t/h` as its clock, which is the quantity the parameter
        # scheme's `tau` already was.
        self.assertEqual(('tau', 'kappa_1', 'kappa_2', 'kappa_3', 'nu_1', 'nu_2'),
                         tuple(str(n) for n in general))
        self.assertEqual(inferred, general)
        # Told to keep every column, it keeps every name too: the auxiliaries are the
        # `mu` the default reduction normalised, and the clock column is `tau`.
        faithful = translator.translate_general(normalise_parameters=False,
            rescale_clock=False).named_symbols
        self.assertEqual(('t', 'mu_1', 'mu_2', 'mu_3', 'kappa_1', 'kappa_2', 'kappa_3', 'tau', 'nu_1', 'nu_2'),
                         tuple(str(n) for n in faithful))


class TestNamingScheme(TestCase):
    '''
    The naming scheme is a dict, and every reduction scheme honours it.

    Until 2.0 it was a positional triple, and the general scheme accepted it and threw it
    away -- a scheme passed to `translate_general` changed nothing at all, not even the
    independent variable's name.  Both halves are pinned here.
    '''

    def setUp(self):
        # Hubert & Labahn 6.6: the general scheme, with one auxiliary and two invariants.
        self.general_system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        self.general_system.reorder_symbols(['t', 'z_1', 'z_2'])
        # Michaelis-Menten: the parameter scheme.
        self.parameter_system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        self.parameter_system.reorder_symbols(['e_0', 'k_1', 'k_2', 'k_m1', 't', 's', 'c'])

    def names(self, system):
        return tuple(map(str, system.symbols))

    def test_a_tuple_is_refused_and_says_what_to_write(self):
        with self.assertRaises(ValueError) as caught:
            ODETranslator(self.parameter_system,
                                          naming_scheme=('tau', 'nu', 'kappa'))
        message = str(caught.exception)
        self.assertIn('dict', message)
        for key in ('parameters', 'independent', 'dependents'):
            self.assertIn(key, message)

    def test_an_unknown_key_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            ODETranslator(self.parameter_system,
                                          naming_scheme={'indep': 'tau'})
        self.assertIn('indep', str(caught.exception))

    def test_a_list_where_a_pattern_is_needed_is_refused(self):
        for key in ('parameters', 'auxiliaries'):
            with self.assertRaises(ValueError):
                ODETranslator(self.parameter_system,
                                              naming_scheme={key: ['a', 'b']})

    def test_parameter_scheme_defaults_are_unchanged(self):
        translator = ODETranslator(self.parameter_system)
        reduced = translator.translate()
        self.assertEqual(('kappa_1', 'kappa_2', 'tau', 'nu_1', 'nu_2'), self.names(reduced))

    def test_general_scheme_defaults_are_the_same_names(self):
        translator = ODETranslator(self.general_system)
        reduced = translator.translate_general()
        self.assertEqual(('t', 'xi_1', 'nu_1', 'nu_2'), self.names(reduced))

    def test_general_scheme_honours_the_scheme(self):
        ''' The regression: this used to be discarded in full. '''
        translator = ODETranslator(self.general_system,
            naming_scheme={'independent': 'T', 'dependents': ['alpha', 'beta'],
                           'auxiliaries': 'aux'})
        reduced = translator.translate_general()
        self.assertEqual(('T', 'aux_1', 'alpha', 'beta'), self.names(reduced))

    def test_general_scheme_renames_only_the_auxiliaries_if_that_is_all_that_is_set(self):
        translator = ODETranslator(self.general_system,
                                                   naming_scheme={'auxiliaries': 'w'})
        reduced = translator.translate_general()
        self.assertEqual(('t', 'w_1', 'nu_1', 'nu_2'), self.names(reduced))

    def test_parameter_scheme_takes_a_partial_scheme(self):
        translator = ODETranslator(self.parameter_system,
                                                   naming_scheme={'parameters': 'c'})
        reduced = translator.translate()
        self.assertEqual(('c_1', 'c_2', 'tau', 'nu_1', 'nu_2'), self.names(reduced))

    def test_one_scheme_serves_both_reductions(self):
        '''
        What the scheme leaves unset takes the one set of defaults under every reduction,
        so both keep `nu` for their invariants while both take T and aux.
        '''
        shared = {'parameters': 'p', 'independent': 'T', 'auxiliaries': 'aux'}
        reduced = ODETranslator(self.parameter_system, naming_scheme=shared).translate()
        self.assertEqual(('p_1', 'p_2', 'T', 'nu_1', 'nu_2'), self.names(reduced))
        reduced = ODETranslator(self.general_system, naming_scheme=shared).translate_general()
        self.assertEqual(('T', 'aux_1', 'nu_1', 'nu_2'), self.names(reduced))

    def test_a_wrong_length_dependents_list_is_refused_with_both_counts(self):
        translator = ODETranslator(self.general_system, naming_scheme={'dependents': ['only_one']})
        with self.assertRaises(ValueError) as caught:
            translator.translate_general()
        message = str(caught.exception)
        self.assertIn('1 names', message)
        self.assertIn('2 of', message)

    def test_the_scheme_as_set_is_readable(self):
        translator = ODETranslator(self.general_system,
                                                   naming_scheme={'auxiliaries': 'w'})
        self.assertEqual({'auxiliaries': 'w'}, translator.naming_scheme)

    def test_setting_no_scheme_leaves_it_empty(self):
        translator = ODETranslator(self.general_system)
        self.assertEqual({}, translator.naming_scheme)


class TestSymbolsThatMustNotBeZero(TestCase):
    '''
    The scaling group acts where every coordinate is nonzero, so a reduction is only
    defined where the symbols it divides by are.  Which ones those are is a sign condition
    on one row of the multiplier, and it is a *report*: it follows from the columns that
    were chosen, and a column operation changes it.
    '''

    EQUATIONS = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                 'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def system(self, parameter_order=None):
        system = ODESystem.from_equations(self.EQUATIONS)
        if parameter_order is not None:
            system.reorder_parameters(parameter_order)
        return system

    def test_the_symbols_scaled_by_are_the_ones_listed(self):
        system = self.system()
        translator = ODETranslator(system)
        # The auxiliaries are 1/(e_0*k_1) and e_0, so those two are what it divides by.
        self.assertEqual(translator.symbols_that_must_not_be_zero('forward'),
                         tuple(sympy.symbols('e_0 k_1')))

    def test_a_symbol_only_ever_in_a_numerator_is_not_listed(self):
        # The good case: such an invariant is simply 0, which is a reduced parameter whose
        # value is zero.  That is how a zero initial condition survives a reduction.
        system = self.system(['k_2', 'k_m1', 'k_1', 'e_0'])
        translator = ODETranslator(system)
        self.assertNotIn(sympy.Symbol('e_0'), translator.symbols_that_must_not_be_zero('forward'))

    def test_every_listed_symbol_is_in_an_auxiliary_a_denominator_or_the_clock(self):
        system = self.system()
        translator = ODETranslator(system)
        listed = translator.symbols_that_must_not_be_zero('forward')
        clock = translator.translate().named_symbols[sympy.Symbol('tau')]
        for row, symbol in enumerate(system.symbols):
            in_auxiliary = any(e != 0 for e in translator.herm_mult_i[row, :])
            in_denominator = any(e < 0 for e in translator.herm_mult_n[row, :])
            moves_the_clock = symbol in clock.free_symbols - {system.independent_variable}
            with self.subTest(symbol=symbol):
                self.assertEqual(symbol in listed,
                                 in_auxiliary or in_denominator or moves_the_clock)

    def test_a_column_operation_changes_the_answer(self):
        # Which is why it is a method and not a cached property, and why the guard cannot
        # sit at construction time: the choice is still being made.
        system = self.system()
        translator = ODETranslator(system)
        before = translator.symbols_that_must_not_be_zero('forward')
        # Column 2 is the first invariant column; an auxiliary column cannot be the source
        # of the operation, since adding it would change the Hermite form.
        translator.multiplier_add_columns(0, 2)
        self.assertNotEqual(before, translator.symbols_that_must_not_be_zero('forward'))

    def test_the_order_is_the_systems_order(self):
        system = self.system()
        translator = ODETranslator(system)
        listed = translator.symbols_that_must_not_be_zero('forward')
        positions = [list(system.symbols).index(symbol) for symbol in listed]
        self.assertEqual(positions, sorted(positions))


class TestEverySchemeCarriesTheConstraints(TestCase):
    '''
    A constraint relates the parameters, and the reduced system must say the same thing
    in its own symbols, under whichever scheme makes it.  Only the parameter scheme used
    to carry constraints, so a reduction the options sent to the general scheme lost them.

    The statement checked: each reduced constraint, its reduced symbols written as the
    monomials they stand for, holds wherever the original constraint does.
    '''

    def holds(self, original, reduced):
        named = reduced.named_symbols
        solution = sympy.solve([c.lhs - c.rhs for c in original.constraints],
                               dict=True)[0]
        for constraint in reduced.constraints:
            written = (constraint.lhs - constraint.rhs).subs(named, simultaneous=True)
            self.assertEqual(0, sympy.simplify(written.subs(solution)))

    def test_under_every_option(self):
        system = ODESystem.from_equations(['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                                           'dp/dt = s*p*(1 - h*p / n)'])
        system.add_constraint('d', 'K')
        translator = ODETranslator(system)
        for options in ({}, {'normalise_parameters': False}, {'rescale_clock': False},
                        {'include_auxiliaries': False}):
            with self.subTest(**options):
                reduced = translator.translate(**options)
                self.assertEqual(1, len(reduced.constraints))
                self.holds(system, reduced)
        reduced = translator.translate_general()
        self.assertEqual(1, len(reduced.constraints))
        self.holds(system, reduced)

    def test_the_oracle_can_fail(self):
        system = ODESystem.from_equations(['dx/dt = -k*x + b'])
        system.add_constraint('b', 'k')
        reduced = ODETranslator(system).translate_general()
        wrong = reduced.copy()
        wrong._constraints = [sympy.Eq(sympy.Symbol('kappa_1'), 2)]
        with self.assertRaises(AssertionError):
            self.holds(system, wrong)

    def test_a_constraint_the_multiplier_writes_through_variables_is_refused(self):
        # A column operation that mixes a variable into the parameter group a constraint
        # is about makes the rewritten relation one between reduced variables: true, but
        # not a constraint, so the reduction is refused.
        for into in ('k*t/h', 'n/K'):
            for options in ({}, {'rescale_clock': False}, {'include_auxiliaries': False}):
                with self.subTest(into=into, **options):
                    system = ODESystem.from_equations(
                        ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                         'dp/dt = s*p*(1 - h*p / n)'])
                    system.add_constraint('d', 'K')
                    translator = ODETranslator(system)
                    translator.multiplier_add_columns(translator.column_of('d/K'),
                                                      translator.column_of(into))
                    with self.assertRaises(ValueError) as caught:
                        translator.translate(**options)
                    message = str(caught.exception)
                    self.assertIn('The constraint d = K cannot be carried', message)
                    self.assertIn('Undo that operation', message)
                    self.assertNotIn('_clock', message)

    def test_under_the_dependent_variable_scheme(self):
        system = ODESystem.from_equations(
            ['dx/dt = b*x - x*y/a', 'dy/dt = a - y', 'dz/dt = g*y - z'])
        system.add_constraint('g', 'b')
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.DEP_VAR, translator.scheme())
        reduced = translator.translate()
        self.assertEqual(1, len(reduced.constraints))
        self.holds(system, reduced)


class TestTheClockMustMoveAndTheRoundTrip(TestCase):
    '''
    #101.  `dx/dt = a - b*x - c*x**2`, with the parameter group `a*c/b**2` multiplied
    into the clock `b*t`, has the clock `a*c*t/b`.  Nothing divides by `c`, but with
    `c = 0` the clock is identically zero and the reduced equations say nothing, so the
    forward direction needs `c`.  And `t` comes back as `nu_1 = b*t`, so the round trip
    needs `t` away from 0.
    '''

    def translator(self):
        translator = ODETranslator(ODESystem.from_equations(['dx/dt = a - b*x - c*x**2']))
        translator.multiplier_add_columns(translator.column_of('a*c/b**2'),
                                          translator.column_of('b*t'))
        return translator

    def test_a_symbol_the_clock_needs_is_forward(self):
        translator = self.translator()
        clock = translator.translate().named_symbols[sympy.Symbol('tau')]
        c = sympy.Symbol('c')
        # The oracle: c is in no denominator and no auxiliary, and it stops the clock.
        self.assertEqual(sympy.sympify('a*c*t/b'), clock)
        self.assertEqual(0, clock.subs(c, 0))
        self.assertIn(c, translator.symbols_that_must_not_be_zero('forward'))
        self.assertEqual(tuple(sympy.symbols('a b c')),
                         translator.symbols_that_must_not_be_zero('forward'))

    def test_the_round_trip_by_hand(self):
        # Worked from the monomials, side by side.  #101: tau = a*c*t/b, nu_1 = b*t,
        # nu_2 = b*x/a, the units mu_1 = 1/b and mu_2 = a/b; coming back a = mu_2/mu_1,
        # b = 1/mu_1, c = tau/(mu_1*mu_2*nu_1), t = mu_1*nu_1, x = mu_2*nu_2.  Forward needs
        # a, b (in the units) and c (the clock); reverse needs mu_1, mu_2, nu_1 (in
        # denominators).  So the original side is a, b, c and what mu_1, mu_2 and nu_1 are
        # made of, which adds t; the reduced side is mu_1, mu_2, nu_1 and what a, b and c
        # come back as, which adds tau.
        translator = self.translator()
        S = sympy.symbols
        self.assertEqual(sympy.sympify('tau/(mu_1*mu_2*nu_1)'),
                         dict(zip(translator._own_system().symbols,
                                  translator.reverse_monomials()))[S('c')])
        self.assertEqual((S('a b c t'), S('mu_1 mu_2 tau nu_1')),
                         translator.symbols_that_must_not_be_zero('round trip'))

    def test_the_round_trip_of_other_systems_by_hand(self):
        S = sympy.symbols
        # Michaelis-Menten with kappa_1 times kappa_2: k_2 comes back as
        # kappa_1/(kappa_2*mu_1), so reverse needs kappa_2 = k_m1/(e_0*k_1), and k_m1
        # joins e_0 and k_1, which the units mu_1 = 1/(e_0*k_1), mu_2 = e_0 need.
        mm = ODETranslator(ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']))
        mm.multiplier_add_columns(mm.column_of('k_2/(e_0*k_1)'), mm.column_of('k_m1/(e_0*k_1)'))
        self.assertEqual((S('e_0 k_1 k_m1'), S('mu_1 mu_2 kappa_2')),
                         mm.symbols_that_must_not_be_zero('round trip'))
        # The enzyme chain: the rate constants are the units, and x is in y/x and z/x;
        # coming back, each rate constant is 1/mu_1 times others, and x is xi_1.  The
        # conserved e and f are only ever in numerators, and are on neither side.
        enzyme = ODETranslator(ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system())
        self.assertEqual((S('k_0_1 k_2_3 k_4_5 x'), S('mu_1 mu_2 mu_3 xi_1')),
                         enzyme.symbols_that_must_not_be_zero('round trip'))

    def test_the_round_trip_is_a_named_pair(self):
        round_trip = self.translator().symbols_that_must_not_be_zero('round trip')
        original, reduced = round_trip
        self.assertEqual(original, round_trip.original)
        self.assertEqual(reduced, round_trip.reduced)

    def test_a_name_given_in_the_naming_scheme_is_kept_to_its_side(self):
        # The naming scheme may give a reduced symbol an original's spelling: here the
        # reduced s is c/e_0 and the reduced c is s/c.  Original c is in a denominator, so
        # the original side needs it, and coming back c = mu_2*s, so the reduced side
        # needs s.  Neither the original s nor the reduced c is needed, and one list could
        # not have said which c and which s it meant.
        mm = ODETranslator(ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']),
            naming_scheme={'dependents': ['s', 'c']})
        mm.multiplier_add_columns(mm.column_of('s/e_0'), mm.column_of('c/e_0'), power=-1)
        S = sympy.symbols
        self.assertEqual((S('e_0 k_1 c'), S('mu_1 mu_2 s')),
                         mm.symbols_that_must_not_be_zero('round trip'))
        marked = {node for node, data in mm.symbol_graph().nodes(data=True)
                  if data['must_not_be_zero_round_trip']}
        self.assertIn(('original', S('c')), marked)
        self.assertIn(('reduced', S('s')), marked)
        self.assertNotIn(('original', S('s')), marked)
        self.assertNotIn(('reduced', S('c')), marked)

    def test_a_clock_that_would_not_move_is_refused(self):
        # With c = 0 the clock a*c*t/b is identically zero.  Nothing divides by c, so it
        # is the clock alone that refuses.
        translator = self.translator()
        translator._own_system().update_parameter_values({'c': 0})
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        message = str(caught.exception)
        self.assertIn('clock is a monomial in c', message)
        self.assertNotIn('divides by', message)
        self.assertIn('rescale_clock=False', message)

    def test_a_run_that_keeps_the_original_clock_does_not_need_it_to_move(self):
        # The review's case: the refusal is about the clock this run takes, and keeping
        # t makes c = 0 the harmless kind, a zero in a numerator.
        translator = self.translator()
        translator._own_system().update_parameter_values({'c': 0})
        for options in ({'rescale_clock': False},
                        {'rescale_clock': False, 'include_auxiliaries': False}):
            with self.subTest(options=options):
                reduced = translator.translate_general(**options)
                self.assertEqual(sympy.Symbol('t'), reduced.independent_variable)

    def test_an_unknown_direction_is_refused_by_name(self):
        with self.assertRaisesRegex(ValueError, "'sideways' is not a direction: use "
                                    "'forward', 'reverse', 'round trip'"):
            self.translator().symbols_that_must_not_be_zero('sideways')

    def test_the_old_names_are_gone(self):
        for name in ('forward_symbols_that_must_not_be_zero',
                     'reverse_symbols_that_must_not_be_zero'):
            with self.subTest(name=name):
                self.assertFalse(hasattr(ODETranslator, name))

    def test_the_symbol_graph_marks_the_round_trip_on_both_sides(self):
        translator = self.translator()
        round_trip = translator.symbols_that_must_not_be_zero('round trip')
        sides = {'original': set(round_trip.original), 'reduced': set(round_trip.reduced)}
        for direction in ('forward', 'reverse'):
            graph = translator.symbol_graph(direction=direction)
            for layer in ('original', 'reduced'):
                with self.subTest(direction=direction, layer=layer):
                    marked = {symbol for (side, symbol), data in graph.nodes(data=True)
                              if side == layer and data['must_not_be_zero_round_trip']}
                    self.assertEqual(sides[layer], marked)
                    self.assertTrue(marked)


class TestTheReportsTakeNoSymbols(TestCase):
    '''
    A translator is the reduction of one system and writes its reports in that system's
    symbols.  The `variables` these took was never passed but with the default, and some
    misread it: `auxiliary_kinds` called every auxiliary a dependent, and `normalisations`
    ignored it.
    '''

    def test_none_takes_an_argument(self):
        import inspect
        for name in ('invariant_monomials', 'auxiliary_monomials', 'auxiliary_kinds',
                     'parameter_auxiliaries', 'normalisations', 'parameter_invariants',
                     'dependent_invariants', 'indep_var_invariants', 'rewrite_rules',
                     'moving_frame', 'rational_section'):
            with self.subTest(name=name):
                parameters = inspect.signature(getattr(ODETranslator, name)).parameters
                self.assertEqual(['self'], list(parameters))

    def test_the_arguments_that_did_nothing_are_gone(self):
        import inspect
        from desr.ode_translation import extend_rectangular_matrix
        from desr.sympy_helper import is_equation
        for function, argument in ((ODETranslator.translate_dep_var, 'rescale_clock'),
                                   (extend_rectangular_matrix, 'check_unimodular'),
                                   (is_equation, 'check_true')):
            with self.subTest(function=function.__name__):
                self.assertNotIn(argument, inspect.signature(function).parameters)

    def test_the_reports_of_the_reduced_system_take_no_options(self):
        # They describe `translate()`; another reduction is asked by running it, and its
        # result carries the same records.
        import inspect
        for name in ('named_symbols', 'symbol_kinds', 'invariant_names', 'auxiliary_names'):
            with self.subTest(name=name):
                parameters = inspect.signature(getattr(ODETranslator, name)).parameters
                self.assertEqual(['self'], list(parameters))


class TestTranslatingWithAZeroValue(TestCase):
    '''
    A value of zero for a symbol the reduction divides by makes the reduced system
    undefined, and the reduction is where that can first be known: the translator does not
    hold the system, so it has no values, and column operations keep changing which
    symbols are involved.
    '''

    EQUATIONS = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                 'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def system(self, parameter_order=None):
        system = ODESystem.from_equations(self.EQUATIONS)
        if parameter_order is not None:
            system.reorder_parameters(parameter_order)
        return system

    def test_a_zero_scale_is_refused_at_translate_time(self):
        system = self.system()
        system.update_parameter_values({'e_0': 0})
        translator = ODETranslator(system)
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        message = str(caught.exception)
        self.assertIn('e_0', message)
        self.assertIn('divides by', message)
        self.assertIn('reorder_parameters', message)

    def test_building_the_translator_is_not_refused(self):
        # Exploring orderings and column operations must stay free of the values; the
        # complaint belongs at the point a *system* is asked for.
        system = self.system()
        system.update_parameter_values({'e_0': 0})
        translator = ODETranslator(system)
        self.assertIn(sympy.Symbol('e_0'), translator.symbols_that_must_not_be_zero('forward'))

    def test_a_zero_value_on_a_symbol_it_does_not_divide_by_is_fine(self):
        system = self.system(['k_2', 'k_m1', 'k_1', 'e_0'])
        system.update_parameter_values({'e_0': 0})
        translator = ODETranslator(system)
        reduced = translator.translate()
        self.assertTrue(reduced.is_reduced)

    def test_the_zero_reaches_the_reduced_system_as_a_parameter_value(self):
        # e_0 appears only in the numerator of one invariant, so that reduced parameter is
        # zero.  The value is derived, not restated.
        system = self.system(['k_2', 'k_m1', 'k_1', 'e_0'])
        system.update_parameter_values({'e_0': 0})
        translator = ODETranslator(system)
        reduced = translator.translate()
        self.assertIn(sympy.Integer(0), set(reduced.parameter_values.values()))

    def test_a_nonzero_value_is_never_refused(self):
        system = self.system()
        system.update_parameter_values({'e_0': 2})
        translator = ODETranslator(system)
        self.assertTrue(translator.translate().is_reduced)

    def test_a_system_with_no_values_behaves_exactly_as_before(self):
        system = self.system()
        translator = ODETranslator(system)
        self.assertTrue(translator.translate().is_reduced)


class TestBothDirections(TestCase):
    '''
    The translator is where both sets of symbols are visible, so it is where both
    directions can be asked about.  Forward, a reduced symbol is a monomial in the
    originals, so only an original can be in a denominator; in reverse an original is a
    monomial in the reduced ones, so only a reduced symbol can.  One symbol set per
    direction, which is why neither method needs a `direction` argument.
    '''

    EQUATIONS = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                 'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def setUp(self):
        self.system = ODESystem.from_equations(self.EQUATIONS)
        self.translator = ODETranslator(self.system)

    def test_the_two_directions_give_different_answers(self):
        self.assertNotEqual(
            set(self.translator.symbols_that_must_not_be_zero('forward')),
            set(self.translator.symbols_that_must_not_be_zero('reverse')))

    def test_the_reverse_answer_is_over_the_reduced_symbols(self):
        reverse = self.translator.symbols_that_must_not_be_zero('reverse')
        self.assertEqual(reverse, tuple(sympy.symbols('mu_1 mu_2')))

    def test_the_round_trip_recovers_every_original_symbol(self):
        # The orientation oracle, and the check this class was missing.  Going out and
        # coming back is the identity, so substituting the forward monomials into the
        # reverse expressions must give each original symbol back untouched.  Reading
        # either direction off the wrong axis of its matrix breaks this, which no
        # statement about denominators can do on its own.
        forward = list(self.translator.auxiliary_monomials()) \
            + list(self.translator.invariant_monomials())
        names = list(self.translator.column_names())
        recovered = self.translator.reverse_translate_parameter(names)

        substitution = dict(zip(names, forward))
        for original, expression in zip(self.translator.symbols_domain, recovered):
            self.assertEqual(sympy.simplify(expression.subs(substitution) - original), 0)

    def test_the_forward_answer_is_over_the_original_symbols(self):
        forward = self.translator.symbols_that_must_not_be_zero('forward')
        self.assertTrue(set(forward) <= set(self.system.symbols))

    def test_no_original_symbol_appears_in_the_reverse_answer(self):
        reverse = self.translator.symbols_that_must_not_be_zero('reverse')
        self.assertEqual(set(reverse) & set(self.system.symbols), set())

    def test_the_reverse_answer_is_exactly_the_denominators_of_the_recovery(self):
        # Each original symbol is recovered as a monomial in the reduced ones; collect the
        # reduced symbols that show up in a denominator and the two must agree.  Taken
        # from `reverse_translate_parameter` and `sympy.fraction` rather than by indexing
        # the inverse multiplier here, so that the oracle cannot reproduce whatever the
        # method under test believes about which axis is which.
        names = self.translator.column_names()
        recovered = self.translator.reverse_translate_parameter(names)
        in_a_denominator = set()
        for expression in recovered:
            _, denominator = sympy.fraction(sympy.together(expression))
            in_a_denominator |= denominator.free_symbols
        self.assertEqual(
            set(self.translator.symbols_that_must_not_be_zero('reverse')),
            in_a_denominator)

    def test_the_reverse_answer_reads_against_the_column_names(self):
        names = list(self.translator.column_names())
        reverse = self.translator.symbols_that_must_not_be_zero('reverse')
        positions = [names.index(name) for name in reverse]
        self.assertEqual(positions, sorted(positions))

    def test_the_plain_reduction_divides_only_by_auxiliaries_coming_back(self):
        # Worth pinning because it is why this reduction is safe in both directions: the
        # parameter scheme sets the auxiliaries to 1, so none of them can be zero.  The
        # first r column names are the auxiliary columns, which exist whether or not the
        # scheme keeps them -- `auxiliary_names` is empty here for that reason.
        names = list(self.translator.column_names())
        reverse = self.translator.symbols_that_must_not_be_zero('reverse')
        self.assertEqual(set(reverse), set(names[:self.translator.r]))

    def test_a_reduction_can_be_sound_forward_and_unrecoverable_backward(self):
        # Multiplying one invariant by another puts kappa1 into a denominator: k_2 comes
        # back as kappa0/(kappa1*x0).  k_m1 is not something the forward reduction divides
        # by, so a zero k_m1 reduces perfectly well -- and then kappa1 is zero and k_2
        # cannot be recovered.  Sound forward, unrecoverable backward.
        self.translator.multiplier_add_columns(
            self.translator.column_of('k_2/(e_0*k_1)'),
            self.translator.column_of('k_m1/(e_0*k_1)'))

        self.assertNotIn(sympy.Symbol('k_m1'),
                         self.translator.symbols_that_must_not_be_zero('forward'))
        self.assertIn(sympy.Symbol('kappa_2'),
                      self.translator.symbols_that_must_not_be_zero('reverse'))

        # And the recovery of k_2 is where it sits.
        names = list(self.translator.column_names())
        recovered = self.translator.reverse_translate_parameter(names)
        k_2 = recovered[list(self.translator.symbols_domain).index(sympy.Symbol('k_2'))]
        _, denominator = sympy.fraction(sympy.together(k_2))
        self.assertIn(sympy.Symbol('kappa_2'), denominator.free_symbols)

    def test_a_zero_reduced_parameter_is_fine_when_nothing_divides_by_it(self):
        # The companion case: k_2 = 0 makes kappa0 zero, and kappa0 is in no denominator,
        # so the reduction goes through and carries the zero as a value.  The value is
        # set before the translator is built, since a translator keeps the system as it
        # was then.
        self.system.update_parameter_values({'k_2': 0})
        self.translator = ODETranslator(self.system)
        reduced = self.translator.translate()
        self.assertNotIn(sympy.Symbol('k_2'),
                         self.translator.symbols_that_must_not_be_zero('forward'))
        self.assertNotIn(sympy.Symbol('kappa_1'),
                         self.translator.symbols_that_must_not_be_zero('reverse'))
        self.assertEqual(reduced.parameter_values[sympy.Symbol('kappa_1')],
                         sympy.Integer(0))


class TestParameterValuesThroughTranslation(TestCase):
    ''' A reduced parameter is an invariant, so its value is derived, not restated. '''

    EQUATIONS = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                 'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def system(self, parameter_order=None):
        system = ODESystem.from_equations(self.EQUATIONS)
        if parameter_order is not None:
            system.reorder_parameters(parameter_order)
        return system

    def test_a_fully_known_invariant_gets_its_value(self):
        system = self.system()
        # kappa0 = k_2/(e_0*k_1), so all three are needed before it is known.
        system.update_parameter_values({'k_2': 6, 'e_0': 2, 'k_1': 3})
        reduced = ODETranslator(system).translate()
        self.assertEqual(reduced.parameter_values[sympy.Symbol('kappa_1')],
                         sympy.Integer(1))

    def test_a_partly_known_invariant_gets_none(self):
        system = self.system()
        system.update_parameter_values({'k_2': 6})
        reduced = ODETranslator(system).translate()
        self.assertNotIn(sympy.Symbol('kappa_1'), reduced.parameter_values)

    def test_no_values_means_no_values(self):
        system = self.system()
        reduced = ODETranslator(system).translate()
        self.assertEqual(reduced.parameter_values, {})

    def test_only_parameters_of_the_reduced_system_are_given_values(self):
        system = self.system()
        system.update_parameter_values({'k_2': 6, 'e_0': 2, 'k_1': 3, 'k_m1': 3})
        reduced = ODETranslator(system).translate()
        self.assertTrue(set(reduced.parameter_values) <= set(reduced.parameters))

    def test_the_general_scheme_propagates_too(self):
        # Called directly, since `translate` would pick the parameter scheme here.  Every
        # symbol of a reduced system stands for a monomial whatever the scheme, so there is
        # nothing scheme-specific about knowing its value.
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3, 'k_m1': 4, 'e_0': 5})
        reduced = ODETranslator(system).translate_general()
        # kappa0 = k_2/(e_0*k_1) = 3/10
        self.assertEqual(reduced.parameter_values[sympy.Symbol('kappa_1')],
                         sympy.Rational(3, 10))

    def test_the_general_scheme_values_its_auxiliaries(self):
        # An auxiliary is free as far as the reduced *dynamics* go, but it still denotes a
        # monomial, so these values are the ones this particular original system has.
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3, 'k_m1': 4, 'e_0': 5})
        reduced = ODETranslator(system).translate_general(normalise_parameters=False)
        self.assertEqual(reduced.parameter_values[sympy.Symbol('mu_2')],   # mu_2 = e_0
                         sympy.Integer(5))

    def test_a_normalised_auxiliary_has_no_value_to_report(self):
        '''
        `e_0 = 5` and `normalisations` saying `e_0 |-> 1` are not in conflict: the value is
        in the caller's units and the normalisation chooses different ones.  But the
        auxiliary that denoted e_0 is no longer a symbol of the reduced system, so there is
        nothing left to hang the value on, and the choice is recorded instead.
        '''
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3, 'k_m1': 4, 'e_0': 5})
        reduced = ODETranslator(system).translate_general()
        self.assertNotIn(sympy.Symbol('mu_2'), reduced.parameter_values)
        self.assertEqual({sympy.Symbol('e_0'): sympy.Integer(1),
                          sympy.Symbol('k_1'): sympy.Integer(1)},
                         reduced.normalisations)
        self.assertEqual(sympy.Integer(5),
                         reduced.original_system.parameter_values[sympy.Symbol('e_0')])

    def test_dropping_the_auxiliaries_drops_their_values(self):
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3, 'k_m1': 4, 'e_0': 5})
        reduced = ODETranslator(system).translate_general(include_auxiliaries=False)
        self.assertNotIn(sympy.Symbol('mu_2'), reduced.parameter_values)
        self.assertIn(sympy.Symbol('kappa_1'), reduced.parameter_values)

    def test_the_parameter_scheme_records_the_units_it_chose(self):
        # It normalises every auxiliary, so it has the most to record, not the least.
        # Keeping none of the auxiliaries afterwards is a separate fact: what is recorded
        # is which *original* symbols the choice pins, and those exist either way.
        system = self.system()
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.PARAMETER, translator.scheme())

        reduced = translator.translate()
        self.assertEqual({sympy.Symbol('e_0'): sympy.Integer(1),
                          sympy.Symbol('k_1'): sympy.Integer(1)},
                         reduced.normalisations)
        # And it keeps none of the auxiliaries, which is the fact that used to be
        # confused with having nothing to record.
        self.assertEqual((), reduced.auxiliary_names)

    def test_every_reduction_records_what_its_translator_reports(self):
        systems = {
            'mm two variable': self.system(),
            'predator-prey': ODESystem.from_equations(
                ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                 'dp/dt = s*p*(1 - h*p / n)']),
            'HL 6.6': ODESystem.from_equations(
                ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                 'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']),
            'HL 6.4': ODESystem.from_equations(
                ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']),
            'decay': ODESystem.from_equations(['dn/dt = -n/tc']),
            'enzyme chain': ChemicalReactionNetwork.from_diagram(
                'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system(),
        }
        for label, system in systems.items():
            translator = ODETranslator(system)
            with self.subTest(system=label, scheme=str(translator.scheme())):
                self.assertEqual(dict(translator.normalisations()),
                                 dict(translator.translate().normalisations))

    def test_declining_to_normalise_records_nothing(self):
        # The other direction, so the test above cannot be satisfied by recording
        # something unconditionally.
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        translator = ODETranslator(system)
        self.assertTrue(translator.normalisations())
        self.assertEqual(
            {}, dict(translator.translate_general(normalise_parameters=False).normalisations))

    def test_the_dependent_variable_scheme_propagates_too(self):
        system = ODESystem.from_equations(['dz_1/dt = a*z_1*(1+z_1*z_2)',
                                           'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        system.update_parameter_values({'a': 7})
        translator = ODETranslator(system)
        self.assertEqual(translator.scheme(), ReductionScheme.DEP_VAR)
        reduced = translator.translate_dep_var()
        # `a` multiplies a whole right-hand side, so the scaling leaves it alone: it is
        # its own invariant, keeps its name, and so keeps its value.
        a = sympy.Symbol('a')
        self.assertEqual(a, reduced.named_symbols[a])
        self.assertEqual(reduced.parameter_values[a], sympy.Integer(7))

        # Asked to rename it, the value follows it to the generated name.
        renaming = ODETranslator(system, naming_scheme={'rename_unchanged_symbols': True})
        renamed = renaming.translate_dep_var()
        self.assertEqual(a, renamed.named_symbols[sympy.Symbol('kappa_1')])
        self.assertEqual(renamed.parameter_values[sympy.Symbol('kappa_1')], sympy.Integer(7))

    def test_every_scheme_values_exactly_its_known_parameters(self):
        # The invariant across all three: a reduced parameter has a value exactly when the
        # monomial it stands for does, and nothing else is given one.
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3, 'k_m1': 4, 'e_0': 5})
        translator = ODETranslator(system)
        for name, reduce in [(ReductionScheme.PARAMETER,
                              translator.translate_parameter),
                             (ReductionScheme.GENERAL,
                              translator.translate_general)]:
            with self.subTest(scheme=name):
                reduced = reduce()
                named = reduced.named_symbols
                expected = {symbol for symbol in reduced.parameters
                            if system.value_of(named[symbol]) is not None}
                self.assertEqual(set(reduced.parameter_values), expected)


class TestGeneratedNameClashes(TestCase):
    '''
    The original and the reduced system are different namespaces, and `desr.numerics` maps
    between them, so one spelling meaning two quantities is not cosmetic: a `known_values`
    entry would not say which was meant.  A generated name landing on a symbol the original
    already has is refused.
    '''

    def test_a_parameter_already_called_kappa_1_is_refused(self):
        # It used to reduce quietly, and the reduced `kappa_1` was an invariant monomial in
        # the original `c_1` and `kappa_1` -- same spelling, different quantity.
        system = ODESystem.from_equations(['dx/dt = kappa_1*x*y',
                                           'dy/dt = c_1*(1-x)*(1-y)'])
        translator = ODETranslator(system)
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        message = str(caught.exception)
        self.assertIn('kappa_1', message)
        self.assertIn('naming_scheme', message)

    def minted(self):
        # An initial condition mints `c_0` from the variable `c`.  It needs enough
        # parameters that one survives the reduction to be named.
        system = ODESystem.from_equations(['dc/dt = -k_1*c*s + k_2*p',
                                           'ds/dt = k_1*c*s - k_3*s',
                                           'dp/dt = k_3*s - k_2*p'])
        system.update_initial_conditions('c(0) = c_0')
        system.reorder_parameters(['k_1', 'k_2', 'k_3', 'c_0'])
        return system

    def test_a_naming_scheme_colliding_with_a_minted_name_is_refused(self):
        # A naming scheme of 'c_' counted from 0 generates `c_0` as well.
        translator = ODETranslator(self.minted(), naming_scheme={'parameters': 'c_'},
                                   new_indices_start_at=0)
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        self.assertIn('c_0', str(caught.exception))

    def test_counted_from_one_the_same_pattern_misses_it(self):
        # An initial value is `c_0`, and the names a reduction makes start at 1.
        reduced = ODETranslator(self.minted(), naming_scheme={'parameters': 'c_'}).translate()
        self.assertIn(sympy.Symbol('c_1'), reduced.parameters)

    def test_a_scheme_whose_names_are_all_normalised_out_cannot_clash(self):
        # Two parameters and two scaling symmetries, so no reduced parameter is generated
        # at all and there is nothing to collide with.
        system = ODESystem.from_equations(['dc/dt = -k_1*c*s', 'ds/dt = k_1*c*s'])
        system.update_initial_conditions('c(0) = c_0')
        translator = ODETranslator(system, naming_scheme={'parameters': 'c_'})
        reduced = translator.translate()
        self.assertEqual(set(system.symbols) & set(reduced.symbols), set())

    def test_a_scheme_that_avoids_the_clash_is_accepted(self):
        system = ODESystem.from_equations(['dx/dt = kappa_1*x*y',
                                           'dy/dt = c_1*(1-x)*(1-y)'])
        translator = ODETranslator(system, naming_scheme={'parameters': 'theta'})
        reduced = translator.translate()
        self.assertTrue(reduced.is_reduced)

    def test_keeping_the_systems_own_clock_is_not_a_clash(self):
        # The general and dependent-variable schemes retain the independent variable on
        # purpose, so that one shared name is allowed.
        equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        system = ODESystem.from_equations(equations)
        reduced = ODETranslator(system).translate()
        self.assertEqual(reduced.independent_variable, system.independent_variable)

    def test_an_ordinary_reduction_is_unaffected(self):
        equations = 'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'
        system = ODESystem.from_equations(equations.split(';'))
        reduced = ODETranslator(system).translate()
        self.assertEqual(set(system.symbols) & set(reduced.symbols), set())


class TestExplicitNamesAreTheCallersChoice(TestCase):
    '''
    Only a *generated* name can clash by accident.  Reusing the original letters on purpose
    is a real thing to want: Hubert & Labahn write their reduced predator-prey system in
    𝔫 and 𝔭, the original letters in fraktur.
    '''

    EQUATIONS = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']

    def system(self):
        system = ODESystem.from_equations(self.EQUATIONS)
        system.reorder_symbols(['K', 'h', 'r', 'd', 'k', 's', 't', 'n', 'p'])
        return system

    def test_explicitly_reusing_the_original_dependent_names_is_allowed(self):
        system = self.system()
        translator = ODETranslator(system, naming_scheme={'parameters': 'c', 'independent': 't',
                                   'dependents': ['n', 'p']})
        reduced = translator.translate_parameter()
        self.assertEqual(set(map(str, reduced.dependents)), {'n', 'p'})

    def test_a_generated_name_landing_on_an_original_is_still_refused(self):
        # Same system, but `n` arrives from the pattern rather than from a list.
        system = ODESystem.from_equations(['dx/dt = n_1*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        translator = ODETranslator(system,
                                                   naming_scheme={'parameters': 'n'})
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        self.assertIn('n_1', str(caught.exception))

    def test_an_explicit_independent_variable_name_is_allowed(self):
        system = self.system()
        translator = ODETranslator(system, naming_scheme={'parameters': 'c', 'independent': 't',
                                   'dependents': ['n', 'p']})
        reduced = translator.translate_parameter()
        self.assertEqual(str(reduced.independent_variable), 't')


class TestExtendFromWrittenInvariants(TestCase):
    '''
    An invariant is said by writing it.  The exponent matrix still works, but its rows are
    positions in the variable order, so the same matrix means different monomials after a
    reorder -- and nothing in it records which invariants were intended.
    '''

    EQUATIONS = 'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'.split(';')

    def translator(self, parameter_order=None):
        system = ODESystem.from_equations(self.EQUATIONS)
        if parameter_order is not None:
            system.reorder_parameters(parameter_order)
        return system, ODETranslator(system)

    def test_a_list_of_expressions(self):
        system, translator = self.translator()
        h, p, d, r, t = sympy.symbols('h p d r t')
        extended = translator.copy()
        extended.extend_from_invariants([r * t, h * p / d])
        self.assertLessEqual({r * t, h * p / d}, set(extended.invariant_monomials()))

    def test_a_list_of_strings(self):
        system, translator = self.translator()
        extended = translator.copy()
        extended.extend_from_invariants(['r*t', 'h*p/d'])
        self.assertLessEqual({sympy.sympify('r*t'), sympy.sympify('h*p/d')}, set(extended.invariant_monomials()))

    def test_one_expression_need_not_be_wrapped(self):
        system, translator = self.translator()
        extended = translator.copy()
        extended.extend_from_invariants(sympy.sympify('h*p/d'))
        self.assertIn(sympy.sympify('h*p/d'), list(extended.invariant_monomials()))

    def test_one_string_need_not_be_wrapped(self):
        system, translator = self.translator()
        extended = translator.copy()
        extended.extend_from_invariants('h*p/d')
        self.assertIn(sympy.sympify('h*p/d'), list(extended.invariant_monomials()))

    def test_the_exponent_matrix_still_works(self):
        system, translator = self.translator()
        matrix = sympy.Matrix([monomial_to_powers(sympy.sympify('h*p/d'),
                                                  list(system.symbols))]).T
        extended = translator.copy()
        extended.extend_from_invariants(matrix)
        self.assertIn(sympy.sympify('h*p/d'), list(extended.invariant_monomials()))

    def test_it_changes_the_translator_and_a_copy_keeps_the_original(self):
        system, translator = self.translator()
        before = translator.herm_mult
        kept = translator.copy()
        self.assertIsNone(translator.extend_from_invariants('h*p/d'))
        self.assertNotEqual(before, translator.herm_mult)
        self.assertEqual(before, kept.herm_mult)

    def test_the_result_is_a_change_of_basis_of_the_same_invariants(self):
        # V stays unimodular, its auxiliary block is untouched, and A V is still [H, 0]:
        # so the new invariants generate exactly the old ones.
        system, translator = self.translator()
        before = translator.copy()
        translator.extend_from_invariants(['r*t', 'h*p/d'])
        self.assertEqual(1, abs(translator.herm_mult.det()))
        self.assertEqual(before.herm_mult_i, translator.herm_mult_i)
        self.assertEqual(before.scaling_matrix * before.herm_mult,
                         translator.scaling_matrix * translator.herm_mult)
        # Each old invariant is an integer combination of the new, and the other way.
        change = before.inv_herm_mult_d * translator.herm_mult_n
        self.assertEqual(1, abs(change.det()))

    def test_the_columns_are_in_the_schemes_order(self):
        system, translator = self.translator()
        translator.extend_from_invariants(['h*p/d', 'r*t'])
        dependents, clock = set(system.dependents), system.independent_variable

        def kind(monomial):
            if clock in monomial.free_symbols:
                return 1
            return 2 if monomial.free_symbols & dependents else 0

        kinds = [kind(m) for m in translator.invariant_monomials()]
        self.assertEqual(sorted(kinds), kinds)

    def test_a_choice_no_basis_can_contain_is_refused_and_changes_nothing(self):
        system, translator = self.translator()
        before = translator.herm_mult
        square = sympy.sympify('h**2*p**2/d**2')
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants(square)
        self.assertIn('cannot be part of an integer basis', str(caught.exception))
        self.assertEqual(before, translator.herm_mult)
        # And a set where one is a product of the others.
        with self.assertRaises(ValueError):
            translator.extend_from_invariants(['r*t', 'h*p/d', 'h*p*r*t/d'])

    def test_the_two_forms_agree(self):
        system, translator = self.translator()
        matrix = sympy.Matrix([monomial_to_powers(sympy.sympify('h*p/d'),
                                                  list(system.symbols))]).T
        by_matrix, by_monomial = translator.copy(), translator.copy()
        by_matrix.extend_from_invariants(matrix)
        by_monomial.extend_from_invariants('h*p/d')
        self.assertEqual(tuple(by_matrix.invariant_monomials()),
                         tuple(by_monomial.invariant_monomials()))

    def test_a_written_invariant_survives_a_reorder(self):
        # The whole point.  The same thing written gives the same thing chosen.
        for order in (['K', 'd', 'h', 'k', 'r', 's'], ['s', 'r', 'k', 'h', 'd', 'K']):
            with self.subTest(order=''.join(order)):
                system, translator = self.translator(order)
                extended = translator.copy()
                extended.extend_from_invariants('h*p/d')
                self.assertIn(sympy.sympify('h*p/d'), list(extended.invariant_monomials()))

    def test_the_exponent_matrix_does_not_survive_a_reorder(self):
        # Why the monomial form exists: built against one order, the identical matrix
        # denotes `k*p/r` against another.
        system, translator = self.translator(['K', 'd', 'h', 'k', 'r', 's'])
        matrix = sympy.Matrix([monomial_to_powers(sympy.sympify('h*p/d'),
                                                  list(system.symbols))]).T
        reordered_system, reordered = self.translator(['s', 'r', 'k', 'h', 'd', 'K'])
        self.assertEqual(
            scale_action(reordered_system.symbols, matrix)[0],
            sympy.sympify('k*p/r'))

    def test_something_that_is_not_invariant_is_named(self):
        system, translator = self.translator()
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants('h*p')
        message = str(caught.exception)
        self.assertIn('h*p', message)
        self.assertIn('not an invariant', message)

    def test_a_sum_is_refused_as_not_a_monomial(self):
        system, translator = self.translator()
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants('h*p/d + r*t')
        self.assertIn('not a monomial', str(caught.exception))

    def test_an_unknown_symbol_is_refused_rather_than_ignored(self):
        # monomial_to_powers looks up only the variables it is given, so a stranger
        # contributes nothing and would silently denote a different invariant.
        system, translator = self.translator()
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants('h*p/dd')
        message = str(caught.exception)
        self.assertIn('dd', message)
        self.assertIn('does not act on', message)

    def test_a_fractional_power_is_refused_with_a_reason(self):
        system, translator = self.translator()
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants('sqrt(h*p/d)')
        self.assertIn('fractional power', str(caught.exception))

    def test_an_empty_choice_is_refused(self):
        system, translator = self.translator()
        with self.assertRaises(ValueError) as caught:
            translator.extend_from_invariants([])
        self.assertIn('No invariants', str(caught.exception))

class TestPassingAPrebuiltExpression(TestCase):
    '''
    Building the expression first and passing it in works.  The one way it quietly does
    not is `sympy.sympify`, which reads `E`, `I`, `S` and friends as sympy's own objects --
    and the result prints exactly like the right one.
    '''

    EQUATIONS = ['dS/dt = -k_1*E*S + k_m1*C',
                 'dE/dt = -k_1*E*S + k_m1*C + k_2*C',
                 'dC/dt = k_1*E*S - k_m1*C - k_2*C']

    def setUp(self):
        self.system = ODESystem.from_equations(self.EQUATIONS)
        self.translator = ODETranslator(self.system)

    def test_an_expression_built_with_sympify_expression_works(self):
        chosen = sympify_expression('E*k_1/k_2')
        extended = self.translator.copy()
        extended.extend_from_invariants(chosen)
        self.assertIn(chosen, list(extended.invariant_monomials()))

    def test_an_expression_built_from_symbols_works(self):
        E, k_1, k_2 = sympy.symbols('E k_1 k_2')
        extended = self.translator.copy()
        extended.extend_from_invariants(E * k_1 / k_2)
        self.assertIn(E * k_1 / k_2, list(extended.invariant_monomials()))

    def test_sympys_own_sympify_is_caught_and_the_cause_named(self):
        # `sympy.sympify('E*k_1/k_2')` has Euler's number where the enzyme should be, and
        # prints identically.  The only tell is that `E` is absent from free_symbols.
        wrong = sympy.sympify('E*k_1/k_2')
        self.assertNotIn(sympy.Symbol('E'), wrong.free_symbols)
        with self.assertRaises(ValueError) as caught:
            self.translator.extend_from_invariants(wrong)
        message = str(caught.exception)
        self.assertIn('sympify_expression', message)
        self.assertIn('print the same', message)

    def test_the_two_sympifications_print_the_same(self):
        # Which is why the error has to say what is wrong rather than show the expression.
        self.assertEqual(str(sympy.sympify('E*k_1/k_2')),
                         str(sympify_expression('E*k_1/k_2')))

    def test_a_numeric_factor_is_refused_separately(self):
        with self.assertRaises(ValueError) as caught:
            self.translator.extend_from_invariants(sympify_expression('2*E*k_1/k_2'))
        message = str(caught.exception)
        self.assertIn('without its factor of 2', message)
        self.assertNotIn('sympify_expression', message)

    def test_a_rational_factor_in_a_denominator_is_refused_too(self):
        with self.assertRaises(ValueError) as caught:
            self.translator.extend_from_invariants(sympify_expression('E*k_1/(2*k_2)'))
        self.assertIn('without its factor of', str(caught.exception))


class TestMurraySixTwenty(TestCase):
    '''
    Michaelis-Menten as Murray writes it, *Mathematical Biology I* 6.1 (6.20):

        u = s/s_0,  v = c/e_0,  tau = k_1 e_0 t
        lambda = k_2/(k_1 s_0),  K = K_m/s_0,  epsilon = e_0/s_0

        du/dtau         = -u + (u + K - lambda) v
        epsilon dv/dtau = u - (u + K) v

    `examples/michaelis_menten.py` reproduces this, and it had rotted: the mapping from
    the reduced parameters to Murray's names was wrong, so the tautologous constraint
    `K == lambda + (K - lambda)` survived as the false `epsilon == K` instead of
    disappearing.  Asserted here because a reduction that silently reparametrises to the
    wrong names is exactly the failure an example script cannot catch by running.
    '''

    def setUp(self):
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        system.add_definition('Km', '(k_m1 + k_2) / k_1')
        system.update_initial_conditions({'s': 's0'})
        system.reorder_symbols(['s0', 'e_0', 'k_1', 'k_2', 'k_m1', 'Km',
                                  't', 'c', 's'])
        self.system = system
        # Dependents come in the order (c, s), so Murray's names go (v, u).
        self.translator = ODETranslator(system, naming_scheme={'parameters': 'c', 'independent': 'tau',
                                   'dependents': ['v', 'u']})

    def murrays_groups(self):
        '''The two column operations that take the reduction to Murray's groups.'''
        clock = self.translator.column_of('k_1*s0*t')
        epsilon = self.translator.column_of('e_0/s0')
        complexed = self.translator.column_of('c/s0')
        self.translator.multiplier_add_columns(clock, epsilon)
        self.translator.multiplier_add_columns(complexed, epsilon, power=-1)
        return clock, epsilon, complexed

    def test_the_invariants_before_any_operation(self):
        named = dict(zip(map(str, self.translator.invariant_names()),
                         self.translator.invariant_monomials()))
        self.assertEqual(named['c_1'], sympify_expression('e_0/s0'))
        self.assertEqual(named['c_2'], sympify_expression('k_2/(k_1*s0)'))
        self.assertEqual(named['c_3'], sympify_expression('k_m1/(k_1*s0)'))
        self.assertEqual(named['c_4'], sympify_expression('Km/s0'))

    def test_the_two_operations_give_murrays_groups(self):
        self.murrays_groups()
        named = dict(zip(map(str, self.translator.invariant_names()),
                         self.translator.invariant_monomials()))
        self.assertEqual(named['tau'], sympify_expression('e_0*k_1*t'))
        self.assertEqual(named['u'], sympify_expression('s/s0'))
        self.assertEqual(named['v'], sympify_expression('c/e_0'))

    def test_the_parameter_names_follow_the_monomials(self):
        # The order of the c_i follows the variable order, so the mapping is read off
        # rather than remembered.  This is the assertion the example lacked.
        self.murrays_groups()
        named = dict(zip(map(str, self.translator.invariant_names()),
                         self.translator.invariant_monomials()))
        self.assertEqual(named['c_1'], sympify_expression('e_0/s0'))      # epsilon
        self.assertEqual(named['c_2'], sympify_expression('k_2/(k_1*s0)'))  # lambda
        self.assertEqual(named['c_4'], sympify_expression('Km/s0'))       # K

    def test_the_renaming_leaves_no_definition(self):
        # Km's definition reduces to c3 := c1 + c2.  Under Murray's names it reads
        # K := L + (K - L), a tautology, and disappears.  A definition surviving the
        # substitution means the names do not match the monomials, which is how the
        # example's error announced itself.
        self.murrays_groups()
        reduced = self.translator.translate()
        self.assertEqual(len(reduced.definitions), 1)
        self.assertEqual(reduced.constraints, [])
        renamed = reduced.subs(dict(zip(
            self.translator.invariant_names(),
            ['epsilon', 'L', 'K - L', 'K'])))
        self.assertEqual(renamed.definitions, {})
        self.assertEqual(renamed.constraints, [])
        self.assertEqual(set(map(str, renamed.parameters)), {'K', 'L', 'epsilon'})

    def test_the_wrong_mapping_leaves_a_definition(self):
        # The error as it stood, pinned so the tell is on record: epsilon := K.
        self.murrays_groups()
        reduced = self.translator.translate()
        renamed = reduced.subs(dict(zip(
            self.translator.invariant_names(),
            ['K', 'K - L', 'L', 'epsilon'])))
        self.assertNotEqual(renamed.definitions, {})

    def test_the_equations_are_murrays(self):
        self.murrays_groups()
        reduced = self.translator.translate()
        renamed = reduced.subs(dict(zip(
            self.translator.invariant_names(),
            ['epsilon', 'L', 'K - L', 'K'])))
        u, v, K, L, epsilon = sympy.symbols('u v K L epsilon')
        derivatives = renamed.derivative_dict

        # du/dtau = -u + (u + K - lambda) v
        self.assertEqual(sympy.simplify(derivatives[u] - (-u + (u + K - L) * v)), 0)
        # epsilon dv/dtau = u - (u + K) v
        self.assertEqual(
            sympy.simplify(epsilon * derivatives[v] - (u - (u + K) * v)), 0)

    def test_the_substrate_starts_at_one(self):
        self.murrays_groups()
        reduced = self.translator.translate()
        self.assertEqual(reduced.initial_conditions[sympy.Symbol('u')],
                         sympy.Integer(1))


class TestAnInitialConditionThatIsAMonomial(TestCase):
    '''
    A reduced system's initial condition need not be a single symbol.  Once a column
    operation changes what a dependent is measured in, `v(0)` comes out as a monomial in
    two reduced parameters -- `kappa_5/kappa_1` -- and two things went wrong with that:

    - `update_initial_conditions` added the whole expression to the symbol list, making a
      "parameter" that is not a variable at all, which the next `subs` died on inside
      `_variable_sanity_check`;
    - `subs` substituted into initial condition *values* only inside its
      dependent-variable renaming loop, so renaming only parameters left the initial
      conditions written in the old names, keeping stale symbols alive.

    Both are reachable only with a second initial condition *and* a column operation,
    which is why they survived until a zero initial condition was stateable.
    '''

    def setUp(self):
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        system.add_definition('Km', '(k_m1 + k_2) / k_1')
        system.update_initial_conditions({'s': 's0', 'c': 0})
        system.reorder_symbols(['s0', 'e_0', 'k_1', 'k_2', 'k_m1', 'Km', 'c_0',
                                  't', 'c', 's'])
        self.system = system
        self.translator = ODETranslator(system, naming_scheme={'parameters': 'kappa', 'independent': 'tau',
                                   'dependents': ['v', 'u']})
        # Measure the complex in units of the enzyme, which is what makes v(0) a ratio.
        self.translator.multiplier_add_columns(
            self.translator.column_of('c/s0'),
            self.translator.column_of('e_0/s0'), power=-1)

    def test_the_initial_condition_really_is_a_monomial(self):
        reduced = self.translator.translate()
        self.assertEqual(reduced.initial_conditions[sympy.Symbol('v')],
                         sympify_expression('kappa_5/kappa_1'))

    def test_the_expression_is_not_added_as_a_parameter(self):
        reduced = self.translator.translate()
        for parameter in reduced.parameters:
            with self.subTest(parameter=parameter):
                self.assertIsInstance(parameter, sympy.Symbol)

    def test_every_symbol_of_the_reduced_system_is_a_single_symbol(self):
        reduced = self.translator.translate()
        self.assertTrue(all(isinstance(symbol, sympy.Symbol)
                            for symbol in reduced.symbols))

    def test_renaming_only_parameters_reaches_the_initial_condition(self):
        reduced = self.translator.translate()
        renamed = reduced.subs({'kappa_1': 'epsilon', 'kappa_5': 'gamma'})
        self.assertEqual(renamed.initial_conditions[sympy.Symbol('v')],
                         sympify_expression('gamma/epsilon'))

    def test_no_stale_symbol_survives_the_renaming(self):
        reduced = self.translator.translate()
        renamed = reduced.subs({'kappa_1': 'epsilon', 'kappa_5': 'gamma'})
        self.assertNotIn(sympy.Symbol('kappa_1'), renamed.symbols)
        self.assertNotIn(sympy.Symbol('kappa_5'), renamed.symbols)

    def test_the_value_face_gives_the_zero_through_the_monomial(self):
        # gamma is zero, so v(0) = gamma/epsilon is zero whatever epsilon is.  This is the
        # zero initial condition arriving at the far end of the reduction.
        reduced = self.translator.translate()
        self.assertEqual(reduced.initial_condition_values[sympy.Symbol('v')],
                         sympy.Integer(0))

    def test_substituting_the_known_zero_removes_the_group(self):
        reduced = self.translator.translate()
        renamed = reduced.subs({'kappa_1': 'epsilon', 'kappa_5': 'gamma'})
        final = renamed.subs({'gamma': 0})
        self.assertEqual(final.initial_conditions[sympy.Symbol('v')],
                         sympy.Integer(0))
        self.assertNotIn(sympy.Symbol('gamma'), final.parameters)

    def test_substituting_a_nonzero_value_is_refused(self):
        # gamma is known to be 0.  Substituting 1 would contradict that, and would fix a
        # unit besides; a number other than 0 is refused before either matters.
        reduced = self.translator.translate()
        renamed = reduced.subs({'kappa_5': 'gamma'})
        with self.assertRaises(ValueError) as caught:
            renamed.subs({'gamma': 1})
        self.assertIn('update_parameter_values', str(caught.exception))


class TestFourVariableWithZeroInitialConditions(TestCase):
    '''
    Four-variable Michaelis-Menten with the complex and the product starting at nothing,
    as `examples/michaelis_menten.py` does it.  Both zeros have to reach the reduced
    system, and neither may be a thing the reduction divides by.
    '''

    TEX = '\n'.join([r'\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\',
                     r'\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\',
                     r'\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\',
                     r'\frac{dP}{dt} &= k_2 C'])

    def setUp(self):
        system = ODESystem.from_tex(self.TEX)
        system.update_initial_conditions(['S(0) = S_0', 'E(0) = E_0',
                                          'C(0) = 0', 'P(0) = 0'])
        system.reorder_parameters(['S_0', 'k_1', 'k_2', 'k_m1',
                                   'E_0', 'C_0', 'P_0'])
        self.system = system
        self.translator = ODETranslator(system)

    def test_the_zeros_are_recorded_against_minted_symbols(self):
        self.assertEqual(self.system.parameter_values,
                         {sympy.Symbol('C_0'): sympy.Integer(0),
                          sympy.Symbol('P_0'): sympy.Integer(0)})

    def test_the_order_stays_canonical(self):
        # `reorder_parameters` moves only the parameter block, so the layout the parameter
        # scheme needs survives -- unlike reordering the whole symbol list by hand.
        self.assertEqual(
            list(self.system.symbols),
            list(self.system.parameters) + [self.system.independent_variable]
            + list(self.system.dependents))

    def test_the_parameter_scheme_still_applies(self):
        self.assertEqual(self.translator.scheme(),
                         ReductionScheme.PARAMETER)

    def test_the_reduction_divides_by_the_front_of_the_order_only(self):
        self.assertEqual(self.translator.symbols_that_must_not_be_zero('forward'),
                         tuple(sympy.symbols('S_0 k_1')))

    def test_neither_zero_valued_symbol_is_divided_by(self):
        must_not_be_zero = self.translator.symbols_that_must_not_be_zero('forward')
        for symbol in (sympy.Symbol('C_0'), sympy.Symbol('P_0')):
            with self.subTest(symbol=symbol):
                self.assertNotIn(symbol, must_not_be_zero)

    def test_the_clock_matches_the_two_variable_section(self):
        named = dict(zip(map(str, self.translator.invariant_names()),
                         self.translator.invariant_monomials()))
        self.assertEqual(named['tau'], sympify_expression('S_0*k_1*t'))

    def test_both_zeros_reach_the_reduced_system(self):
        reduced = self.translator.translate()
        values = reduced.initial_condition_values
        # The substrate starts at one, the complex and the product at nothing.
        self.assertEqual(sorted(map(str, values)), ['nu_1', 'nu_3', 'nu_4'])
        self.assertEqual(values[sympy.Symbol('nu_4')], sympy.Integer(1))
        self.assertEqual(values[sympy.Symbol('nu_1')], sympy.Integer(0))
        self.assertEqual(values[sympy.Symbol('nu_3')], sympy.Integer(0))

    def test_the_zeros_are_derived_not_restated(self):
        # Each zero is the value of the invariant that holds C_0 or P_0 in its numerator,
        # worked out from the original values rather than asserted again.
        reduced = self.translator.translate()
        zero_valued = {parameter for parameter, value
                       in reduced.parameter_values.items() if value == 0}
        self.assertEqual(len(zero_valued), 2)
        self.assertTrue(zero_valued <= set(reduced.initial_conditions.values()))


class TestFourVariableImposedInvariants(TestCase):
    '''
    The reduction `examples/michaelis_menten.py` builds by imposing a choice of invariants
    and rearranging into the parameter scheme by hand.  It is the same reduction as
    `docs/source/examples/mm_four_variable.rst`, and every index in it is derived.
    '''

    TEX = TestFourVariableWithZeroInitialConditions.TEX
    CHOICE = ['C*k_1/k_2', 'P*k_1/k_m1']

    def setUp(self):
        self.system = ODESystem.from_tex(self.TEX)
        self.translator = ODETranslator(self.system)

    def test_the_choice_is_honoured(self):
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        self.assertLessEqual({sympify_expression('C*k_1/k_2'), sympify_expression('P*k_1/k_m1')}, set(chosen.invariant_monomials()))

    def test_none_of_the_six_is_a_parameter_yet(self):
        # Which is why a column operation is needed before the parameter scheme has
        # anything to reduce.
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        variables = set(self.system.variables)
        for monomial in chosen.invariant_monomials():
            with self.subTest(monomial=monomial):
                self.assertTrue(monomial.free_symbols & variables)

    def test_one_column_operation_exposes_a_parameter(self):
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        chosen.multiplier_add_columns(chosen.column_of('P*k_1/k_m1'),
                                      chosen.column_of('P*k_1/k_2'), power=-1)
        self.assertIn(sympify_expression('k_2/k_m1'),
                      list(chosen.invariant_monomials()))

    def test_the_hand_rolled_extension_agrees_with_the_library(self):
        # The script shows the Smith normal form of W_d P for the paper.  It reaches the
        # same invariants, in a different column order -- asserted rather than claimed.
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        exponents = sympy.Matrix(
            [monomial_to_powers(sympify_expression(m), list(self.system.symbols))
             for m in self.CHOICE]).T
        WdP = self.translator.inv_herm_mult_d * exponents
        _, row_ops, _ = smith_normal_form(WdP)
        col_ops = sympy.Matrix.hstack(WdP, row_ops.inv()[:, len(self.CHOICE):])
        by_hand = ODETranslator(
            self.system, scaling_matrix=self.translator.scaling_matrix,
            hermite_multiplier=sympy.Matrix.hstack(
                self.translator.herm_mult_i,
                self.translator.herm_mult_n * col_ops))
        self.assertEqual(sorted(map(str, by_hand.invariant_monomials())),
                         sorted(map(str, chosen.invariant_monomials())))

    def test_one_column_operation_and_the_order_give_the_parameter_scheme(self):
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        chosen.multiplier_add_columns(chosen.column_of('P*k_1/k_m1'),
                                      chosen.column_of('P*k_1/k_2'), power=-1)
        self.assertNotEqual(ReductionScheme.PARAMETER, chosen.scheme())
        chosen.order_invariant_columns()
        self.assertEqual(ReductionScheme.PARAMETER, chosen.scheme())

    def test_the_result_is_the_doc_pages_one_parameter_system(self):
        chosen = self.translator.copy()
        chosen.extend_from_invariants(self.CHOICE)
        chosen.multiplier_add_columns(chosen.column_of('P*k_1/k_m1'),
                                      chosen.column_of('P*k_1/k_2'), power=-1)
        chosen.order_invariant_columns()
        chosen.set_naming_scheme({'parameters': 'c', 'independent': 't',
                                  'dependents': ['C', 'E', 'P', 'S']})
        reduced = chosen.translate().subs({'c_1': 'alpha'})
        C, E, P, S, alpha = sympy.symbols('C E P S alpha')
        derivatives = reduced.derivative_dict
        self.assertEqual(set(map(str, reduced.parameters)), {'alpha'})
        self.assertEqual(sympy.simplify(derivatives[C] - (-C - C / alpha + E * S)), 0)
        self.assertEqual(sympy.simplify(derivatives[P] - C), 0)
        self.assertEqual(sympy.simplify(derivatives[S] - (C / alpha - E * S)), 0)


class TestMurraySixThirteenAsThePageDoesIt(TestCase):
    '''
    `docs/source/examples/mm_init_cond.rst` claimed Murray (6.13) including `v(0) = 0` in
    its closing maths block, while never telling desr that `c(0) = 0` -- so the reduced
    system it printed only ever had `u(0) = 1` and the zero was written in by hand.  Now
    it is computed, and the page's two column operations are what get there.
    '''

    def setUp(self):
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        system.add_definition('K_m', '(k_m1 + k_2) / k_1')
        system.update_initial_conditions({'s': 's_0', 'c': 0})
        system.reorder_symbols(['s_0', 'e_0', 'k_1', 'k_2', 'k_m1', 'K_m', 'c_0',
                                  't', 's', 'c'])
        self.system = system
        self.translator = ODETranslator(system, naming_scheme={'parameters': 'kappa', 'independent': 'tau',
                                   'dependents': ['u', 'v']})
        self.translator.multiplier_add_columns(
            self.translator.column_of('k_1*s_0*t'),
            self.translator.column_of('e_0/s_0'))
        self.translator.multiplier_add_columns(
            self.translator.column_of('c/s_0'),
            self.translator.column_of('e_0/s_0'), power=-1)

    def test_the_column_numbers_the_page_prints(self):
        fresh = ODETranslator(self.system, naming_scheme={'parameters': 'kappa',
                                        'independent': 'tau',
                                        'dependents': ['u', 'v']})
        self.assertEqual((fresh.column_of('k_1*s_0*t'),
                          fresh.column_of('e_0/s_0'),
                          fresh.column_of('c/s_0')), (7, 2, 9))

    def test_the_zero_valued_symbol_is_not_divided_by(self):
        fresh = ODETranslator(self.system)
        self.assertEqual(fresh.symbols_that_must_not_be_zero('forward'),
                         tuple(sympy.symbols('s_0 k_1')))

    def test_murrays_groups(self):
        named = dict(zip(map(str, self.translator.invariant_names()),
                         self.translator.invariant_monomials()))
        self.assertEqual(named['tau'], sympify_expression('e_0*k_1*t'))
        self.assertEqual(named['u'], sympify_expression('s/s_0'))
        self.assertEqual(named['v'], sympify_expression('c/e_0'))

    def test_the_initial_complex_is_a_ratio_and_still_zero(self):
        reduced = self.translator.translate()
        self.assertEqual(reduced.initial_conditions[sympy.Symbol('v')],
                         sympify_expression('kappa_5/kappa_1'))
        self.assertEqual(reduced.initial_condition_values[sympy.Symbol('v')],
                         sympy.Integer(0))

    def test_substituting_the_known_zero_gives_murrays_three_groups(self):
        reduced = self.translator.translate()
        named = reduced.subs({'kappa_1': 'epsilon', 'kappa_2': 'L',
                              'kappa_3': 'K-L', 'kappa_4': 'K', 'kappa_5': 'gamma'})
        self.assertEqual(named.constraints, [])
        final = named.subs({'gamma': 0})
        self.assertEqual(set(map(str, final.parameters)), {'K', 'L', 'epsilon'})
        self.assertEqual(final.initial_conditions[sympy.Symbol('v')],
                         sympy.Integer(0))
        self.assertEqual(final.initial_conditions[sympy.Symbol('u')],
                         sympy.Integer(1))

    def test_the_equations_are_murrays_six_thirteen(self):
        reduced = self.translator.translate()
        named = reduced.subs({'kappa_1': 'epsilon', 'kappa_2': 'L',
                              'kappa_3': 'K-L', 'kappa_4': 'K', 'kappa_5': 'gamma'}
                             ).subs({'gamma': 0})
        u, v, K, L, epsilon = sympy.symbols('u v K L epsilon')
        derivatives = named.derivative_dict
        self.assertEqual(sympy.simplify(derivatives[u] - (-u + (u + K - L) * v)), 0)
        self.assertEqual(
            sympy.simplify(epsilon * derivatives[v] - (u - (u + K) * v)), 0)


class TestTheTranslatorRemembersItsSystem(TestCase):
    '''
    A translator built from a system holds that system, so reducing it does not mean
    handing the same system back.  The key is turned once.
    '''

    EQUATIONS = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def test_the_remembered_system_is_a_copy(self):
        '''
        The scaling matrix and the multiplier describe the system as it was when the
        translator was built, so a later edit is not one the translator could honour.
        Holding a copy makes that plain instead of letting half an edit through.
        '''
        system = self.system()
        translator = ODETranslator(system)
        self.assertIsNot(system, translator.system)
        self.assertEqual(tuple(system.symbols), tuple(translator.system.symbols))

        system.update_parameter_values({'K': 4})
        self.assertEqual({}, translator.system.parameter_values)

    def test_dimensions_have_to_be_declared_before_the_translator_is_built(self):
        '''
        The case the rule is felt in.  Declaring a physical dimension changes no matrix
        and no reduction, so it is tempting to do it afterwards -- but the translator
        reports on the system it holds, and that one was never told.
        '''
        equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

        late = ODESystem.from_equations(equations)
        translator = ODETranslator(late)
        late.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        self.assertEqual({'units': 2, 'dimensions': None},
                         translator.num_units_and_dimensions())

        early = ODESystem.from_equations(equations)
        early.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        self.assertEqual({'units': 2, 'dimensions': 2},
                         ODETranslator(early).num_units_and_dimensions())

    def test_the_reduction_itself_is_the_same_either_way(self):
        # Why declaring late is a reporting mistake and not a mathematical one: the
        # dimensions are an overlay, and the matrices do not depend on them.
        equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        plain = ODESystem.from_equations(equations)
        declared = ODESystem.from_equations(equations)
        declared.set_dimensions({'t': 'time', 'e_0': 'concentration'})

        first = ODETranslator(plain)
        second = ODETranslator(declared)
        self.assertEqual(first.scaling_matrix, second.scaling_matrix)
        self.assertEqual(first.herm_mult, second.herm_mult)
        self.assertEqual(first.translate(), second.translate())

    def test_a_reduction_carries_the_system_it_reduced(self):
        system = self.system()
        reduced = ODETranslator(system).translate()
        self.assertIsNot(system, reduced.original_system)
        self.assertEqual(tuple(system.symbols),
                         tuple(reduced.original_system.symbols))
        # and the monomials it records are written in those symbols
        named = set().union(*(m.free_symbols for m in reduced.named_symbols.values()))
        self.assertTrue(named <= set(reduced.original_system.symbols))


class TestDimensionTable(TestCase):
    '''
    Every symbol a reduction introduces is a unit, or the value of one of the caller's
    quantities measured in those units.  The table says which, so that a reader never
    has to decode a block name.

    The rows are the reduced system's symbols.  That is what keeps the categories
    apart: `x` appears in the *denotes* column and never as a row, so it is never a
    unit and a symbol at once.
    '''

    ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'
    MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                        'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def enzyme(self, declare=True):
        system = ChemicalReactionNetwork.from_diagram(
            self.ENZYME_CHAIN).to_ode_system()
        if declare:
            system.set_dimensions({'t': 'time', 'e': 'concentration',
                                   'f': 'concentration', 'x': 'concentration'})
        return system

    def table(self, system):
        return ODETranslator(system).dimension_table()

    def test_the_units_are_the_auxiliaries_and_the_rest_are_scale_invariant(self):
        system = self.enzyme()
        translator = ODETranslator(system)
        table = translator.dimension_table()

        self.assertEqual(len(system.symbols), len(table))
        self.assertEqual([True] * translator.r + [False] * (len(table) - translator.r),
                         [row['is_auxiliary'] for row in table])
        # Scale-invariant means A e = 0 for the column's exponents e.
        for row in table:
            with self.subTest(symbol=str(row['symbol'])):
                exponents = sympy.Matrix(
                    monomial_to_powers(row['monomial'], list(system.symbols)))
                self.assertEqual((translator.scaling_matrix * exponents).is_zero_matrix,
                                 row['is_scale_invariant'])
                self.assertNotEqual(row['is_auxiliary'], row['is_scale_invariant'])

    def test_a_row_denotes_a_monomial_in_the_callers_symbols(self):
        # Never a substituted number.  y1 = e*k_0_1/k_2_3 is dimensionless; y1 = e is
        # false as written, and is what substituting the normalisations would print.
        system = self.enzyme()
        for row in self.table(system):
            with self.subTest(symbol=str(row['symbol'])):
                self.assertTrue(
                    row['monomial'].free_symbols <= set(system.symbols))
                self.assertNotIn(row['symbol'], row['monomial'].free_symbols)

    def test_every_scale_invariant_column_is_dimensionless(self):
        # An invariant is invariant under the changes of unit too, so it carries no
        # dimension.  That is what makes it a number a reader can quote.
        for declare in (True, False):
            system = self.enzyme(declare=declare)
            for row in self.table(system):
                if row['is_scale_invariant']:
                    with self.subTest(declared=declare, symbol=str(row['symbol'])):
                        self.assertEqual(1, row['dimension'])

    def test_one_dimension_can_carry_several_units(self):
        # Three concentration units, one concentration dimension: the equations never
        # force the three branches of the chain to share a scale.
        system = self.enzyme()
        units = [row for row in self.table(system) if row['is_auxiliary']]
        concentration = sympy.Symbol('concentration')
        self.assertEqual(3, sum(row['dimension'] == concentration for row in units))
        self.assertEqual(
            {'units': 4, 'dimensions': 2},
            ODETranslator(system).num_units_and_dimensions())

    def test_a_scale_invariant_column_names_the_symbol_it_measures(self):
        system = self.enzyme()
        measured = {str(row['symbol']): row['measures'] for row in self.table(system)
                    if row['is_scale_invariant']}
        self.assertEqual(sympy.Symbol('t'), measured['tau'])
        self.assertEqual(sympy.Symbol('e'), measured['nu_1'])

    def test_a_scale_invariant_column_is_its_symbol_divided_by_its_unit(self):
        # The sentence the two halves of the table make together, checked as algebra.
        # Substituting what each auxiliary denotes turns y1 = e / x1 into an identity,
        # which is what makes "e, measured in x1" a statement rather than a gloss.
        system = self.enzyme()
        table = self.table(system)
        denotes = {row['symbol']: row['monomial'] for row in table}
        for row in table:
            if row['is_scale_invariant'] and row['measures'] is not None:
                with self.subTest(symbol=str(row['symbol'])):
                    unit = row['measured_in'].subs(denotes, simultaneous=True)
                    self.assertEqual(
                        0, sympy.simplify(row['monomial'] - row['measures'] / unit))

    def test_a_column_that_is_no_single_symbols_measure_says_none(self):
        # Hubert & Labahn 6.6 has one auxiliary and two invariants, so there are too few
        # units to go round and one invariant is nobody's value.  Guessing would be
        # worse than saying so.
        system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        values = [row for row in self.table(system) if row['is_scale_invariant']]
        orphans = [row for row in values if row['measures'] is None]
        self.assertTrue(orphans)
        self.assertTrue(all(row['measured_in'] is None for row in orphans))

    def test_an_undeclared_system_reports_structural_dimensions(self):
        # Nothing declared is not a claim that there are none, so the table falls back
        # to the dimensions the equations alone give.
        system = self.enzyme(declare=False)
        units = [row for row in self.table(system) if row['is_auxiliary']]
        self.assertEqual({sympy.Symbol('[t]'), sympy.Symbol('[e]'),
                          sympy.Symbol('[f]'), sympy.Symbol('[x]')},
                         {row['dimension'] for row in units})

    def test_a_unit_the_declarations_do_not_reach_keeps_a_name_of_desrs_own(self):
        # Declaring t and x leaves e unsaid, so the unit k_2_3/k_0_1 measures is in a
        # direction nobody named.  Its cell says so with a structural name, rather than
        # a 1 that would read as "dimensionless".  The count still refuses to be drawn
        # from a partial declaration: two unnamed directions might be one dimension.
        system = self.enzyme(declare=False)
        system.set_dimensions({'t': 'time', 'x': 'concentration'})
        dimensions = {str(row['symbol']): row['dimension']
                      for row in self.table(system)}
        self.assertEqual(sympy.Symbol('time'), dimensions['mu_1'])
        self.assertTrue(any(str(name).startswith('[')
                            for name in dimensions['mu_2'].free_symbols))
        self.assertEqual(system.physical_dimensions_of()[sympy.Symbol('e')],
                         dimensions['mu_2'])
        self.assertEqual(
            {'units': 4, 'dimensions': None},
            ODETranslator(system).num_units_and_dimensions())

    def test_every_scaling_michaelis_menten_admits_is_a_change_of_unit(self):
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        system.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        self.assertEqual(
            {'units': 2, 'dimensions': 2},
            ODETranslator(system).num_units_and_dimensions())

    def test_declaring_dimensions_changes_no_row_but_the_dimension(self):
        # Physical dimensions are an overlay.  The symbols, their monomials and which are
        # auxiliaries are the reduction's.  Naming cannot touch them.
        plain, named = self.enzyme(declare=False), self.enzyme()
        for row, other in zip(self.table(plain), self.table(named)):
            with self.subTest(symbol=str(row['symbol'])):
                self.assertEqual(row['symbol'], other['symbol'])
                self.assertEqual(row['monomial'], other['monomial'])
                self.assertEqual(row['is_auxiliary'], other['is_auxiliary'])
                self.assertEqual(row['measures'], other['measures'])

    def test_part_of_the_scaling_gives_structural_names(self):
        # `[t] = time` names a direction the concentration scaling does not have: that
        # scaling leaves t alone.  The table measures against the part, in desr's names.
        system = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                                           'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        system.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        concentration = system.maximal_scaling_matrix()[1:, :]
        table = ODETranslator(system, scaling_matrix=concentration).dimension_table()
        names = set().union(*(sympy.sympify(row['dimension']).free_symbols for row in table))
        self.assertNotIn(sympy.Symbol('time'), names)
        self.assertNotIn(sympy.Symbol('concentration'), names)
        for row in table:
            with self.subTest(symbol=str(row['symbol'])):
                self.assertEqual(row['is_scale_invariant'], row['dimension'] == 1)


class TestNamingTheColumnsWhenTheClockIsKept(TestCase):
    '''
    The dependent-variable scheme applies when the scaling leaves the independent
    variable alone.  The clock is then invariant as it stands, so the reduction keeps
    it rather than coining a symbol for it, and reduces with a multiplier that has had
    the clock's column taken out.  The column is still one of the translator's, and
    every report indexed by column has an entry for it.

    Hubert & Labahn 6.4 is that case, and 6.6 is the same shape of system where the
    scaling does move the clock.
    '''

    DEP_VAR = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']
    GENERAL = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
               'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']

    def test_the_scaling_fixes_the_clock_exactly_when_the_scheme_is_dep_var(self):
        for label, equations, expected in (
                ('HL 6.4', self.DEP_VAR, ReductionScheme.DEP_VAR),
                ('HL 6.6', self.GENERAL, ReductionScheme.GENERAL)):
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                translator = ODETranslator(system)
                fixed = translator.scaling_matrix[
                    :, system.independent_variable_index].is_zero_matrix
                self.assertEqual(expected, translator.scheme())
                self.assertEqual(expected == ReductionScheme.DEP_VAR, fixed)

    def test_there_is_a_name_for_every_column(self):
        for label, equations in (('HL 6.4', self.DEP_VAR),
                                 ('HL 6.6', self.GENERAL)):
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                translator = ODETranslator(system)
                self.assertEqual(translator.herm_mult.shape[1],
                                 len(translator.column_names()))
                self.assertEqual(translator.herm_mult.shape[1],
                                 len(translator._column_kinds()))

    def test_the_column_put_back_is_the_one_that_is_the_clock(self):
        system = ODESystem.from_equations(self.DEP_VAR)
        translator = ODETranslator(system)
        names = translator.column_names()
        monomials = translator.forward_monomials()

        self.assertEqual((sympy.Symbol('xi_1'), sympy.Symbol('t'),
                          sympy.Symbol('nu_1')), names)
        self.assertEqual(system.independent_variable, monomials[1])
        self.assertEqual('independent', translator._column_kinds()[1])

    def test_a_column_is_found_by_its_name_as_by_its_monomial(self):
        # #93: the lookup by name read a list with no entry for the clock, so every
        # name after the clock found the column before its own.
        systems = (('HL 6.4', self.DEP_VAR), ('HL 6.6', self.GENERAL),
                   ('the issue', ['dx/dt = b*x - x*y/a', 'dy/dt = a - y',
                                  'dz/dt = g*y - z']))
        for label, equations in systems:
            translator = ODETranslator(ODESystem.from_equations(equations))
            names = translator.column_names()
            for column, monomial in enumerate(translator.forward_monomials()):
                with self.subTest(system=label, monomial=monomial):
                    self.assertEqual(column, translator.column_of(monomial))
                    self.assertEqual(column, translator.column_of(names[column]))

    def test_the_round_trip_closes_under_the_dependent_variable_scheme(self):
        system = ODESystem.from_equations(self.DEP_VAR)
        translator = ODETranslator(system)
        forward = dict(zip(translator.column_names(),
                           translator.forward_monomials()))
        recovered = [sympy.simplify(monomial.subs(forward, simultaneous=True))
                     for monomial in translator.reverse_monomials()]
        self.assertEqual(list(system.symbols), recovered)

    def test_the_clock_comes_back_as_itself(self):
        # What the scheme is for: the scaling does not move t, so t is its own
        # invariant and the reduced system's clock is the original one.
        system = ODESystem.from_equations(self.DEP_VAR)
        translator = ODETranslator(system)
        substitutions = translator.substitutions()
        self.assertEqual(system.independent_variable,
                         substitutions[system.independent_variable])
        self.assertEqual(system.independent_variable,
                         translator.translate().independent_variable)


class TestWhatTheReducedClockDenotes(TestCase):
    '''
    A reduced system keeps the name `t` exactly when its clock still denotes `t`.

    Under the dependent-variable scheme the scaling leaves the independent variable
    alone, so `t` is invariant as it stands and the reduced clock is the original one,
    always.  Under the general scheme an invariant that becomes `t` once the
    normalisation is applied is identified with the clock; from that point the reduced
    clock denotes that invariant -- `k_2_3*t` for the enzyme chain -- and it is called
    `tau`, as the parameter scheme's rescaled clock already is.

    Not every general reduction identifies one, so this is not a rule about schemes.
    Hubert & Labahn 6.6 identifies nothing, because both its clock invariants involve a
    dependent variable, and it keeps `t`.

    Pinned here because the two systems are separate namespaces and :mod:`desr.numerics`
    maps between them by name, so a spelling that means two quantities is a wrong number
    and not only a misleading figure.
    '''

    #: Hubert & Labahn 6.4: the scaling fixes the clock.
    DEP_VAR = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    #: The same shape of system carrying parameters, still with the clock fixed.
    DEP_VAR_WITH_PARAMETERS = ['dz_1/dt = a*z_1*(1+z_1*z_2)',
                               'dz_2/dt = b*z_2*(1/t - z_1*z_2)']

    @staticmethod
    def denotation(reduced):
        ''' What the reduced system says its own clock stands for. '''
        return reduced.named_symbols[reduced.independent_variable]

    def test_the_dependent_variable_clock_denotes_t_whatever_else_normalises(self):
        for label, equations in (('HL 6.4', self.DEP_VAR),
                                 ('with parameters', self.DEP_VAR_WITH_PARAMETERS)):
            system = ODESystem.from_equations(equations)
            translator = ODETranslator(system)
            self.assertEqual(ReductionScheme.DEP_VAR, translator.scheme())
            for normalise in (False, True):
                with self.subTest(system=label, normalise_parameters=normalise):
                    reduced = translator.translate_dep_var(
                        normalise_parameters=normalise)
                    self.assertEqual(system.independent_variable,
                                     reduced.independent_variable)
                    self.assertEqual(system.independent_variable,
                                     self.denotation(reduced))

    def test_the_general_clock_denotes_whatever_was_identified_with_it(self):
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())

        t = system.independent_variable
        k_2_3 = sympy.Symbol('k_2_3')

        # Told not to change the clock, the reduced system carries the original t, and
        # k_2_3*t stands beside it as an invariant of its own.
        kept = translator.translate_general(normalise_parameters=False,
                                            rescale_clock=False)
        self.assertEqual({}, dict(kept.normalisations))
        self.assertEqual(t, self.denotation(kept))
        self.assertIn(k_2_3 * t, set(kept.named_symbols.values()))

        # k_2_3*t is the independent variable times a parameter, so it is taken as the
        # clock.  That is a change of independent variable and does not wait on the
        # normalisation: the clock means k_2_3*t whether or not k_2_3 is set to 1.
        untouched = translator.translate_general(normalise_parameters=False)
        self.assertEqual({}, dict(untouched.normalisations))
        self.assertEqual(k_2_3 * t, self.denotation(untouched))
        self.assertNotIn(t, set(untouched.named_symbols.values()))

        normalised = translator.translate_general(normalise_parameters=True)
        self.assertEqual(sympy.Integer(1), normalised.normalisations[k_2_3])
        self.assertEqual(k_2_3 * t, self.denotation(normalised))

        # Two quantities, two spellings.  The clock that denotes `t` keeps the name, and
        # the one that does not is named for what it is -- a rescaled time.
        self.assertEqual(t, kept.independent_variable)
        for changed in (untouched, normalised):
            self.assertEqual(sympy.Symbol('tau'), changed.independent_variable)
            self.assertNotIn(t, changed.symbols)

    def test_a_general_reduction_that_identifies_nothing_keeps_the_clock(self):
        # The case that makes this a rule about what the clock denotes rather than a rule
        # about schemes.  HL 6.6 is reduced by the general scheme and normalises its one
        # auxiliary, but neither invariant becomes `t` -- both involve a dependent
        # variable -- so nothing is identified with the clock and the clock is still `t`.
        system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        translator = ODETranslator(system)
        self.assertEqual(ReductionScheme.GENERAL, translator.scheme())
        self.assertEqual((), translator.indep_var_invariants())

        reduced = translator.translate()
        self.assertEqual(system.independent_variable, reduced.independent_variable)
        self.assertEqual(system.independent_variable, self.denotation(reduced))

    def test_an_explicit_name_is_honoured_either_way(self):
        # The naming scheme still wins, in both directions: a caller may name the clock
        # whatever they like, and an explicit None asks for the system's own clock to be
        # kept whatever it comes to denote.
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        for asked, expected in (({'independent': 'T'}, 'T'),
                                ({'independent': None}, 't')):
            with self.subTest(naming_scheme=asked):
                translator = ODETranslator(system, naming_scheme=asked)
                reduced = translator.translate()
                self.assertEqual(sympy.Symbol(expected),
                                 reduced.independent_variable)
                self.assertEqual(sympy.Symbol('k_2_3') * system.independent_variable,
                                 self.denotation(reduced))


class TestSubstitutionsNameOnlySymbolsTheReducedSystemHas(TestCase):
    '''
    `substitutions()` says what to write in place of each original symbol to get it
    back out of the reduced system, so every symbol in every image has to be one that
    system carries.  The column names are :meth:`column_names`, which names every
    column of the multiplier whatever the reduction does with it, and a reduction
    spends two kinds of column: a normalised auxiliary, which becomes the 1 it was set
    to, and an invariant identified with the clock, which becomes the clock.

    Only the second was missing, so the property held everywhere except a general
    reduction that identifies something -- where `t` mapped to the column the clock
    invariant occupies, and the reduced system has no such symbol.
    '''

    SYSTEMS = {
        'mm two variable': ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                            'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'],
        'predator-prey': ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                          'dp/dt = s*p*(1 - h*p / n)'],
        'HL 6.6': ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                   'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'],
        'HL 6.4': ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'],
        'decay': ['dn/dt = -n/tc'],
    }

    def systems(self):
        ''' The table above, plus the enzyme chain, which is built not written. '''
        for label, equations in self.SYSTEMS.items():
            yield label, ODESystem.from_equations(equations)
        yield 'enzyme chain', ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()

    def test_every_image_is_written_in_the_reduced_systems_own_symbols(self):
        for label, system in self.systems():
            with self.subTest(system=label):
                translator = ODETranslator(system)
                carried = set(translator.translate().symbols)
                for symbol, image in translator.substitutions().items():
                    stray = image.free_symbols - carried
                    self.assertEqual(
                        set(), stray,
                        '{} maps to {}, which names {} -- not a symbol of the reduced '
                        'system {}'.format(symbol, image,
                                           ', '.join(sorted(map(str, stray))),
                                           tuple(sorted(map(str, carried)))))

    def test_the_clock_maps_to_the_clock_that_was_identified_with_it(self):
        # The case the property was false in, named rather than left to the sweep.
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        translator = ODETranslator(system)
        reduced = translator.translate()

        self.assertEqual(reduced.independent_variable,
                         translator.substitutions()[system.independent_variable])
        # And the column that invariant occupies is named after the clock, so the column
        # reports and the reduced system agree about it (#100).
        clock_column = translator.column_of('k_2_3*t')
        self.assertEqual(reduced.independent_variable,
                         translator.column_names()[clock_column])
        self.assertEqual('independent', translator._column_kinds()[clock_column])

    def test_without_an_identification_the_clock_is_an_ordinary_monomial(self):
        # The other side of it, and not the same as "the clock maps to itself".  HL 6.6
        # identifies nothing, but the general scheme gives the clock no column of its
        # own either, so `t` comes back as a monomial in the symbols the reduction kept
        # -- which is what every other original symbol does.  Only an identification
        # makes the image the reduced system's clock.
        system = ODESystem.from_equations(self.SYSTEMS['HL 6.6'])
        translator = ODETranslator(system)
        reduced = translator.translate()
        image = translator.substitutions()[system.independent_variable]

        self.assertEqual((), translator.indep_var_invariants())
        self.assertEqual(sympify_expression('xi_1**3/nu_1**2'), image)
        self.assertNotEqual(reduced.independent_variable, image)
        self.assertEqual(set(), image.free_symbols - set(reduced.symbols))


class TestAReducedParameterNothingMentions(TestCase):
    '''
    A reduced parameter can appear in no reduced equation -- one only a constraint, a
    definition or a requirement involved -- and is still a symbol of the reduced system,
    since `substitutions()` writes an original symbol with it.  Renaming the clock once
    dropped it, because the renaming kept only the symbols something mentioned.
    '''

    def cases(self):
        defined = ODESystem.from_equations(['dx/dt = -K*x + b'])
        defined.add_definition('K := k*m')
        yield 'a defined parameter', defined, {}, ReductionScheme.GENERAL

        related = ODESystem(equations=['dx/dt = -k*x', 'dm/dt = 0'], parameters=['m'])
        related.add_constraint('m', 'k')
        yield 'a constraint', related, {}, None

        required = ODESystem(equations=['dx/dt = -k*x', 'dm/dt = 0'], parameters=['m'])
        required.require_same_dimension('m', 1)
        yield 'a requirement', required, {}, None

        kept_clock = ODESystem(equations=['dz_1/dt = z_1*(1+z_1*z_2)',
                                          'dz_2/dt = z_2*(1/t - z_1*z_2)', 'dm/dt = 0'],
                               parameters=['m'])
        kept_clock.require_same_dimension('m', 1)
        yield ('a renamed kept clock', kept_clock, {'naming_scheme': {'independent': 's'}},
               None)

    def test_every_symbol_the_reduction_promises_is_there(self):
        for label, system, options, scheme in self.cases():
            with self.subTest(system=label):
                translator = ODETranslator(system, **options)
                if scheme == ReductionScheme.GENERAL:
                    reduced = translator.translate_general()
                else:
                    reduced = translator.translate()
                    scheme = translator.scheme()
                self.assertEqual(translator.expected_symbol_count(scheme),
                                 len(reduced.symbols))
                for symbol, image in translator.substitutions().items():
                    self.assertEqual(set(), image.free_symbols - set(reduced.symbols),
                                     '{} maps to {}'.format(symbol, image))


class TestWhichVocabularyEachReportSpeaks(TestCase):
    '''
    There are two sets of names here and they are not the same set.

    The **columns** of the multiplier are all named, whatever a reduction does with
    them, because that is what lets a column operation refer to one -- so
    `column_names` holds a name for a normalised auxiliary and for an invariant
    identified with the clock alike.  The **reduced system** carries neither: a
    normalised auxiliary became the 1 it was set to, and an identified invariant became
    the clock.

    A report that describes the reduced system must speak the first vocabulary, and
    `substitutions` once did not: it wrote `t -> y_0` for a reduction that had spent the
    `y_0` column on the clock.  This is the sweep that was missing, over every report
    that claims to name what the reduction produced.

    `symbols_that_must_not_be_zero('reverse')` is deliberately **not** in the list.  It
    reads against `column_names`, as its docstring says and as `symbol_graph` uses it,
    and it names normalised auxiliaries on purpose -- `desr.numerics` solves for
    auxiliary values that need not be 1, and a zero one is fatal there whether or not
    the reduced system carries the symbol.
    '''

    SYSTEMS = TestSubstitutionsNameOnlySymbolsTheReducedSystemHas.SYSTEMS

    #: Each report that claims to name symbols of the reduced system, and how to get
    #: the symbols it claims out of what it returns.
    REPORTS = (
        ('invariant_names', lambda t: t.invariant_names()),
        ('auxiliary_names', lambda t: t.auxiliary_names()),
        ('named_symbols keys', lambda t: tuple(t.named_symbols())),
        ('symbol_kinds keys', lambda t: tuple(t.symbol_kinds())),
        ('propagated_parameter_values keys',
         lambda t: tuple(t.propagated_parameter_values())),
        ('substitutions images',
         lambda t: tuple(sympy.Symbol(str(s))
                         for image in t.substitutions().values()
                         for s in image.free_symbols)),
    )

    def systems(self):
        ''' As the class above, plus the enzyme chain, which is built not written. '''
        for label, equations in self.SYSTEMS.items():
            yield label, ODESystem.from_equations(equations)
        yield 'enzyme chain', ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()

    def test_every_report_names_only_what_the_reduction_produced(self):
        for label, system in self.systems():
            translator = ODETranslator(system)
            carried = set(translator.translate().symbols)
            for name, read in self.REPORTS:
                with self.subTest(system=label, report=name):
                    stray = set(read(translator)) - carried
                    self.assertEqual(
                        set(), stray,
                        '{} names {}, which the reduced system {} does not carry'.format(
                            name, ', '.join(sorted(map(str, stray))),
                            tuple(sorted(map(str, carried)))))

    def test_the_two_vocabularies_really_do_differ(self):
        # Otherwise the sweep above would be vacuous: if every column name were also a
        # reduced symbol there would be nothing for a report to get wrong.
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        translator = ODETranslator(system)
        columns = set(translator.column_names())
        carried = set(translator.translate().symbols)

        self.assertTrue(columns - carried,
                        'no column name is absent from the reduced system, so this '
                        'system cannot show the distinction')
        # The normalised auxiliaries are among them.  The invariant identified with the
        # clock is not: it is named after the clock, which the reduced system carries.
        for spent in ('mu_1', 'mu_2', 'mu_3'):
            self.assertIn(sympy.Symbol(spent), columns - carried)
        self.assertIn(sympy.Symbol('tau'), columns & carried)

    def test_the_zero_report_speaks_the_other_vocabulary_on_purpose(self):
        # Pinned so that nobody "fixes" it into the reduced system's vocabulary and
        # quietly drops the auxiliaries desr.numerics has to check.
        system = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        translator = ODETranslator(system)
        listed = translator.symbols_that_must_not_be_zero('reverse')

        self.assertEqual(set(), set(listed) - set(translator.column_names()))
        self.assertTrue(set(listed) - set(translator.translate().symbols))


class TestTheClockIsNotAlsoAnAuxiliary(TestCase):
    '''
    The general scheme applies when the scaling moves the independent variable, so a
    basis for the directions it moves may simply contain `t`.  Keeping that column as
    an auxiliary gives the reduced system a second name for a variable it already
    carries, and `dx0/dt = x0/t`, which is `dt/dt = 1` twice over.

    It is not a cosmetic duplicate.  The library offers auxiliaries as the directions a
    caller may choose units along, and :mod:`desr.numerics` will solve for values that
    need not be 1.  This one is not free: give it anything but the clock's value and the
    round trip returns a different original system, with no error raised.  Identifying
    it with the clock, as an invariant in the same position already was, is the fix.
    '''

    #: Smallest case, and three more.  All general-scheme, all with `t` in `V_i`.
    AFFECTED = {
        'c z^3': ['dz/dt = c*z**3'],
        'c z^3 / t': ['dz/dt = c*z**3/t'],
        'c z^2 / t': ['dz/dt = c*z**2/t'],
        'c t z^2': ['dz/dt = c*t*z**2'],
    }

    #: Unaffected, and reductions whose shape this must not disturb.
    UNAFFECTED = {
        'mm two variable': ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                            'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'],
        'HL 6.6': ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                   'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'],
        'HL 6.4': ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'],
        'decay': ['dn/dt = -n/tc'],
    }

    def test_no_two_symbols_denote_the_same_quantity(self):
        for label, equations in dict(self.AFFECTED, **self.UNAFFECTED).items():
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                reduced = ODETranslator(system).translate()
                denotations = list(reduced.named_symbols.values())
                self.assertEqual(
                    len(denotations), len(set(denotations)),
                    'two symbols of {} denote the same monomial'.format(
                        tuple(map(str, reduced.symbols))))

    def test_the_clock_column_is_not_kept_as_an_auxiliary(self):
        for label, equations in self.AFFECTED.items():
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                translator = ODETranslator(system)
                t = system.independent_variable

                # The multiplier does put the clock in the auxiliary block; that is the
                # premise, and if it stopped being true this test would pass vacuously.
                self.assertIn(t, list(translator.auxiliary_monomials()))

                reduced = translator.translate()
                self.assertNotIn(t, [reduced.named_symbols[name]
                                     for name in reduced.auxiliary_names])
                self.assertEqual(t, reduced.independent_variable)
                self.assertEqual(t, reduced.named_symbols[t])

    def test_the_clock_keeps_its_name_because_it_still_denotes_t(self):
        # Identifying an auxiliary that is `t` outright changes no denotation, so the
        # rename to `tau` must not fire.  Contrast the enzyme chain, where an *invariant*
        # `k_2_3*t` is identified and the clock does become a rescaled time.
        system = ODESystem.from_equations(['dz/dt = c*z**3'])
        reduced = ODETranslator(system).translate()
        self.assertEqual(sympy.Symbol('t'), reduced.independent_variable)

        enzyme = ChemicalReactionNetwork.from_diagram(
            'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
        other = ODETranslator(enzyme).translate()
        self.assertEqual(sympy.Symbol('tau'), other.independent_variable)

    def test_it_composes_with_normalisation(self):
        # `a*b*z**3` has auxiliaries (b, t, z): one normalised to 1, one the clock, one
        # kept.  The two ways of spending a column have to compose.
        system = ODESystem.from_equations(['dz/dt = a*b*z**3'])
        translator = ODETranslator(system)
        self.assertIn(system.independent_variable,
                      list(translator.auxiliary_monomials()))
        self.assertTrue(translator.normalisations())

        reduced = translator.translate()
        self.assertEqual(1, len(reduced.auxiliary_names))
        self.assertEqual(system.independent_variable, reduced.independent_variable)

    def test_a_reduction_can_end_with_no_auxiliaries_at_all(self):
        # `z**3/t` has r = 1 and its single auxiliary is the clock, so the reduced system
        # keeps none -- a count of n + 1 - 1 for a reason that is not normalisation.
        system = ODESystem.from_equations(['dz/dt = z**3/t'])
        translator = ODETranslator(system)
        self.assertEqual(1, translator.r)
        self.assertEqual([system.independent_variable],
                         list(translator.auxiliary_monomials()))

        reduced = translator.translate()
        self.assertEqual((), reduced.auxiliary_names)
        self.assertEqual(translator.expected_symbol_count(),
                         len(reduced.symbols))

    def test_the_recovery_no_longer_has_a_free_variable_that_is_not_free(self):
        # What the duplicate cost.  `x0` denoted `t`, but nothing tied them, so a caller
        # choosing an auxiliary value -- which is what auxiliaries are for -- got a
        # different original system back and no error.  With `x0` gone there is no such
        # knob to turn.
        from desr.numerics import NumericTranslator

        system = ODESystem.from_equations(['dz/dt = c*z**3'])
        translator = ODETranslator(system)
        reduced = translator.translate()
        numeric = NumericTranslator(reduced)

        original = {sympy.Symbol('c'): 2.0, sympy.Symbol('t'): 3.0,
                    sympy.Symbol('z'): 1.5}
        recovered = numeric.reverse(numeric.forward(original))
        for symbol, value in original.items():
            self.assertAlmostEqual(value, float(recovered[symbol]), places=9)

        self.assertNotIn(system.independent_variable,
                         [reduced.named_symbols[name] for name in reduced.auxiliary_names])

    def test_numerics_does_not_list_the_clock_among_the_auxiliaries(self):
        # The column's monomial is `t`, and the reduced symbol denoting `t` is the clock,
        # so resolving auxiliaries by monomial lands on it.  Its value is known, which is
        # right; calling it an auxiliary is not.
        from desr.numerics import NumericTranslator

        for label, equations in dict(self.AFFECTED, **self.UNAFFECTED).items():
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                reduced = ODETranslator(system).translate()
                numeric = NumericTranslator(reduced)
                self.assertNotIn(reduced.independent_variable, numeric.auxiliary_names)
                self.assertEqual(tuple(reduced.auxiliary_names),
                                 tuple(numeric.auxiliary_names))
