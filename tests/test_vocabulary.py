'''
The 2.0 vocabulary, pinned exhaustively.

This is the interface another project is to be built on, so every name, every count
relation and every classification boundary is asserted here rather than left to be
inferred from the examples.

The vocabulary, and why it is this:

    symbols              n = p + 1 + q   the collective; what n counts
    parameters           p               no equation
    variables            1 + q           independent_variable + dependents
    independent_variable 1               `indep_var` is a short alias
    dependents           q               Hubert & Labahn's "state variables"

Hubert & Labahn have no word for the collective, so "variable" was borrowed for the job
and lost its own meaning -- at the top of their section 7 they separate "state variables"
from "constant parameters", and a page later call alpha = k_3/(k_1 a) a variable.  Naming
the collective is what lets "variable" mean something again.

Orthogonal to the partition, and stored rather than inferred because a reduced system
cannot re-derive it: `auxiliary_names`.  Derived, and deliberately without an
accessor: "constant", which is implied for every parameter, impossible for the
independent variable, and informative only for a dependent -- where it is
`rate_zero_dependents`.
'''
from unittest import TestCase

import sympy

from desr.chemical_reaction_network import ChemicalReactionNetwork
from desr.ode_system import ODESystem
from desr.ode_translation import ODETranslator, ReductionScheme
from desr.sympy_helper import sympify_expression


class TestThePartition(TestCase):
    ''' Every symbol is exactly one of independent variable, parameter, dependent. '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])

    def test_the_three_groups_partition_the_symbols(self):
        parts = ((self.system.independent_variable,) + self.system.parameters
                 + self.system.dependents)
        self.assertEqual(len(self.system.symbols), len(parts))
        self.assertEqual(set(self.system.symbols), set(parts))

    def test_the_groups_do_not_overlap(self):
        self.assertEqual(set(), set(self.system.parameters) & set(self.system.dependents))
        self.assertNotIn(self.system.independent_variable, self.system.parameters)
        self.assertNotIn(self.system.independent_variable, self.system.dependents)

    def test_the_partition_is_the_trichotomy_on_the_stored_derivative(self):
        '''
        Completeness is not a judgement call: a stored derivative is the independent
        variable's, or None, or an expression.  Nothing else is representable.
        '''
        for symbol, derivative in zip(self.system.symbols, self.system.derivatives):
            with self.subTest(symbol=str(symbol)):
                if symbol == self.system.independent_variable:
                    self.assertEqual(1, derivative)
                elif derivative is None:
                    self.assertIn(symbol, self.system.parameters)
                else:
                    self.assertIn(symbol, self.system.dependents)

    def test_n_equals_p_plus_one_plus_q(self):
        self.assertEqual(len(self.system.symbols),
                         self.system.num_parameters + 1 + self.system.num_dependents)

    def test_variables_are_the_symbols_that_vary(self):
        self.assertEqual((self.system.independent_variable,) + self.system.dependents,
                         self.system.variables)

    def test_symbols_are_parameters_plus_variables(self):
        ''' The sentence that goes in the paper, as an assertion. '''
        self.assertEqual(len(self.system.symbols),
                         self.system.num_parameters + self.system.num_variables)
        self.assertEqual(set(self.system.symbols),
                         set(self.system.parameters) | set(self.system.variables))

    def test_num_variables_is_one_plus_num_dependents(self):
        self.assertEqual(1 + self.system.num_dependents, self.system.num_variables)

    def test_every_count_matches_its_collection(self):
        for count, collection in (('num_parameters', 'parameters'),
                                  ('num_dependents', 'dependents'),
                                  ('num_variables', 'variables')):
            with self.subTest(accessor=count):
                self.assertEqual(len(getattr(self.system, collection)),
                                 getattr(self.system, count))

    def test_the_symbols_are_in_canonical_order(self):
        ''' Parameters, then the independent variable, then the dependents. '''
        self.assertEqual(tuple(self.system.parameters)
                         + (self.system.independent_variable,)
                         + tuple(self.system.dependents),
                         self.system.symbols)
        self.assertEqual(self.system.num_parameters,
                         self.system.independent_variable_index)


class TestTheIndependentVariableAlias(TestCase):
    ''' `indep_var` is a short alias for `independent_variable`, not a second thing. '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dx/dt = a*x'])

    def test_the_alias_is_the_same_value(self):
        self.assertEqual(self.system.independent_variable, self.system.indep_var)

    def test_the_index_alias_is_the_same_value(self):
        self.assertEqual(self.system.independent_variable_index,
                         self.system.indep_var_index)

    def test_the_index_is_the_position_in_symbols(self):
        self.assertEqual(self.system.symbols[self.system.independent_variable_index],
                         self.system.independent_variable)

    def test_the_alias_follows_a_rename(self):
        renamed = self.system.subs({'t': 'tau'})
        self.assertEqual(sympy.Symbol('tau'), renamed.independent_variable)
        self.assertEqual(sympy.Symbol('tau'), renamed.indep_var)

    def test_the_library_reads_the_attribute_by_its_full_name(self):
        '''
        The alias exists for typing at a prompt.  The library itself reads the attribute by
        its full name, so that a search for `independent_variable` finds every place the
        library asks a system for it -- checked here rather than trusted.

        Only *attribute access* is covered.  The private `_indep_var` field, the
        `indep_var=` constructor keyword, parameters of functions that take one, and method
        names like `indep_var_invariant` keep the short spelling;
        they are not reads of this attribute.
        '''
        import pathlib
        import re
        source = pathlib.Path(__file__).parent.parent / 'desr'
        attribute_read = re.compile(r'\.indep_var(_index)?(?!\w)')
        offenders = []
        for path in sorted(source.glob('*.py')):
            for number, line in enumerate(path.read_text().splitlines(), start=1):
                if attribute_read.search(line):
                    offenders.append('{}:{}: {}'.format(path.name, number, line.strip()))
        self.assertEqual([], offenders)

    def test_both_aliases_are_the_same_descriptor(self):
        ''' Not two implementations that could drift, one property under two names. '''
        self.assertIs(type(self.system).independent_variable,
                      type(self.system).indep_var)
        self.assertIs(type(self.system).independent_variable_index,
                      type(self.system).indep_var_index)


class TestConservedAndConstant(TestCase):
    '''
    `rate_zero_dependents` is the dependents whose equation says zero.  "Constant" is the
    umbrella for those *and* the parameters, and has no accessor on purpose.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dx/dt = a*x - b*x*y',
                                                'dy/dt = b*x*y - c*y',
                                                'dw/dt = 0'])

    def test_a_zero_equation_is_a_conserved_dependent(self):
        self.assertEqual((sympy.Symbol('w'),), self.system.rate_zero_dependents)
        self.assertIn(sympy.Symbol('w'), self.system.dependents)
        self.assertNotIn(sympy.Symbol('w'), self.system.parameters)

    def test_conserved_is_a_subset_of_the_dependents(self):
        self.assertLessEqual(set(self.system.rate_zero_dependents),
                             set(self.system.dependents))

    def test_a_parameter_is_not_conserved(self):
        ''' A parameter does not vary, but it is not conserved *along* anything. '''
        for parameter in self.system.parameters:
            with self.subTest(parameter=str(parameter)):
                self.assertNotIn(parameter, self.system.rate_zero_dependents)

    def test_a_system_with_nothing_conserved_reports_nothing(self):
        system = ODESystem.from_equations(['dx/dt = a*x'])
        self.assertEqual((), system.rate_zero_dependents)

    def test_make_parameter_moves_a_conserved_dependent_across(self):
        ''' Saying `dw/dt = 0` is a statement; this is how you say the other thing. '''
        self.system.make_parameter('w')
        self.assertIn(sympy.Symbol('w'), self.system.parameters)
        self.assertNotIn(sympy.Symbol('w'), self.system.dependents)
        self.assertEqual((), self.system.rate_zero_dependents)

    def test_constant_has_no_accessor(self):
        '''
        Deliberate: it would be implied for every parameter, impossible for the independent
        variable, and informative only where it coincides with `rate_zero_dependents`.  The
        1.x name meant "parameters", so re-using it would silently answer a wider question.
        '''
        for name in ('constant_variables', 'num_constants', 'non_constant_variables',
                     'constants'):
            with self.subTest(name=name):
                self.assertFalse(hasattr(self.system, name))


class TestMonomialsVersusNames(TestCase):
    '''
    An invariant has two faces, and the accessors say which one they give.

    `invariant_monomials()` gives the expressions -- `d/K`, `k*t/h` -- and
    `invariant_names()` gives the names those get -- `kappa_1`, `tau`.  Neither is spelled
    with the bare word, so there is no accessor whose aspect you have to guess.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        self.translator = ODETranslator(self.system)

    def test_monomials_are_expressions_and_names_are_symbols(self):
        monomials = list(self.translator.invariant_monomials())
        names = self.translator.invariant_names()
        self.assertTrue(all(not m.is_Symbol for m in monomials[:3]))
        self.assertTrue(all(n.is_Symbol for n in names))

    def test_they_are_in_the_same_order_and_pair_up(self):
        monomials = list(self.translator.invariant_monomials())
        names = self.translator.invariant_names()
        self.assertEqual(len(monomials), len(names))
        self.assertEqual(dict(zip(names, monomials)),
                         self.translator.named_symbols())

    def test_every_invariant_is_a_monomial(self):
        '''
        Each column of V_n is an exponent vector, so no invariant is a sum.  That is what
        makes the reduction work -- these generate, and any rational invariant is a
        rational function of them -- and it is why the accessor says `monomials`.
        '''
        for monomial in self.translator.invariant_monomials():
            with self.subTest(monomial=str(monomial)):
                self.assertFalse(monomial.is_Add,
                                 '{} is a sum, so it is not a monomial'.format(monomial))
                # A Laurent monomial: a product of powers, nothing else.
                self.assertTrue(monomial.is_Mul or monomial.is_Pow or monomial.is_Symbol)

    def test_the_auxiliary_pair_matches_too(self):
        # With normalisation off, so that every column is still named: all three of
        # this system's auxiliaries are monomials in the parameters alone, and a
        # reduction that normalises them keeps none.
        monomials = list(self.translator.auxiliary_monomials())
        names = self.translator.translate_general(normalise_parameters=False).auxiliary_names
        self.assertEqual(len(monomials), len(names))
        self.assertEqual(('mu_1', 'mu_2', 'mu_3'), tuple(map(str, names)))

    def test_the_parameter_scheme_names_no_auxiliaries(self):
        ''' It normalises them to 1 and keeps none, so there is nothing to name. '''
        self.assertEqual(ReductionScheme.PARAMETER, self.translator.scheme())
        self.assertEqual((), self.translator.auxiliary_names())
        # The monomials still exist -- they are a property of the multiplier, not of a
        # reduction that was run.
        self.assertEqual(3, len(self.translator.auxiliary_monomials()))

    def test_the_bare_words_are_gone(self):
        '''
        `invariants` and `auxiliaries` were ambiguous between the two faces, and the
        ambiguity was across a workflow rather than within one class.  Neither spelling
        survives.
        '''
        for name in ('invariants', 'auxiliaries'):
            with self.subTest(name=name):
                self.assertFalse(hasattr(self.translator, name))

    def test_names_match_what_translate_actually_produces(self):
        # The names describe `translate()`; another reduction is asked by running it.
        self.assertEqual(tuple(self.translator.translate().symbols),
                         tuple(self.translator.invariant_names()))


class TestStoredProvenance(TestCase):
    '''
    What a reduced system cannot re-derive about itself, and so carries: which scheme made
    it, the scaling it removed, and which of its symbols are auxiliaries.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        self.translator = ODETranslator(self.system)

    def test_an_original_system_has_no_provenance(self):
        self.assertIsNone(self.system.scheme)
        self.assertIsNone(self.system.reduction_scaling_matrix)
        self.assertEqual((), self.system.auxiliary_names)

    def test_the_parameter_scheme_records_itself(self):
        reduced = self.translator.translate_parameter()
        self.assertEqual(ReductionScheme.PARAMETER, reduced.scheme)
        self.assertEqual(self.translator.scaling_matrix, reduced.reduction_scaling_matrix)

    def test_the_parameter_scheme_has_no_auxiliaries(self):
        ''' It normalises them to 1 and discards them, so there are none to record. '''
        reduced = self.translator.translate_parameter()
        self.assertEqual((), reduced.auxiliary_names)

    def test_the_general_scheme_records_itself_and_its_auxiliaries(self):
        reduced = self.translator.translate_general(normalise_parameters=False)
        self.assertEqual(ReductionScheme.GENERAL, reduced.scheme)
        self.assertEqual(self.translator.scaling_matrix, reduced.reduction_scaling_matrix)
        self.assertEqual(('mu_1', 'mu_2', 'mu_3'),
                         tuple(map(str, reduced.auxiliary_names)))

    def test_dropping_the_auxiliaries_records_none(self):
        reduced = self.translator.translate_general(include_auxiliaries=False)
        self.assertEqual((), reduced.auxiliary_names)
        self.assertEqual(ReductionScheme.GENERAL, reduced.scheme)

    def test_the_dep_var_scheme_records_itself(self):
        system = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
                                           'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        translator = ODETranslator(system)
        reduced = translator.translate_dep_var()
        self.assertEqual(ReductionScheme.DEP_VAR, reduced.scheme)
        self.assertEqual(translator.scaling_matrix, reduced.reduction_scaling_matrix)

    def test_is_auxiliary_takes_a_string_or_a_symbol(self):
        reduced = self.translator.translate_general(normalise_parameters=False)
        self.assertTrue(reduced.is_auxiliary('mu_1'))
        self.assertTrue(reduced.is_auxiliary(sympy.Symbol('mu_1')))
        self.assertFalse(reduced.is_auxiliary('nu_1'))

    def test_the_provenance_survives_a_copy(self):
        reduced = self.translator.translate_general()
        duplicate = reduced.copy()
        self.assertEqual(reduced.scheme, duplicate.scheme)
        self.assertEqual(reduced.reduction_scaling_matrix,
                         duplicate.reduction_scaling_matrix)
        self.assertEqual(reduced.auxiliary_names, duplicate.auxiliary_names)

    def test_the_provenance_survives_a_substitution(self):
        reduced = self.translator.translate_general()
        substituted = reduced.subs({'nu_1': 'Y'})
        self.assertEqual(reduced.scheme, substituted.scheme)
        self.assertEqual(reduced.reduction_scaling_matrix,
                         substituted.reduction_scaling_matrix)
        self.assertEqual(reduced.auxiliary_names, substituted.auxiliary_names)

    def test_an_auxiliary_is_not_pruned_for_having_no_equation(self):
        '''
        `subs` drops symbols that appear in no expression.  An auxiliary that is a monomial
        in the original parameters has no equation, so it would be pruned -- losing part of
        the record of how the system was reduced, which it cannot reconstruct.
        '''
        reduced = self.translator.translate_general(normalise_parameters=False)
        substituted = reduced.subs({'nu_1': 'Y'})
        self.assertEqual(('mu_1', 'mu_2', 'mu_3'),
                         tuple(map(str, substituted.auxiliary_names)))
        for auxiliary in reduced.auxiliary_names:
            self.assertIn(auxiliary, substituted.symbols)

    def test_renaming_an_equation_less_parameter_renames_it_in_place(self):
        '''
        A rename is a rename whether or not the symbol occurs in an expression: mu_1 is an
        auxiliary that is a parameter, in no equation, and renaming it gives it the new
        name in its place, with its record.
        '''
        reduced = self.translator.translate_general(normalise_parameters=False)
        substituted = reduced.subs({'mu_1': 'w_0'})
        x0, w0 = sympy.symbols('mu_1 w_0')
        self.assertNotIn(x0, substituted.symbols)
        self.assertEqual(substituted.symbols.index(w0), reduced.symbols.index(x0))
        self.assertIn(w0, substituted.auxiliary_names)
        self.assertEqual(substituted.named_symbols[w0], reduced.named_symbols[x0])
        self.assertEqual(substituted.symbol_kinds[w0], reduced.symbol_kinds[x0])


class TestAuxiliaryNessIsOrthogonal(TestCase):
    '''
    An auxiliary is a parameter or a dependent like any other symbol.  Auxiliary-ness says
    you may choose the value; the kind says whether it varies.
    '''

    def test_an_auxiliary_can_be_a_parameter(self):
        system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        reduced = ODETranslator(system).translate_general()
        for auxiliary in reduced.auxiliary_names:
            with self.subTest(auxiliary=str(auxiliary)):
                self.assertIn(auxiliary, reduced.parameters)

    def test_an_auxiliary_can_be_a_dependent(self):
        ''' Hubert & Labahn 6.6: the auxiliary is t*z_1**2, which evolves. '''
        system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        reduced = ODETranslator(system).translate_general()
        auxiliary, = reduced.auxiliary_names
        self.assertIn(auxiliary, reduced.dependents)
        self.assertNotEqual(0, reduced.derivative_dict[auxiliary])

    def test_both_kinds_of_auxiliary_are_still_auxiliaries(self):
        for equations in (['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                           'dp/dt = s*p*(1 - h*p / n)'],
                          ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                           'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']):
            with self.subTest(equations=equations[0]):
                system = ODESystem.from_equations(equations)
                translator = ODETranslator(system)
                # Normalisation off: it is what makes both kinds reachable at once.
                # With it on, a parameter auxiliary is always normalised away, so a
                # surviving auxiliary is always one that moves -- which is the
                # subject of its own test rather than a counterexample to this one.
                reduced = translator.translate_general(normalise_parameters=False)
                self.assertEqual(translator.r, len(reduced.auxiliary_names))


class TestClassificationSurvivesTheReduction(TestCase):
    '''
    The point of the whole exercise: a monomial in the original parameters alone is a
    parameter of the reduced system, not a dependent whose equation says zero.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        self.translator = ODETranslator(self.system)

    def test_a_parameter_monomial_becomes_a_parameter(self):
        reduced = self.translator.translate_general()
        named = reduced.named_symbols
        dynamic = set(self.system.variables)
        for symbol, monomial in named.items():
            if symbol == reduced.independent_variable:
                continue
            with self.subTest(symbol=str(symbol), monomial=str(monomial)):
                if monomial.free_symbols & dynamic:
                    self.assertIn(symbol, reduced.dependents)
                else:
                    self.assertIn(symbol, reduced.parameters)

    def test_no_reduced_parameter_has_an_equation(self):
        reduced = self.translator.translate_general()
        for parameter in reduced.parameters:
            with self.subTest(parameter=str(parameter)):
                self.assertNotIn(parameter, reduced.derivative_dict)

    def test_a_reduction_no_longer_destroys_parameter_ness(self):
        '''
        Before this, the general reduction of a six-parameter system reported zero
        parameters and nine dependents, six of them with rate zero.

        Counted with both further steps off, where every column survives to be
        classified.  With them on the same reduction reports three parameters and two
        dependents: the three parameter auxiliaries are normalised away and the clock
        invariant is identified with `t`.  Fewer symbols, each still classified as
        what it is, which is the claim being made here.
        '''
        reduced = self.translator.translate_general(normalise_parameters=False,
                                                    rescale_clock=False)
        self.assertEqual(6, self.system.num_parameters)
        self.assertEqual(6, reduced.num_parameters)
        self.assertEqual(3, reduced.num_dependents)

        normalised = self.translator.translate_general()
        self.assertEqual(3, normalised.num_parameters)
        self.assertEqual(2, normalised.num_dependents)

    def test_only_the_genuinely_moving_symbols_need_integrating(self):
        reduced = self.translator.translate_general()
        self.assertEqual((), reduced.rate_zero_dependents)
        # Two, not three: the third was the clock invariant, now identified with `t`.
        self.assertEqual(2, len(reduced.dependents))

    def test_a_conserved_dependent_stays_a_dependent(self):
        '''
        The catalyst case, which is what the structural rule exists for.  E*k_0_1/k_2_3 is
        conserved because the catalyst is, and it must not become a parameter.
        '''
        system = ChemicalReactionNetwork.from_diagram(
            'E + S -> E + P \n P -> ').to_ode_system()
        translator = ODETranslator(system)
        reduced = translator.translate_general()

        conserved = sympify_expression('E*k_0_1/k_2_3')
        named = reduced.named_symbols
        symbol = next(s for s, monomial in named.items() if monomial == conserved)

        self.assertIn(symbol, reduced.dependents)
        self.assertNotIn(symbol, reduced.parameters)
        self.assertIn(symbol, reduced.rate_zero_dependents)
        self.assertEqual(0, reduced.derivative_dict[symbol])

    def test_the_two_zero_rate_cases_are_told_apart(self):
        '''
        Both print as nothing-that-moves, and only the classification separates them: a
        parameter has no equation, a conserved dependent has one that says zero.

        Normalisation off, because this system's reduced parameters are all parameter
        auxiliaries: normalise them and it has none left, and the distinction has
        nothing to be drawn between.  A system with a parameter *invariant* keeps one
        either way; this one happens not to have any.
        '''
        catalyst = ChemicalReactionNetwork.from_diagram(
            'E + S -> E + P \n P -> ').to_ode_system()
        reduced = ODETranslator(catalyst).translate_general(normalise_parameters=False)
        self.assertTrue(reduced.parameters)
        self.assertTrue(reduced.rate_zero_dependents)
        self.assertEqual(set(), set(reduced.parameters) & set(reduced.rate_zero_dependents))


class TestTheTranslatorAgreesWithTheReducedSystem(TestCase):
    ''' Asking the translator and asking the reduced system must give the same answer. '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        self.translator = ODETranslator(self.system)

    def test_the_kinds_agree_under_the_parameter_scheme(self):
        self.assertEqual(ReductionScheme.PARAMETER, self.translator.scheme())
        reduced = self.translator.translate()
        kinds = self.translator.symbol_kinds()
        self.assertEqual(set(reduced.parameters),
                         {s for s, kind in kinds.items() if kind == 'parameter'})
        self.assertEqual(set(reduced.dependents),
                         {s for s, kind in kinds.items() if kind == 'dependent'})
        self.assertEqual({reduced.independent_variable},
                         {s for s, kind in kinds.items() if kind == 'independent'})

    def test_the_auxiliaries_agree_under_the_general_scheme(self):
        # Kept, each auxiliary has the name its column has, and the kind the translator
        # gives that column.
        reduced = self.translator.translate_general(normalise_parameters=False)
        self.assertTrue(reduced.auxiliary_names)
        by_column = self.translator.auxiliary_kinds()
        self.assertEqual(tuple(by_column), reduced.auxiliary_names)
        for name in reduced.auxiliary_names:
            self.assertEqual(by_column[name], reduced.symbol_kinds[name])

    def test_the_expected_count_matches_what_comes_out(self):
        for scheme, include in (('parameter', True), ('general', True), ('general', False)):
            with self.subTest(scheme=scheme, include_auxiliaries=include):
                if scheme == 'parameter':
                    reduced = self.translator.translate_parameter()
                else:
                    reduced = self.translator.translate_general(include_auxiliaries=include)
                self.assertEqual(
                    self.translator.expected_symbol_count(scheme=scheme, include_auxiliaries=include),
                    len(reduced.symbols))

    def test_the_names_match_the_reduced_systems_symbols(self):
        reduced = self.translator.translate()
        self.assertEqual(set(reduced.symbols), set(self.translator.named_symbols()))


class TestTheDependentVariableSchemesNames(TestCase):
    '''
    That scheme does not reduce the system it is given: it deletes the independent
    variable's row and column from the multiplier and reduces what is left.  So it has one
    invariant fewer than the full multiplier has columns, and its monomials are written in
    the other symbols.

    Reading them off the full multiplier gave one invariant too many and, where the
    missing column was not the last, paired every later name with the wrong monomial.
    `test_the_names_match_the_reduced_systems_symbols` covered only the other two schemes,
    which is why it survived.
    '''

    EQUATIONS = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    def setUp(self):
        self.system = ODESystem.from_equations(self.EQUATIONS)
        self.translator = ODETranslator(self.system)
        self.reduced = self.translator.translate()
        self.assertEqual(self.translator.scheme(), ReductionScheme.DEP_VAR)

    def test_the_names_match_the_reduced_systems_symbols(self):
        named = self.translator.named_symbols()
        self.assertEqual(set(self.reduced.symbols), set(named))

    def test_there_is_one_invariant_fewer_than_the_multiplier_has_columns(self):
        self.assertEqual(len(self.translator.invariant_names()),
                         self.translator.herm_mult_n.shape[1] - 1)

    def test_no_name_stands_for_the_independent_variable(self):
        # The clock invariant is not among them: the scheme keeps the system's own `t`.
        named = self.translator.named_symbols()
        clock = self.system.independent_variable
        standing_for_t = [symbol for symbol, monomial in named.items()
                          if monomial == clock and symbol != clock]
        self.assertEqual(standing_for_t, [])

    def test_each_name_means_a_monomial_whose_rate_the_system_agrees_with(self):
        # The test that catches a shifted pairing, which a count cannot.  Differentiate
        # each monomial along the original equations and compare with the equation the
        # reduced system gives that name.
        rates = dict(zip(self.system.symbols, self.system.derivatives))
        named = self.translator.named_symbols()
        clock = self.system.independent_variable
        for symbol, monomial in named.items():
            if symbol == clock:
                continue
            claimed = self.reduced.derivative_dict.get(symbol)
            if claimed is None:
                continue
            actual = sympy.diff(monomial, clock)
            for original, rate in rates.items():
                if rate is not None and original != clock:
                    actual += sympy.diff(monomial, original) * rate
            # Every reduced symbol in the right-hand side has to go, not just this one.
            replacement = {other: meaning for other, meaning in named.items()
                           if other != clock}
            with self.subTest(symbol=str(symbol)):
                self.assertEqual(
                    sympy.simplify(actual - claimed.subs(replacement)), 0)


class TestTheTwoAxesAreIndependent(TestCase):
    '''
    `docs/source/symbol_kinds.rst` says a symbol answers two questions that do not imply
    each other -- whether it evolves, and whether the scaling moves it -- and lays the
    reduced symbols out on both.  The page's doctests are a backstop; these are the
    assertions behind it.

    What makes the pair worth separating is that the occupancy decides the scheme: the
    parameter scheme is exactly the case where nothing the scaling moves also evolves.
    '''

    MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                        'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'

    @staticmethod
    def moves_in_time(monomial, system):
        '''Whether the monomial is anything but constant: does it contain a variable.'''
        return bool(monomial.free_symbols & set(system.variables))

    def test_under_the_parameter_scheme_nothing_moved_by_the_scaling_evolves(self):
        # The two empty cells, which are what the scheme is.  Equivalently: every column
        # of V_i sits on parameter rows, which is Hubert & Labahn's block condition.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        translator = ODETranslator(system)
        self.assertEqual(translator.scheme(), ReductionScheme.PARAMETER)
        for monomial in translator.auxiliary_monomials():
            with self.subTest(auxiliary=str(monomial)):
                self.assertFalse(self.moves_in_time(monomial, system))

    def test_so_the_reduction_keeps_no_auxiliaries(self):
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        translator = ODETranslator(system)
        self.assertEqual(translator.auxiliary_names(), ())
        self.assertEqual(translator.translate().auxiliary_names, ())

    def test_the_general_scheme_can_occupy_the_cell_that_was_empty(self):
        # One auxiliary that evolves is enough to make the difference, and the enzyme
        # chain has exactly one among four.
        system = ChemicalReactionNetwork.from_diagram(self.ENZYME_CHAIN).to_ode_system()
        translator = ODETranslator(system)
        self.assertEqual(translator.scheme(), ReductionScheme.GENERAL)
        moving = [monomial for monomial in translator.auxiliary_monomials()
                  if self.moves_in_time(monomial, system)]
        self.assertEqual(moving, [sympy.Symbol('x')])

    def test_an_auxiliary_that_does_not_evolve_is_a_parameter_of_the_reduction(self):
        # The axes being independent is not a claim about naming: the reduced system
        # sorts its own auxiliaries into parameters and dependents on exactly this test.
        system = ChemicalReactionNetwork.from_diagram(self.ENZYME_CHAIN).to_ode_system()
        translator = ODETranslator(system)
        # Normalisation off, so that every auxiliary is still a symbol to sort.  With it
        # on, the ones that do not evolve are exactly the ones normalised away, and the
        # claim being made here would have nothing left to be made about.
        reduced = translator.translate_general(normalise_parameters=False)
        for name, monomial in zip(reduced.auxiliary_names,
                                  translator.auxiliary_monomials()):
            with self.subTest(auxiliary=str(name)):
                if self.moves_in_time(monomial, system):
                    self.assertIn(name, reduced.dependents)
                else:
                    self.assertIn(name, reduced.parameters)

    def test_being_an_auxiliary_cuts_across_the_partition(self):
        # Both sides of the partition are occupied by auxiliaries at once, which is the
        # whole claim that the two questions are independent.
        system = ChemicalReactionNetwork.from_diagram(self.ENZYME_CHAIN).to_ode_system()
        # Normalisation off, for the reason the previous test gives.
        reduced = ODETranslator(system).translate_general(normalise_parameters=False)
        auxiliaries = set(reduced.auxiliary_names)
        self.assertTrue(auxiliaries & set(reduced.parameters))
        self.assertTrue(auxiliaries & set(reduced.dependents))

    def test_a_symbol_the_scaling_leaves_alone_survives_as_itself(self):
        # The other end of the second axis, on the original side: a zero column of the
        # scaling matrix says the symbol is already dimensionless.  `q` is added to a pure
        # number, so the equations give it no room to be rescaled, and the reduction
        # cannot remove it.
        system = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K)',
                                           'dp/dt = p*(q - 1)'])
        translator = ODETranslator(system)
        untouched = [symbol for index, symbol in enumerate(system.symbols)
                     if translator.scaling_matrix[:, index].is_zero_matrix]
        self.assertIn(sympy.Symbol('q'), untouched)
        # Each one appears among the invariants on its own, not inside a combination.
        invariants = set(translator.invariant_monomials())
        for symbol in untouched:
            with self.subTest(symbol=str(symbol)):
                self.assertIn(symbol, invariants)

    def test_most_systems_have_no_such_symbol(self):
        # Stated on the page, so pinned: the usual case is that the scaling moves
        # everything, and the cell above is empty.
        for label, equations in (('michaelis-menten', self.MICHAELIS_MENTEN),
                                 ('logistic', ['dn/dt = r*n*(1 - n/K)'])):
            system = ODESystem.from_equations(equations)
            translator = ODETranslator(system)
            with self.subTest(system=label):
                self.assertEqual(
                    [symbol for index, symbol in enumerate(system.symbols)
                     if translator.scaling_matrix[:, index].is_zero_matrix],
                    [])

    def test_a_conserved_auxiliary_would_still_be_a_dependent(self):
        # The same rule one level in: a zero equation is a dependent whose rate vanishes,
        # not a parameter.  The enzyme chain's reduction has two such invariants.
        system = ChemicalReactionNetwork.from_diagram(self.ENZYME_CHAIN).to_ode_system()
        reduced = ODETranslator(system).translate()
        self.assertTrue(reduced.rate_zero_dependents)
        for symbol in reduced.rate_zero_dependents:
            with self.subTest(symbol=str(symbol)):
                self.assertIn(symbol, reduced.dependents)
                self.assertNotIn(symbol, reduced.parameters)


class TestForwardAndReverseMeanTheSameOnBothClasses(TestCase):
    '''
    `forward` is original to reduced and `reverse` is back again, on the translator
    and on a reduced system alike.  A reduced system carries the forward monomials so
    that it needs no translator; the claim the shared name makes is that the two are
    the same quantity, which is checked here rather than asserted in a docstring.
    '''

    ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'

    def systems(self):
        return (('Michaelis-Menten', ODESystem.from_equations(
                    ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    self.ENZYME_CHAIN).to_ode_system()),
                ('HL 6.6', ODESystem.from_equations(
                    ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                     'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])))

    def test_a_reduced_system_carries_the_translator_s_forward_monomials(self):
        for label, system in self.systems():
            with self.subTest(system=label):
                translator = ODETranslator(system)
                reduced = translator.translate()
                self.assertEqual(tuple(translator.forward_monomials()),
                                 reduced.forward_monomials)

    def test_an_original_system_has_none_to_carry(self):
        for label, system in self.systems():
            with self.subTest(system=label):
                self.assertIsNone(system.forward_monomials)

    def test_forward_and_reverse_undo_each_other(self):
        for label, system in self.systems():
            with self.subTest(system=label):
                translator = ODETranslator(system)
                forward = dict(zip(translator.column_names(),
                                   translator.forward_monomials()))
                self.assertEqual(
                    list(system.symbols),
                    [sympy.simplify(monomial.subs(forward, simultaneous=True))
                     for monomial in translator.reverse_monomials()])


class TestRenamedNamesAreGone(TestCase):
    '''
    A renamed public name has no alias, so code written for the old name fails where it
    uses it.  Each test also asserts the new name, so it does not pass merely because the
    class or method moved again.
    '''

    def test_power_matrix_is_exponent_matrix(self):
        ''' The matrix of exponents; "power" is also a physical dimension. '''
        self.assertTrue(hasattr(ODESystem, 'exponent_matrix'))
        self.assertFalse(hasattr(ODESystem, 'power_matrix'))

    def test_odetranslation_is_odetranslator(self):
        ''' The object translates; the act is `translate()`. '''
        import desr
        import desr.ode_translation
        for namespace in (desr, desr.ode_translation):
            with self.subTest(namespace=namespace.__name__):
                self.assertTrue(hasattr(namespace, 'ODETranslator'))
                self.assertFalse(hasattr(namespace, 'ODETranslation'))
