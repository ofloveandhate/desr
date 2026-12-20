from unittest import TestCase

import sympy

from desr.matrix_normal_forms import hnf_row
from desr.ode_system import ConflictingParameterValues, ODESystem
from desr.ode_translation import ODETranslator, ReductionScheme
from desr.sympy_helper import CONSISTENCY_TOLERANCE, monomial_to_powers

MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                    'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']


class TestODESystemScaling(TestCase):
    ''' Test ode_system.py scaling methods '''

    def test_example_pred_prey_hub_lab(self):
        ''' Predator prey model from :cite:`Hubert2013c`
            dn/dt = n( r(1 - n/K) - kp/(n+d) )
            dp/dt = sp(1 - hp / n)
        '''

        equations = '''dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'''.split(';')

        system = ODESystem.from_equations(equations)

        # Swap around some columns so we agree on the order (quick and dirty)
        answer_var = 'rhKskdtnp'
        system.reorder_symbols(answer_var)

        # Take the maximal scaling matrix
        max_scal = system.maximal_scaling_matrix()
        self.assertEqual(max_scal.shape, (3, 9))

        # # Now do a couple of row ops so we get exactly the same matrix. This amount to changing the scalar
        # # operations lambda1 -> lambda1^-1, swap lambda1<->lambda2 etc
        # max_scal = max_scal.extract([1, 0, 2], range(max_scal.shape[1]))
        # max_scal[1, :] -= max_scal[2, :]

        max_scal_ans = sympy.Matrix([[-1, 0, 0, -1, -1, 0, 1, 0, 0],
                                     [0, 1, 1, 0, 1, 1, 0, 1, 0],
                                     [0, -1, 0, 0, -1, 0, 0, 0, 1]])

        # Compare row HNFs
        self.assertEqual(max_scal, hnf_row(max_scal_ans)[0])


    def test_example_6_4_hub_lab(self):
        ''' Predator prey model from :cite:`Hubert2013c`, example 6.4
            dz_1/dt = z_1*(1+z_1*z_2)
            dz_2/dt = z_2*(1/t - z_1*z_2)
        '''
        equations = '''dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'''.split(';')

        system = ODESystem.from_equations(equations)
        var_order = ['t', 'z_1', 'z_2']
        system.reorder_symbols(var_order)

        ## Check against the answer in the paper
        # Match the maximal scaling matrix.  The paper prints [[0, 1, -1]]; desr reports its
        # negation, because a canonical row Hermite normal form has a positive pivot and the
        # pivot is the *last* nonzero entry in this convention, not the first.  Same row
        # lattice, so the same scaling group.  See desr.matrix_normal_forms._CONVENTION.
        max_scal = system.maximal_scaling_matrix()
        self.assertEqual(max_scal, sympy.Matrix([[0, -1, 1]]))

        # The paper's own scaling matrix and Hermite multiplier, used together below.
        max_scal_paper = sympy.Matrix([[0, 1, -1]])
        hermite_multiplier_example = sympy.Matrix([[0, 1, 0],
                                                   [1, 0, 1],
                                                   [0, 0, 1]])

        translator = ODETranslator(system, scaling_matrix=max_scal_paper,
                                   hermite_multiplier=hermite_multiplier_example)

        translated = translator.translate_dep_var()
        answer = ODESystem.from_equations('dxi_1/dt = xi_1*(nu_1 + 1)\ndnu_1/dt = nu_1*(1 + 1/t)')
        answer.reorder_symbols(['t', 'xi_1', 'nu_1'])  # the reduction's order, auxiliary first
        self.assertEqual(translated, answer)
        self.assertEqual(translator.translate_dep_var(), translator.translate())

        ## The paper reduces 6.4 in its section 6.1 only.  The general method of 6.2 adds
        ## a variable z_0 with t dz_0/dt = z_0.  Here the scaling leaves time alone, so z_0
        ## is an invariant on its own, and it is taken as the clock with both further steps
        ## off too.  So the general translation gives the paper's 6.1 answer.
        translated = translator.translate_general(normalise_parameters=False,
                                                  rescale_clock=False)
        self.assertEqual(translated, answer)

        ## The clock keeps the name t, because that invariant is t itself and identifying
        ## the two changes what nothing denotes.  The name follows the denotation, not the
        ## fact of an identification: tau is for a clock that has become a rescaled time.
        default = translator.translate_general()
        self.assertEqual(('t', 'xi_1', 'nu_1'), tuple(map(str, default.symbols)))
        self.assertEqual(system.independent_variable,
                         default.named_symbols[default.independent_variable])

        ## Test reverse translating
        t_var, c1_var, c2_var = sympy.var('t c_1 c_2')
        reduced_soln = (c2_var*sympy.exp(t_var+c1_var*(1-t_var)*sympy.exp(t_var)), c1_var * t_var * sympy.exp(t_var))
        orig_soln = translator.reverse_translate_dep_var(reduced_soln)
        self.assertTupleEqual(orig_soln, (reduced_soln[0], reduced_soln[1] / reduced_soln[0]))

        ## Check our answer hasn't changed, using our own Hermite multiplier
        translator = ODETranslator(system)
        translated = translator.translate_dep_var()
        answer = ODESystem.from_equations('dxi_1/dt = xi_1*(-nu_1 - 1)\ndnu_1/dt = nu_1*(1 + 1/t)')
        answer.reorder_symbols(['t', 'xi_1', 'nu_1'])
        self.assertEqual(translated, answer)

    def test_example_6_6_hub_lab(self):
        ''' Example 6.6 from :cite:`Hubert2013c`, where we act on time
            dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)
            dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)
        '''
        equations = '''dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t);dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'''.split(';')

        system = ODESystem.from_equations(equations)
        system.reorder_symbols(['t', 'z_1', 'z_2'])

        ## Check against the answer in the paper
        # Match the maximal scaling matrix
        max_scal = system.maximal_scaling_matrix()
        max_scal_ans = sympy.Matrix([[3, -1, 5]])
        self.assertEqual(max_scal, max_scal_ans)

        # Give Hermite multiplier from the paper. Padd it with a row and column for t to work with current infrastructure
        hermite_multiplier_ans = sympy.Matrix([[1, 1, -1],
                                               [2, 3, 2],
                                               [0, 0, 1]])

        translator = ODETranslator(system, scaling_matrix=max_scal_ans,
                                   hermite_multiplier=hermite_multiplier_ans)

        translated = translator.translate()
        answer = ODESystem.from_equations('dxi_1/dt = xi_1*(2*nu_1*nu_2/3 - 1/3)/t\ndnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t\ndnu_2/dt = nu_2*(nu_2 + 1)/t')
        answer.reorder_symbols(['t', 'xi_1', 'nu_1', 'nu_2'])  # the reduction's order
        self.assertEqual(translated, answer)

        ## Check reverse translation
        reduced_soln = (sympy.var('t'),
                        sympy.sympify('c_3/(t**(1/3)*(ln(t-c_1)-ln(t)+c_2)**(2/3))'),  # x
                        sympy.sympify('c_1/(t*(ln(t-c_1)-ln(t)+c_2))'),  # y1
                        sympy.sympify('t/(c_1 - t)'))  # y2

        orig_soln = translator.reverse_translate_general(reduced_soln)

        # Solution from the paper
        orig_soln_paper = [reduced_soln[2] / reduced_soln[1],
                                          reduced_soln[1] ** 5 * reduced_soln[3] / reduced_soln[2] ** 4]
        orig_soln_paper = [soln.subs({sympy.var('t'): sympy.sympify('t / (c_3**3 / c_1**2)')}) for soln in orig_soln_paper]

        self.assertEqual(len(orig_soln), len(orig_soln_paper))
        for sol1, sol2 in zip(orig_soln, orig_soln_paper):
            self.assertEqual(sol1, sol2)

        ## desr's own Hermite multiplier is now the paper's.  The normal Hermite multiplier
        ## of Prop 2.3(ii) is unique, and desr reports it in the paper's convention, so
        ## there is nothing left for the default to disagree with.  This used to be a
        ## regression guard against a different answer of desr's own.
        translator = ODETranslator(system)
        self.assertEqual(translator.herm_mult, hermite_multiplier_ans)
        self.assertEqual(translator.translate(), answer)


    def test_verhulst_log_growth(self):
        ''' Verhult logistic growth model from :cite:`Hubert2013c`
            dn/dt = r*n*(1-n/k)
        '''
        equations = '''dn/dt = r*n*(1-n/k)'''

        system = ODESystem.from_equations(equations)
        system.reorder_symbols('rktn')

        ## Check against the answer in the paper
        # Match the maximal scaling matrix
        # This now matches the paper directly.  It used to need one row negated first, which
        # was the convention difference showing up: a canonical row Hermite normal form has
        # a positive pivot, and the pivot is the last nonzero entry of the row rather than
        # the first.
        max_scal = system.maximal_scaling_matrix()
        self.assertEqual(max_scal, sympy.Matrix([[-1, 0, 1, 0], [0, 1, 0, 1]]))

        herm_mult_paper = sympy.Matrix([[-1, 0, 1, 0],
                                       [0, 1, 0, -1],
                                       [0, 0, 1, 0],
                                       [0, 0, 0, 1]])
        translator = ODETranslator(system, scaling_matrix=max_scal,
                                   hermite_multiplier=herm_mult_paper)
        # The paper's answer carries auxiliaries, so it is the general reduction and
        # is asked for by name.  `translate` would now choose the parameter scheme: the
        # variable order is canonical under this convention, which it was not before, so the
        # system is eligible for a scheme it used to be passed over for.
        translated = translator.translate_general(normalise_parameters=False,
                                                  rescale_clock=False)
        self.assertEqual(('t', 'mu_1', 'mu_2', 'tau', 'nu_1'),
                         tuple(map(str, translated.symbols)))
        # mu_1 and mu_2 are monomials in the original parameters alone, so they are parameters
        # of the reduced system -- not dependents whose equation says zero.  They are also
        # the auxiliaries, which is a separate fact and recorded separately.
        self.assertEqual(('mu_1', 'mu_2'), tuple(map(str, translated.parameters)))
        self.assertEqual(('mu_1', 'mu_2'), tuple(map(str, translated.auxiliary_names)))
        self.assertEqual((), translated.rate_zero_dependents)
        self.assertEqual({'tau': 'tau/t', 'nu_1': 'nu_1*(-nu_1*tau + tau)/t'},
                         {str(v): str(translated.derivative_dict[v])
                          for v in translated.dependents})

        ## Check reverse translation
        reduced_solutions = (sympy.var('t'),  # indep var t
                     sympy.var('c_1'),  # mu_1
                     sympy.var('c_2'),  # mu_2
                     sympy.sympify('t'),  # tau
                     sympy.sympify('1/(1+c*exp(-t))'))  # nu_1

        general_soln = translator.reverse_translate_general(reduced_solutions)
        paper_soln = tuple(map(sympy.sympify, ['1/c_1', 'c_2', 'c_2/(c*exp(-t/c_1) + 1)']))
        self.assertTupleEqual(general_soln, paper_soln)

        ## And desr's own Hermite multiplier is the paper's, with no reordering needed.
        ## This used to reorder to 'tnrk' first -- the independent variable at the front --
        ## which was the old convention's layout, and then compared against a cached value
        ## of desr's own rather than against the paper.  Neither is necessary now.
        translator = ODETranslator(system)
        self.assertEqual(translator.herm_mult, herm_mult_paper)
        # Same multiplier, so the same reduced system as the one checked above -- asked
        # for the same way, since `translated` above is the paper's reduction.
        self.assertEqual(translator.translate_general(normalise_parameters=False,
                                                      rescale_clock=False),
                         translated)
        general_soln = translator.reverse_translate_general(reduced_solutions)
        self.assertTupleEqual(general_soln, paper_soln)

    def test_example_pred_prey_choosing_invariants(self):
        ''' Predator prey model from :cite:`Hubert2013c`
            dn/dt = n( r(1 - n/K) - kp/(n+d) )
            dp/dt = sp(1 - hp / n)

            Rather than using the invariants suggested by the algorithm, we pick our own and extend it.
        '''
        equations = '''dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'''.split(';')
        system = ODESystem.from_equations(equations)

        # Take the maximal scaling matrix
        max_scal = ODETranslator(system)

        # Fetched by name, not unpacked positionally: which column a variable occupies is a
        # property of the convention and not something a test should encode.
        named = {str(v): v for v in max_scal.symbols_domain}
        t, n, p = named['t'], named['n'], named['p']
        K, d, h, k, r, s = (named[x] for x in ('K', 'd', 'h', 'k', 'r', 's'))

        self.assertTupleEqual(tuple(max_scal.invariant_monomials()),
                              (d/K, h*r/k, h*s/k, k*t/h, n/K, h*p/K))

        # Choose a new invariant, by writing it down.  This used to need the exponent
        # matrix, which meant knowing where each variable sat in the order.
        max_scal2 = max_scal.copy()
        max_scal2.extend_from_invariants([r*t, h*p/d])
        # Both are among the invariants, which are in the schemes' order: parameter
        # invariants, then those with t, then those with a dependent.
        self.assertTupleEqual(tuple(max_scal2.invariant_monomials()),
                              (h*s/k, r*t, k*t/h, h*p/d, n/K, h*p/K))

        # This should work even if we move the time about
        max_scal3 = max_scal.copy()
        max_scal3.extend_from_invariants(h*p/d)
        self.assertIn(h*p/d, list(max_scal3.invariant_monomials()))


        reduced_system = max_scal.translate()
        reduced_system2 = max_scal2.translate()

        self.assertNotEqual(reduced_system, reduced_system2)


class TestInitialConditions(TestCase):
    ''' Test methods relating to initial conditions '''

    def test_reduced_michaelis_menten(self):
        '''
        Michaelis Menten reaction scheme as written in equation (1) in :cite:`Gunawardena2014`, originally from from :cite:`michaelis1913kinetik`

        '''

        system_tex = '''\frac{ds}{dt} &= - k_1 e_0 s + k_1 c s + K c - k_2 c \\\\
                 \frac{dc}{dt} &= k_1 e_0 s - k_1 c s - K c'''

        # First, walk through the standard analysis of the reduced MM equations without an initial condition.
        original_system = ODESystem.from_tex(system_tex)

        # Parameters, then the independent variable, then the dependents.  The parameters
        # are in the order that gives the reduction this test was written for.
        variables = ['e_0', 'k_1', 'k_2', 'K', 't', 's', 'c']
        original_system.reorder_symbols(variables)
        self.assertEqual(variables, list(map(str, original_system.symbols)))
        self.assertEqual(original_system.exponent_matrix(),
                         sympy.Matrix([[ 0,  1,  0,  0,  0,  0,  1],
                                       [ 0,  1,  0,  1,  0,  1,  1],
                                       [ 1,  0,  0,  0,  0,  0,  0],
                                       [ 0,  0,  1,  0,  1,  0,  0],
                                       [ 1,  1,  1,  1,  1,  1,  1],
                                       [-1,  0, -1,  0,  0,  1,  1],
                                       [ 1,  0,  1,  1,  0,  0, -1]]))
        max_scal1 = ODETranslator(original_system)
        self.assertEqual(max_scal1.scaling_matrix,
                         sympy.Matrix([[ 0, -1, -1, -1,  1,  0,  0],
                                       [ 1, -1,  0,  0,  0,  1,  1]]))

        # Add in the initial condition s_0
        original_system.update_initial_conditions({'s': 's_0'})
        self.assertSetEqual(set(original_system.initial_conditions.items()),
                            set(map(lambda t: (sympy.sympify(t[0]), sympy.sympify(t[1])),
                                    (('s', 's_0'),))))
        # s_0 is a parameter, so it lands at the end of the parameter block and the system
        # stays in canonical order -- parameters, independent variable, dependents.
        self.assertEqual(['e_0', 'k_1', 'k_2', 'K', 's_0', 't', 's', 'c'],
                         list(map(str, original_system.symbols)))
        self.assertEqual(original_system.indep_var_index, original_system.num_parameters)
        # The rest of this test wants s_0 normalised, and with s_0 first the Hermite form
        # normalises it.
        original_system.reorder_symbols(['s_0'] + variables)

        self.assertEqual(original_system.exponent_matrix(),
                         sympy.Matrix([[ 0,  0,  0,  0,  0,  0,  0, -1],
                                       [ 0,  1,  0,  0,  0,  0,  1,  0],
                                       [ 0,  1,  0,  1,  0,  1,  1,  0],
                                       [ 1,  0,  0,  0,  0,  0,  0,  0],
                                       [ 0,  0,  1,  0,  1,  0,  0,  0],
                                       [ 1,  1,  1,  1,  1,  1,  1,  0],
                                       [-1,  0, -1,  0,  0,  1,  1,  1],
                                       [ 1,  0,  1,  1,  0,  0, -1,  0]]))

        max_scal1 = ODETranslator(original_system)
        self.assertEqual(max_scal1.scaling_matrix,
                         sympy.Matrix([[ 0,  0, -1, -1, -1,  1,  0,  0],
                                       [ 1,  1, -1,  0,  0,  0,  1,  1]]))

        # The same reduction as before the convention changed, with kappa0 and kappa2
        # exchanged: the reduced constants are numbered in parameter order, and that order
        # is the reverse of the one this test used to give.
        reduced_system = max_scal1.translate()
        self.assertSetEqual(set(reduced_system.derivative_dict.items()),
                            set(map(lambda t: (sympy.sympify(t[0]), sympy.sympify(t[1])),
                                    (('nu_1', '-kappa_1*nu_1 - kappa_2*nu_2 + kappa_3*nu_2 + nu_1*nu_2'),
                                     ('nu_2', 'kappa_1*nu_1 - kappa_3*nu_2 - nu_1*nu_2'),
                                     ('tau', 1)))))
        self.assertSetEqual(set(reduced_system.initial_conditions.items()),
                            set(map(lambda t: (sympy.sympify(t[0]), sympy.sympify(t[1])),
                                    (('nu_1', 1),))))


class TestCanonicalOrder(TestCase):
    '''
    Every way of adding a variable must leave the system in canonical order.

    The order is parameters, then the independent variable, then the dependents.  A new
    parameter appended to the *end* of the variable list lands after the dependents, which
    costs the parameter reduction scheme while leaving `repr` looking correct, since `repr`
    groups the variables by classification.  That is how this escaped notice until
    the linear compartment example tripped over it, so the invariant is asserted directly
    here rather than inferred from a reduction succeeding.
    '''

    def assertCanonicalOrder(self, system):
        self.assertEqual(system.indep_var_index, system.num_parameters,
                         'independent variable should sit at index num_parameters, after the '
                         'parameters and before the dependents.  Order is {}'.format(
                             system.symbols))
        self.assertEqual(tuple(system.parameters) + (system.indep_var,)
                         + tuple(system.dependents),
                         system.symbols)

    def test_from_equations_is_canonical(self):
        system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        self.assertCanonicalOrder(system)

    def test_a_definition_introducing_a_new_parameter(self):
        ''' The linear compartment example's case: the definition introduces `a_2`. '''
        system = ODESystem.from_equations(['dz_1/dt = -a_1*z_1 + a_12*z_2',
                                           'dz_2/dt = -b_22*z_2 + u_2'])
        self.assertCanonicalOrder(system)
        system.add_definition('b_22', 'a_2 + a_12')
        self.assertIn(sympy.Symbol('a_2'), system.parameters)
        self.assertCanonicalOrder(system)

    def test_a_definition_introducing_several_new_parameters(self):
        system = ODESystem.from_equations(['dx/dt = c_0*x'])
        system.add_definition('c_0', 'a*b')
        self.assertCanonicalOrder(system)
        for name in ('a', 'b'):
            self.assertIn(sympy.Symbol(name), system.parameters)

    def test_update_initial_conditions(self):
        system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        system.update_initial_conditions({'x': 'x_0'})
        self.assertIn(sympy.Symbol('x_0'), system.parameters)
        self.assertCanonicalOrder(system)

    def test_subs_introducing_a_new_parameter(self):
        system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        substituted = system.subs({'c_0': 'a*b'})
        self.assertIn(sympy.Symbol('a'), substituted.parameters)
        self.assertCanonicalOrder(substituted)

    def test_a_new_parameter_respects_the_chosen_within_block_order(self):
        ''' The dependents keep the order the caller asked for; c_2 goes at the block end. '''
        system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        system.reorder_symbols(['c_1', 'c_0', 't', 'y', 'x'])
        self.assertCanonicalOrder(system)
        system.add_definition('c_2', 'c_0 + c_1')
        self.assertEqual(('c_1', 'c_0', 'c_2', 't', 'y', 'x'),
                         tuple(map(str, system.symbols)))
        self.assertCanonicalOrder(system)

    def test_a_non_canonical_order_is_not_silently_rearranged(self):
        '''
        `reorder_symbols` takes any permutation, by design, so a caller may deliberately
        leave the system non-canonical.  Adding a parameter then puts it immediately before
        the independent variable and disturbs nothing else -- it does not quietly shuffle
        the system into canonical order behind the caller's back.
        '''
        system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        system.reorder_symbols(['c_0', 't', 'x', 'y', 'c_1'])  # an interleaved order
        system.add_definition('c_2', 'c_0 + c_1')
        self.assertEqual(('c_0', 'c_2', 't', 'x', 'y', 'c_1'),
                         tuple(map(str, system.symbols)))
        self.assertIn(sympy.Symbol('c_2'), system.parameters)


class TestBlockReordering(TestCase):
    '''
    `reorder_parameters` and `reorder_dependents` let the caller say only what is
    meaningful: the order *within* a block. Which block comes first is forced by the
    Hermite convention and is not theirs to think about.

    `reorder_symbols` stays as it was, taking a full permutation, so an interleaved order
    remains expressible -- the user was explicit that one function could not do both jobs.
    '''

    def setUp(self):
        self.system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])

    def names(self, variables):
        return tuple(map(str, variables))

    def assertCanonical(self, system):
        self.assertEqual(system.indep_var_index, system.num_parameters)

    def test_a_partial_parameter_list_brings_those_to_the_front(self):
        self.system.reorder_parameters(['k_2', 'k_m1'])
        self.assertEqual(('k_2', 'k_m1', 'e_0', 'k_1'), self.names(self.system.parameters))
        self.assertCanonical(self.system)

    def test_a_single_parameter_need_not_be_in_a_list(self):
        self.system.reorder_parameters('k_2')
        self.assertEqual(('k_2', 'e_0', 'k_1', 'k_m1'), self.names(self.system.parameters))

    def test_a_full_parameter_list_is_taken_exactly(self):
        self.system.reorder_parameters(['k_m1', 'k_2', 'k_1', 'e_0'])
        self.assertEqual(('k_m1', 'k_2', 'k_1', 'e_0'), self.names(self.system.parameters))

    def test_an_empty_order_changes_nothing(self):
        before = self.system.symbols
        self.system.reorder_parameters([])
        self.assertEqual(before, self.system.symbols)

    def test_reordering_parameters_leaves_the_dependents_alone(self):
        before = self.system.dependents
        self.system.reorder_parameters('k_2')
        self.assertEqual(before, self.system.dependents)

    def test_reordering_dependents_leaves_the_parameters_alone(self):
        before = self.system.parameters
        self.system.reorder_dependents('s')
        self.assertEqual(('s', 'c'), self.names(self.system.dependents))
        self.assertEqual(before, self.system.parameters)
        self.assertCanonical(self.system)

    def test_the_derivatives_travel_with_their_variables(self):
        before = dict(self.system.derivative_dict)
        self.system.reorder_parameters('k_2')
        self.system.reorder_dependents('s')
        self.assertEqual(before, dict(self.system.derivative_dict))

    def test_a_dependent_named_as_a_parameter_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.system.reorder_parameters('s')
        self.assertIn('a dependent variable', str(caught.exception))

    def test_the_independent_variable_named_as_a_dependent_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.system.reorder_dependents('t')
        self.assertIn('the independent variable', str(caught.exception))

    def test_the_independent_variable_named_as_a_parameter_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.system.reorder_parameters('t')
        self.assertIn('the independent variable', str(caught.exception))

    def test_an_unknown_name_is_refused_and_says_what_the_block_holds(self):
        with self.assertRaises(ValueError) as caught:
            self.system.reorder_parameters('nonesuch')
        message = str(caught.exception)
        self.assertIn('not a symbol of this system', message)
        self.assertIn('k_1', message)

    def test_a_repeated_name_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            self.system.reorder_parameters(['k_2', 'k_2'])
        self.assertIn('twice', str(caught.exception))

    def test_an_interleaved_order_is_canonicalised(self):
        '''
        `reorder_symbols` permits a non-canonical layout on purpose. The block reorderers
        are the ergonomic layer, so they put the blocks back -- documented, and the reason
        they exist.
        '''
        self.system.reorder_symbols(['k_1', 't', 's', 'c', 'e_0', 'k_2', 'k_m1'])
        self.assertNotEqual(self.system.indep_var_index, self.system.num_parameters)
        self.system.reorder_parameters('k_2')
        self.assertCanonical(self.system)
        self.assertEqual(('k_2', 'k_1', 'e_0', 'k_m1'), self.names(self.system.parameters))

    def normalised_parameters(self, system):
        ''' The parameters this system's reduction sends to 1. '''
        translator = ODETranslator(system)
        substitutions = translator.substitutions()
        return [str(v) for v in system.parameters if substitutions[v] == 1]

    def test_reordering_parameters_changes_which_are_normalised(self):
        ''' The whole point: moving a parameter to the front makes it a candidate. '''
        self.system.reorder_parameters(['e_0', 'k_1'])
        self.assertEqual(['e_0', 'k_1'], self.normalised_parameters(self.system))
        self.system.reorder_parameters('k_2')
        self.assertIn('k_2', self.normalised_parameters(self.system))

    def test_the_leading_position_is_not_a_rule(self):
        '''
        Exactly `r` parameters are normalised, and the Hermite form computed in the order
        decides which.  With `k_2` and `k_m1` first, `k_2` and then `e_0`, third, are
        normalised, and `k_m1`, second, is not.  `reorder_symbols`' docstring says a
        parameter early in the order may be left while a later one is normalised, so it is
        pinned.
        '''
        self.system.reorder_parameters(['k_2', 'k_m1'])
        self.assertEqual(('k_2', 'k_m1', 'e_0', 'k_1'), self.names(self.system.parameters))
        normalised = self.normalised_parameters(self.system)
        self.assertEqual(2, len(normalised))
        self.assertIn('k_2', normalised)
        self.assertNotIn('k_m1', normalised)
        self.assertIn('e_0', normalised)


class TestSubsCallShapes(TestCase):
    ''' `subs` is named after sympy's, so it takes the argument shapes sympy's takes. '''

    def setUp(self):
        self.system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        self.expected = self.system.subs({'c_0': 'a'})

    def test_two_arguments(self):
        self.assertEqual(self.expected, self.system.subs('c_0', 'a'))

    def test_iterable_of_pairs(self):
        self.assertEqual(self.expected, self.system.subs([('c_0', 'a')]))

    def test_tuple_of_pairs(self):
        self.assertEqual(self.expected, self.system.subs((('c_0', 'a'),)))

    def test_several_pairs_match_the_dict(self):
        expected = self.system.subs({'c_0': 'a', 'c_1': 'b'})
        self.assertEqual(expected, self.system.subs([('c_0', 'a'), ('c_1', 'b')]))

    def test_a_lone_symbol_is_refused(self):
        with self.assertRaises(ValueError):
            self.system.subs('c_0')

    def test_too_many_arguments_are_refused(self):
        with self.assertRaises(ValueError):
            self.system.subs('c_0', 'a', 'b')

    def test_a_group_that_is_not_a_pair_is_refused(self):
        with self.assertRaises(ValueError):
            self.system.subs([('c_0', 'a', 'b')])

    def test_lambda_is_a_name_and_is_typeset_as_the_letter(self):
        '''
        `lambda` is a Python keyword, which desr reads as a name like any other (#110), and
        it is typeset as the Greek letter.  `lamda`, sympy's spelling of the letter, is a
        name of its own, typeset as it is spelled so that it reads back as itself.
        '''
        from desr.tex_tools import expr_to_tex
        x = sympy.Symbol('x')
        substituted = self.system.subs({'c_0': 'lambda'})
        self.assertIn(sympy.Symbol('lambda'), substituted.parameters)
        self.assertIn(r'\lambda', expr_to_tex(substituted.derivative_dict[x]))
        spelled = self.system.subs({'c_0': 'lamda'})
        self.assertNotIn(r'\lambda', expr_to_tex(spelled.derivative_dict[x]))


class TestConstraintCallShapes(TestCase):
    '''
    A constraint is one equation on paper, so it can be given as one.
    '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def expected(self):
        c_0, c_1 = sympy.symbols('c_0 c_1')
        return sympy.Eq(c_1, 2 * c_0)

    def test_two_sides_still_work(self):
        system = self.system()
        system.add_constraint('c_1', '2*c_0')
        self.assertEqual(system.constraints, [self.expected()])

    def test_one_string_says_the_same_thing(self):
        system = self.system()
        system.add_constraint('c_1 = 2*c_0')
        self.assertEqual(system.constraints, [self.expected()])

    def test_a_double_equals_reads_the_same_way(self):
        # Which is how a constraint prints, so retyping what was printed works.
        system = self.system()
        system.add_constraint('c_1 == 2*c_0')
        self.assertEqual(system.constraints, [self.expected()])

    def test_whitespace_around_the_equals_is_optional(self):
        system = self.system()
        system.add_constraint('c_1=2*c_0')
        self.assertEqual(system.constraints, [self.expected()])

    def test_a_sympy_equality_is_taken_whole(self):
        system = self.system()
        system.add_constraint(self.expected())
        self.assertEqual(system.constraints, [self.expected()])

    def test_two_equals_signs_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.add_constraint('c_2 = c_0 = c_1')
        self.assertIn('not one constraint', str(caught.exception))

    def test_one_side_alone_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.add_constraint('c_2')
        self.assertIn('0 equals signs', str(caught.exception))

    def test_a_bare_expression_alone_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.add_constraint(sympy.Symbol('c_2'))
        self.assertIn('one side of an equation', str(caught.exception))

    def test_the_whole_form_is_checked_like_the_two_sided_one(self):
        # Same path, so the refusal of a variable still applies.
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.add_constraint('c_1 = c_0 + x')
        self.assertIn('involves the variable x', str(caught.exception))


class TestParameterValues(TestCase):
    '''
    A parameter is a constant of the model, so its numeric value is true everywhere and is
    a fact the system can hold.  That is the whole difference from `desr.numerics`'
    `known_values`, which are values at one point on a solution and may name a dependent
    variable.
    '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def test_a_value_is_recorded_against_the_parameter(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        self.assertEqual(system.parameter_values, {sympy.Symbol('c_0'): sympy.Integer(2)})

    def test_the_accessor_hands_back_a_copy(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        system.parameter_values[sympy.Symbol('c_1')] = 9
        self.assertNotIn(sympy.Symbol('c_1'), system.parameter_values)

    def test_values_accumulate_across_calls(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        system.update_parameter_values({'c_1': 3})
        self.assertEqual(set(map(str, system.parameter_values)), {'c_0', 'c_1'})

    def test_setting_the_same_parameter_again_replaces_the_value(self):
        # An edit by the caller, not a conflict: there is only one of them, and the second
        # call is the later word.  A conflict is between two sources that both claim to be
        # right, which is what the constraint check and `known_values` are about.
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        system.update_parameter_values({'c_0': 5})
        self.assertEqual(system.parameter_values[sympy.Symbol('c_0')], sympy.Integer(5))

    def test_a_dependent_variable_is_refused_and_told_where_to_go(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_parameter_values({'x': 2})
        message = str(caught.exception)
        self.assertIn('dependent variable', message)
        self.assertIn('known_values', message)

    def test_the_independent_variable_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_parameter_values({'t': 0})
        self.assertIn('independent variable', str(caught.exception))

    def test_a_symbol_the_system_does_not_have_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_parameter_values({'q': 1})
        self.assertIn('not a symbol of this system', str(caught.exception))

    def test_an_expression_is_refused_and_told_it_is_a_constraint(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_parameter_values({'c_1': 'c_0 + 1'})
        self.assertIn('add_constraint', str(caught.exception))

    def test_a_float_is_kept(self):
        system = self.system()
        system.update_parameter_values({'c_0': 0.25})
        self.assertAlmostEqual(float(system.parameter_values[sympy.Symbol('c_0')]), 0.25)

    def test_zero_is_an_ordinary_value_here(self):
        # Zero is refused as a *scale*; as a value it is a number like any other, and this
        # is where a zero initial condition's value will live.
        system = self.system()
        system.update_parameter_values({'c_0': 0})
        self.assertEqual(system.parameter_values[sympy.Symbol('c_0')], sympy.Integer(0))

    def test_a_rejected_key_leaves_no_partial_update(self):
        system = self.system()
        with self.assertRaises(ValueError):
            system.update_parameter_values({'c_0': 2, 'x': 3})
        self.assertEqual(system.parameter_values, {})


class TestParameterValuesAgainstConstraints(TestCase):
    '''
    A constraint says something true of the parameters, so values that fail it and a
    constraint the values fail are the same mistake from two sides.  Whichever arrives
    second is refused.
    '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def test_values_consistent_with_a_constraint_are_accepted(self):
        system = self.system()
        system.add_definition('c_2 := c_0 + c_1')
        system.update_parameter_values({'c_0': 2, 'c_1': 3, 'c_2': 5})
        self.assertEqual(system.parameter_values[sympy.Symbol('c_2')], sympy.Integer(5))

    def test_values_inconsistent_with_a_constraint_are_refused(self):
        system = self.system()
        system.add_definition('c_2 := c_0 + c_1')
        with self.assertRaises(ConflictingParameterValues) as caught:
            system.update_parameter_values({'c_0': 2, 'c_1': 3, 'c_2': 6})
        message = str(caught.exception)
        self.assertIn('c_2 := c_0 + c_1', message)
        self.assertIn('6 == 5', message)

    def test_a_constraint_inconsistent_with_standing_values_is_refused(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2, 'c_1': 3})
        with self.assertRaises(ConflictingParameterValues):
            system.add_constraint('c_1 = c_0')

    def test_a_refused_constraint_is_not_added(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2, 'c_1': 3})
        with self.assertRaises(ConflictingParameterValues):
            system.add_constraint('c_1 = c_0')
        self.assertEqual(system.constraints, [])

    def test_a_partly_valued_constraint_says_nothing_yet(self):
        # c_2 has no value, so the constraint can still be satisfied by choosing one.
        system = self.system()
        system.add_definition('c_2 := c_0 + c_1')
        system.update_parameter_values({'c_0': 2, 'c_1': 3})
        self.assertNotIn(sympy.Symbol('c_2'), system.parameter_values)

    def test_floats_agree_within_the_shared_tolerance(self):
        system = self.system()
        system.add_definition('c_2 := c_0 + c_1')
        system.update_parameter_values({'c_0': 1.0, 'c_1': 2.0,
                                        'c_2': 3.0 + CONSISTENCY_TOLERANCE / 10})

    def test_floats_further_apart_than_the_tolerance_are_refused(self):
        system = self.system()
        system.add_definition('c_2 := c_0 + c_1')
        with self.assertRaises(ConflictingParameterValues):
            system.update_parameter_values({'c_0': 1.0, 'c_1': 2.0,
                                            'c_2': 3.0 + CONSISTENCY_TOLERANCE * 100})

    def test_the_tolerance_is_one_constant_for_both_halves_of_the_library(self):
        # ode_system cannot import numerics -- numpy would become mandatory for
        # `import desr` -- so the constant lives in sympy_helper and numerics re-exports
        # it.  A value the system accepted and the numerics then rejected would be a
        # contradiction the caller could do nothing about.
        from desr import numerics
        self.assertIs(numerics.CONSISTENCY_TOLERANCE, CONSISTENCY_TOLERANCE)


class TestCopyCarriesEverything(TestCase):
    '''
    `copy` is on the critical path of every reduction: a translator stores a copy of the
    system it was built for, and a reduced system stores a copy of the system it came
    from.  A field `copy` forgets is a field that silently empties, everywhere.

    So these compare the whole of `__dict__` rather than a list of fields anyone has to
    remember to extend.  A field added to `ODESystem` later and left out of `copy` fails
    here without being named.
    '''

    def fully_populated(self):
        '''An original system with every optional piece of state set.'''
        system = ODESystem.from_equations(['dx/dt = c_0*x*y',
                                           'dy/dt = c_1*(1-x)*(1-y)'])
        system.update_initial_conditions({'x': 'x_0'})
        system.add_constraint('c_0', 'c_1*2')
        system.add_definition('w := x + y')
        system.update_parameter_values({'c_1': 3})
        system.require_same_dimension(sympy.Symbol('x'), sympy.Symbol('y'))
        # Populated, not merely present: comparing two empty dicts passes while
        # checking nothing, which is how `copy` came to drop this one silently.
        system.set_dimensions({'x': 'concentration', 'y': 'concentration'})
        return system

    def a_reduction(self):
        '''A reduced system, which carries the provenance an original one does not.'''
        system = ODESystem.from_equations(
            ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)'])
        return ODETranslator(system).translate_general(normalise_parameters=False)

    def assert_copy_is_complete(self, system):
        duplicate = system.copy()
        self.assertEqual(sorted(vars(system)), sorted(vars(duplicate)),
                         'copy produced an object with different state')
        for field in sorted(vars(system)):
            with self.subTest(field=field):
                self.assertEqual(vars(system)[field], vars(duplicate)[field])

    def test_an_original_system_copies_completely(self):
        self.assert_copy_is_complete(self.fully_populated())

    def test_a_reduced_system_copies_completely(self):
        self.assert_copy_is_complete(self.a_reduction())

    def test_the_provenance_a_reduction_carries_is_not_empty(self):
        '''
        Guards the test above: comparing two empty records passes while saying nothing, and
        prey-predator's general reduction keeps no auxiliaries once they are normalised,
        which is how a check like that goes quietly hollow.
        '''
        reduced = self.a_reduction()
        self.assertTrue(reduced.named_symbols)
        self.assertTrue(reduced.symbol_kinds)
        self.assertTrue(reduced.auxiliary_names)
        self.assertIsNotNone(reduced.original_system)
        self.assertIsNotNone(reduced.scheme)

    def test_a_copy_does_not_share_mutable_state(self):
        ''' A copy that shares a dict is not a copy; editing one would edit the other. '''
        system = self.fully_populated()
        duplicate = system.copy()
        duplicate.update_parameter_values({'c_0': 6})
        self.assertNotIn(sympy.Symbol('c_0'), system.parameter_values)

    def test_editing_the_original_does_not_reach_a_translator(self):
        '''
        A translator stores a copy for this reason: the scaling matrix and multiplier
        describe the system as it was, so a later edit is not one the translator could
        honour even if it saw it.
        '''
        system = ODESystem.from_equations(['dx/dt = c_0*x'])
        translator = ODETranslator(system)
        system.update_parameter_values({'c_0': 5})
        self.assertEqual({}, translator.system.parameter_values)
        self.assertEqual(sympy.Integer(5), system.parameter_values[sympy.Symbol('c_0')])


class TestParameterValuesSurviveTheSystem(TestCase):
    ''' Values are part of the system, so they travel with it. '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def test_copy_carries_the_values(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        self.assertEqual(system.copy().parameter_values, system.parameter_values)

    def test_the_internal_builder_takes_them(self):
        system = self.system()
        rebuilt = ODESystem._from_variables(system.symbols, system.derivatives,
                                            parameter_values={'c_0': 2})
        self.assertEqual(rebuilt.parameter_values, {sympy.Symbol('c_0'): sympy.Integer(2)})

    def test_the_internal_builder_checks_them_against_its_constraints(self):
        system = self.system()
        system.add_constraint('c_1 = c_0')
        with self.assertRaises(ConflictingParameterValues):
            ODESystem._from_variables(system.symbols, system.derivatives,
                                      constraints=list(system.constraints),
                      parameter_values={'c_0': 2, 'c_1': 3})

    def test_repr_names_the_values(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        self.assertIn('parameter values: c_0 = 2', repr(system))

    def test_repr_is_unchanged_when_no_value_is_known(self):
        self.assertNotIn('parameter values', repr(self.system()))

    def test_a_renaming_substitution_carries_the_value_to_the_new_name(self):
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        renamed = system.subs({'c_0': 'd_0'})
        self.assertEqual(renamed.parameter_values,
                         {sympy.Symbol('d_0'): sympy.Integer(2)})

    def test_substituting_a_number_is_refused_even_the_known_value(self):
        # A value holds in one choice of units, so substituting it fixes that choice:
        # dx/dt = c_0*x*y loses the symmetry that rescales c_0.  The value is recorded,
        # and the symbol kept, by update_parameter_values.
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        for number in ('2', '7', '1'):
            with self.subTest(number=number):
                with self.assertRaises(ValueError) as caught:
                    system.subs({'c_0': number})
                self.assertIn('update_parameter_values', str(caught.exception))

    def test_substituting_zero_against_a_known_nonzero_value_is_refused(self):
        # 0 may be substituted, since no rescaling changes it; but c_0 = 2 and c_0 -> 0
        # are two statements about one quantity, and dropping either quietly is how a
        # wrong number reaches a paper.
        system = self.system()
        system.update_parameter_values({'c_0': 2})
        with self.assertRaises(ConflictingParameterValues) as caught:
            system.subs({'c_0': '0'})
        self.assertIn('c_0', str(caught.exception))


class TestNumericInitialConditions(TestCase):
    '''
    A number is a value, and in a system that has not been reduced a value still has
    units: a `0` for a concentration is a concentration, not the dimensionless `0` of a
    reduced system.  So the number becomes the value of a symbol, and the symbol carries
    the units.  Which is what lets a zero initial condition be stated at all.
    '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def test_a_number_becomes_a_symbol_with_that_value(self):
        system = self.system()
        system.update_initial_conditions({'x': 3})
        self.assertEqual(system.initial_conditions,
                         {sympy.Symbol('x'): sympy.Symbol('x_0')})
        self.assertEqual(system.parameter_values,
                         {sympy.Symbol('x_0'): sympy.Integer(3)})

    def test_zero_is_allowed_and_is_the_whole_point(self):
        system = self.system()
        system.update_initial_conditions({'x': 0})
        self.assertEqual(system.parameter_values[sympy.Symbol('x_0')], sympy.Integer(0))

    def test_the_minted_symbol_is_a_parameter(self):
        system = self.system()
        system.update_initial_conditions({'x': 0})
        self.assertIn(sympy.Symbol('x_0'), system.parameters)

    def test_the_symbol_enters_the_scaling_as_a_units_statement(self):
        # `x/x_0` is true about units whatever x_0's value turns out to be, so the
        # symbolic side is identical to naming the symbol by hand.
        by_number, by_name = self.system(), self.system()
        by_number.update_initial_conditions({'x': 0})
        by_name.update_initial_conditions({'x': 'x_0'})
        self.assertEqual(by_number.maximal_scaling_matrix(),
                         by_name.maximal_scaling_matrix())

    def test_a_float_works_too(self):
        system = self.system()
        system.update_initial_conditions({'x': 0.5})
        self.assertAlmostEqual(
            float(system.parameter_values[sympy.Symbol('x_0')]), 0.5)

    def test_a_bare_symbol_still_carries_no_value(self):
        system = self.system()
        system.update_initial_conditions({'x': 'x_0'})
        self.assertEqual(system.parameter_values, {})

    def test_an_existing_parameter_of_that_name_is_reused(self):
        system = self.system()
        system.update_initial_conditions({'x': 'x_0'})
        system.update_initial_conditions({'x': 0})
        self.assertEqual(system.initial_conditions,
                         {sympy.Symbol('x'): sympy.Symbol('x_0')})
        self.assertEqual(system.parameter_values[sympy.Symbol('x_0')],
                         sympy.Integer(0))

    def test_a_name_already_another_variables_initial_condition_is_refused(self):
        system = self.system()
        system.update_initial_conditions({'y': 'x_0'})
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions({'x': 0})
        self.assertIn('already the initial condition of y', str(caught.exception))

    def test_a_name_taken_by_a_variable_is_refused(self):
        system = ODESystem.from_equations(['dx/dt = c_0*x*x_0',
                                           'dx_0/dt = -c_0*x*x_0'])
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions({'x': 0})
        self.assertIn('already a variable', str(caught.exception))

    def test_an_expression_is_still_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions({'x': 'c_0 + c_1'})
        self.assertIn('c_0, c_1', str(caught.exception))

    def test_a_reduced_system_keeps_the_number_as_a_number(self):
        # Its symbols are dimensionless, so there is nothing for a symbol to carry.  This
        # is how `nu0(0) = 1` comes out of a reduction.
        reduced = ODETranslator(ODESystem.from_equations(MICHAELIS_MENTEN)).translate()
        variable = reduced.dependents[0]
        reduced.update_initial_conditions({variable: 1})
        self.assertEqual(reduced.initial_conditions, {variable: sympy.Integer(1)})
        self.assertEqual(reduced.parameter_values, {})


class TestZeroInitialConditionsThroughAReduction(TestCase):
    '''
    Michaelis-Menten with `C(0) = 0` and `P(0) = 0` stated rather than skipped, which is
    what the narrative has always had to gloss over.
    '''

    TEX = '\n'.join(['\\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\',
                     '\\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\',
                     '\\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\',
                     '\\frac{dP}{dt} &= k_2 C'])

    def system(self):
        system = ODESystem.from_tex(self.TEX)
        system.update_initial_conditions({'S': 'S_0', 'E': 'E_0', 'C': 0, 'P': 0})
        return system

    def test_the_zeros_can_be_stated(self):
        system = self.system()
        self.assertEqual(system.parameter_values,
                         {sympy.Symbol('C_0'): sympy.Integer(0),
                          sympy.Symbol('P_0'): sympy.Integer(0)})

    def test_the_default_order_does_not_scale_by_them(self):
        # New parameters land at the back of the parameter block, and the back is the keep
        # end, so a zero-valued initial condition is out of harm's way by default.
        system = self.system()
        translator = ODETranslator(system)
        must_not_be_zero = translator.symbols_that_must_not_be_zero('forward')
        self.assertNotIn(sympy.Symbol('C_0'), must_not_be_zero)
        self.assertNotIn(sympy.Symbol('P_0'), must_not_be_zero)

    def test_the_reduction_goes_through(self):
        system = self.system()
        reduced = ODETranslator(system).translate()
        self.assertTrue(reduced.is_reduced)

    def test_the_zero_is_visible_in_the_reduced_system(self):
        # Two reduced parameters are zero, each the invariant holding one of C_0, P_0 in
        # its numerator.  Derived, not restated.
        system = self.system()
        reduced = ODETranslator(system).translate()
        zero_valued = [parameter for parameter, value in reduced.parameter_values.items()
                       if value == 0]
        self.assertEqual(len(zero_valued), 2)

    def test_each_zero_reduced_parameter_is_an_initial_condition(self):
        system = self.system()
        reduced = ODETranslator(system).translate()
        zero_valued = {parameter for parameter, value in reduced.parameter_values.items()
                       if value == 0}
        self.assertTrue(zero_valued <= set(reduced.initial_conditions.values()))

    def test_scaling_by_a_zero_is_refused_if_the_order_asks_for_it(self):
        system = self.system()
        system.reorder_parameters(['C_0', 'P_0', 'k_1', 'k_2', 'k_m1', 'S_0', 'E_0'])
        translator = ODETranslator(system)
        with self.assertRaises(ValueError) as caught:
            translator.translate()
        self.assertIn('C_0', str(caught.exception))

    def test_naming_a_scale_that_already_exists_adds_no_symbol(self):
        # The other way to give a zero-start variable a scale: Segel & Slemrod measure the
        # complex in units of e_0, not of c(0).  No new symbol, so no extra reduced
        # parameter -- which is the cost of minting one.
        system = ODESystem.from_tex(self.TEX)
        system.update_initial_conditions({'S': 'S_0', 'E': 'E_0'})
        before = len(system.symbols)
        system.require_same_dimension('C', 'E_0')
        self.assertEqual(len(system.symbols), before)


class TestInitialConditionCallShapes(TestCase):
    '''
    An initial condition is `C(0) = 0` on paper, so it can be written that way, and the
    bare `C` that only this method ever needed still works.  All of the shapes mean the
    same thing.
    '''

    EQUATIONS = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']

    def system(self):
        return ODESystem.from_equations(self.EQUATIONS)

    def expected(self):
        return {sympy.Symbol('x'): sympy.Symbol('x_0')}

    def test_the_bare_variable_as_a_key(self):
        system = self.system()
        system.update_initial_conditions({'x': 0})
        self.assertEqual(system.initial_conditions, self.expected())

    def test_the_variable_at_zero_as_a_key(self):
        system = self.system()
        system.update_initial_conditions({'x(0)': 0})
        self.assertEqual(system.initial_conditions, self.expected())

    def test_one_equation_as_a_string(self):
        system = self.system()
        system.update_initial_conditions('x(0) = 0')
        self.assertEqual(system.initial_conditions, self.expected())

    def test_a_list_of_equations(self):
        system = self.system()
        system.update_initial_conditions(['x(0) = 0', 'y(0) = y_0'])
        self.assertEqual(set(map(str, system.initial_conditions)), {'x', 'y'})

    def test_a_set_of_equations(self):
        system = self.system()
        system.update_initial_conditions({'x(0) = 0'})
        self.assertEqual(system.initial_conditions, self.expected())

    def test_a_double_equals_reads_the_same_way(self):
        system = self.system()
        system.update_initial_conditions('x(0) == 0')
        self.assertEqual(system.initial_conditions, self.expected())

    def test_the_value_may_come_first(self):
        system = self.system()
        system.update_initial_conditions('x_0 = x(0)')
        self.assertEqual(system.initial_conditions, self.expected())

    def test_a_sympy_equality_works(self):
        system = self.system()
        system.update_initial_conditions(
            sympy.Eq(sympy.Function('x')(0), sympy.Integer(0)))
        self.assertEqual(system.initial_conditions, self.expected())

    def test_whitespace_inside_the_parenthesis_is_fine(self):
        system = self.system()
        system.update_initial_conditions({' x ( 0 ) ': 0})
        self.assertEqual(system.initial_conditions, self.expected())

    def test_all_the_shapes_agree(self):
        shapes = [{'x': 0}, {'x(0)': 0}, 'x(0) = 0', ['x(0) = 0'], {'x(0) = 0'}]
        results = []
        for shape in shapes:
            system = self.system()
            system.update_initial_conditions(shape)
            results.append((system.initial_conditions, system.parameter_values))
        for shape, result in zip(shapes[1:], results[1:]):
            with self.subTest(shape=shape):
                self.assertEqual(result, results[0])

    def test_an_equation_with_no_variable_at_zero_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions('x = 0')
        self.assertIn('Neither side', str(caught.exception))

    def test_two_equals_signs_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions('x(0) = 0 = 0')
        self.assertIn('not one initial condition', str(caught.exception))

    def test_one_side_alone_is_refused(self):
        system = self.system()
        with self.assertRaises(ValueError) as caught:
            system.update_initial_conditions(['x(0)'])
        self.assertIn('0 equals signs', str(caught.exception))


class TestTheTwoFacesOfAValue(TestCase):
    '''
    A reduced parameter is an invariant and an invariant is a monomial, so sometimes the
    expression is what you want to read and sometimes the number is.  Both are available,
    before and after a reduction.
    '''

    TEX = '\n'.join(['\\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\',
                     '\\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\',
                     '\\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\',
                     '\\frac{dP}{dt} &= k_2 C'])

    def system(self):
        system = ODESystem.from_tex(self.TEX)
        system.update_initial_conditions(['S(0) = S_0', 'E(0) = E_0',
                                          'C(0) = 0', 'P(0) = 0'])
        return system

    def test_the_expression_face_names_the_symbol(self):
        system = self.system()
        self.assertEqual(system.initial_conditions[sympy.Symbol('C')],
                         sympy.Symbol('C_0'))

    def test_the_value_face_gives_the_number(self):
        system = self.system()
        self.assertEqual(system.initial_condition_values[sympy.Symbol('C')],
                         sympy.Integer(0))

    def test_a_variable_whose_initial_value_is_unknown_is_absent(self):
        # Absent rather than present and meaningless.
        system = self.system()
        self.assertNotIn(sympy.Symbol('S'), system.initial_condition_values)
        self.assertIn(sympy.Symbol('S'), system.initial_conditions)

    def test_both_faces_survive_a_reduction(self):
        system = self.system()
        reduced = ODETranslator(system).translate()
        # The expression face is whichever invariant C's scale became; the value face is
        # still the zero that was stated.
        valued = reduced.initial_condition_values
        self.assertEqual(set(valued.values()), {sympy.Integer(0)})
        self.assertEqual(len(valued), 2)
        for variable in valued:
            with self.subTest(variable=variable):
                self.assertIn(reduced.initial_conditions[variable],
                              reduced.parameters)

    def test_value_of_evaluates_any_expression(self):
        system = self.system()
        system.update_parameter_values({'k_1': 2, 'k_2': 3})
        self.assertEqual(system.value_of('k_1 * k_2'), sympy.Integer(6))

    def test_value_of_returns_none_when_a_symbol_has_no_value(self):
        system = self.system()
        self.assertIsNone(system.value_of('k_1 * k_2'))

    def test_value_of_returns_none_when_a_variable_is_left_undetermined(self):
        system = self.system()
        self.assertIsNone(system.value_of('C_0 + C'))

    def test_a_known_zero_can_settle_an_expression_naming_a_variable(self):
        # C_0 is zero, so `C_0 * C` is zero whatever C does.  The question is whether the
        # values determine the expression, not whether every symbol in it has one.
        system = self.system()
        self.assertEqual(system.value_of('C_0 * C'), sympy.Integer(0))

    def test_value_of_a_known_zero_is_zero_not_none(self):
        # `None` means "not settled"; a settled zero must not be confused with it.
        system = self.system()
        self.assertEqual(system.value_of('C_0'), sympy.Integer(0))
        self.assertIsNotNone(system.value_of('C_0'))


class TestScalingSymmetries(TestCase):
    '''
    A row of the scaling matrix is a one-parameter group of scalings the equations
    admit.  `scaling_symmetries` writes the row out with its factor in place, which is
    the form a reader can check against the equations.
    '''

    MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                        'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    HL64 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    def systems(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        return (('Michaelis-Menten', ODESystem.from_equations(self.MICHAELIS_MENTEN)),
                ('prey-predator', ODESystem.from_equations(
                    ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                     'dp/dt = s*p*(1 - h*p / n)'])),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()),
                ('HL 6.4', ODESystem.from_equations(self.HL64)))

    def test_every_symmetry_leaves_the_equations_invariant(self):
        # The claim the report makes, checked against the equations rather than against
        # the matrix it came from.  A derivative dv/dt scales by the weight of v less
        # the weight of t, so substituting the symmetry into a right-hand side gives
        # that power of the factor times what was there.
        for label, system in self.systems():
            matrix = system.maximal_scaling_matrix()
            symbols = list(system.symbols)
            clock = symbols.index(system.indep_var)
            for row, symmetry in enumerate(system.scaling_symmetries()):
                # Taken from the images rather than assumed, so the test says nothing
                # about what the factor is called.
                appearing = set().union(*[image.free_symbols
                                          for image in symmetry.values()])
                factor, = appearing - set(system.symbols)
                for variable, derivative in system.derivative_dict.items():
                    if variable == system.indep_var:
                        continue
                    with self.subTest(system=label, symmetry=row, variable=str(variable)):
                        weight = matrix[row, symbols.index(variable)] - matrix[row, clock]
                        scaled = derivative.subs(symmetry, simultaneous=True)
                        self.assertEqual(0, sympy.simplify(
                            scaled - factor ** weight * derivative))

    def test_a_symbol_the_symmetry_fixes_is_left_out(self):
        # Hubert & Labahn 6.4's scaling does not act on t, which is the condition the
        # dependent-variable scheme is chosen by.  A symbol multiplied by 1 is noise in
        # a report of what moves.
        system = ODESystem.from_equations(self.HL64)
        symmetry, = system.scaling_symmetries()
        self.assertNotIn(system.indep_var, symmetry)
        self.assertEqual({sympy.Symbol('z_1'), sympy.Symbol('z_2')}, set(symmetry))

    def test_the_images_read_as_a_change_of_unit(self):
        # t lengthens by lambda and the rate constants shorten by it, which is what
        # changing the unit of time does and what [t] names that direction after.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        time, concentration = system.scaling_symmetries()
        first, second = sympy.Symbol('lambda_1'), sympy.Symbol('lambda_2')
        self.assertEqual(first * sympy.Symbol('t'), time[sympy.Symbol('t')])
        self.assertEqual(sympy.Symbol('k_2') / first, time[sympy.Symbol('k_2')])
        self.assertEqual(second * sympy.Symbol('s'),
                         concentration[sympy.Symbol('s')])

    def test_several_scalings_get_a_factor_each(self):
        # The rows are independent one-parameter groups.  One name across all of them
        # would read as a single group acting several times.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        factors = []
        for symmetry in system.scaling_symmetries():
            appearing = set().union(*[image.free_symbols
                                      for image in symmetry.values()])
            factors.append((appearing - set(system.symbols)).pop())
        self.assertEqual(len(factors), len(set(factors)))

    def test_one_scaling_keeps_the_bare_name(self):
        system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        symmetry, = system.scaling_symmetries()
        self.assertEqual(sympy.Symbol('z_1') / sympy.Symbol('lambda'),
                         symmetry[sympy.Symbol('z_1')])

    def test_the_factor_can_be_renamed(self):
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        symmetry, _ = system.scaling_symmetries(factor='mu')
        self.assertEqual(sympy.Symbol('mu_1') * sympy.Symbol('t'),
                         symmetry[sympy.Symbol('t')])

    def test_the_rows_line_up_with_the_dimension_names(self):
        # The i-th symmetry is the change of unit of the i-th dimension, which is what
        # lets a reader pair the two reports.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        dimensions = system.dimensions_of()
        for symmetry, (name, sign) in zip(
                system.scaling_symmetries(),
                system._dimension_names(system.maximal_scaling_matrix())):
            with self.subTest(dimension=str(name)):
                # The symbol the direction is named after is one the symmetry moves.
                named = sympy.Symbol(str(name)[1:-1])
                self.assertIn(named, symmetry)
                self.assertEqual(name ** sign, dimensions[named])


class TestStructuralDimensions(TestCase):
    '''
    A symbol's column of the scaling matrix says how it transforms under each scaling --
    its weight -- and weights written multiplicatively are dimensions.

    These are structural dimensions, from the equations.  Physical dimensions are
    contained among them, since a dimensionally consistent system is invariant under its
    own changes of unit, but the containment is usually strict and nothing here
    distinguishes the two.  Declaring physical dimensions changes none of this.
    '''

    MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                        'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'
    HL66 = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
            'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']
    HL64 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    def systems(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        return (('Michaelis-Menten', ODESystem.from_equations(self.MICHAELIS_MENTEN)),
                ('prey-predator', ODESystem.from_equations(
                    ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                     'dp/dt = s*p*(1 - h*p / n)'])),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    self.ENZYME_CHAIN).to_ode_system()),
                ('HL 6.6', ODESystem.from_equations(self.HL66)),
                ('HL 6.4', ODESystem.from_equations(self.HL64)))

    @staticmethod
    def dimension_of(monomial, dimensions, system):
        '''The dimension of a monomial, from the dimensions of its symbols.'''
        powers = monomial.as_powers_dict()
        return sympy.simplify(sympy.prod(
            [dimensions[s] ** powers.get(s, 0) for s in system.symbols]))

    def test_every_invariant_is_dimensionless(self):
        # A value is a number relative to a scale, so only at dimension 1 is it
        # independent of which scale was chosen.
        from desr.ode_translation import scale_action
        for label, system in self.systems():
            dimensions = system.dimensions_of()
            translator = ODETranslator(system)
            for monomial in scale_action(system.symbols, translator.herm_mult_n):
                with self.subTest(system=label, invariant=str(monomial)):
                    self.assertEqual(
                        1, self.dimension_of(monomial, dimensions, system))

    def test_the_auxiliaries_carry_one_dimension_each(self):
        # A * V_i is the identity, so the auxiliaries are a basis of dimension space:
        # r directions and r auxiliaries, one apiece and no two alike.
        from desr.ode_translation import scale_action
        for label, system in self.systems():
            dimensions = system.dimensions_of()
            translator = ODETranslator(system)
            carried = [self.dimension_of(monomial, dimensions, system)
                       for monomial in scale_action(system.symbols,
                                                    translator.herm_mult_i)]
            with self.subTest(system=label):
                self.assertEqual(translator.r, len(carried))
                self.assertEqual(len(carried), len(set(carried)))
                self.assertNotIn(1, carried)

    def test_symbols_the_equations_tie_together_share_a_dimension(self):
        # Nobody said c, e_0 and s are concentrations; the equations did.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        dimensions = system.dimensions_of()
        shared = {dimensions[sympy.Symbol(name)] for name in ('c', 'e_0', 's')}
        self.assertEqual(1, len(shared))

    def test_a_rate_constant_comes_out_an_inverse_time(self):
        # Read off the equations rather than asserted: k_2 is first order and k_1 is
        # second, and the dimensions say so without anyone naming a unit.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        dimensions = system.dimensions_of()
        time = dimensions[sympy.Symbol('t')]
        self.assertEqual(1 / time, dimensions[sympy.Symbol('k_2')])
        self.assertEqual(1 / (time * dimensions[sympy.Symbol('e_0')]),
                         dimensions[sympy.Symbol('k_1')])

    def test_a_direction_is_named_after_a_symbol_that_has_it(self):
        # Michaelis-Menten's first direction holds t at +1 and k_2 at -1.  Naming it
        # after the rate constant would be right and backwards to read, so +1 wins.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        dimensions = system.dimensions_of()
        self.assertEqual(sympy.Symbol('[t]'), dimensions[sympy.Symbol('t')])

    def test_a_direction_with_nothing_at_plus_one_falls_back_to_minus_one(self):
        # Hubert & Labahn 6.6 has no symbol of weight +1 in its single direction, but
        # z1 sits there at -1.  Both generate the same lattice direction, so naming by
        # the other one is presentation and changes no matrix.
        system = ODESystem.from_equations(self.HL66)
        dimensions = system.dimensions_of()
        self.assertEqual(sympy.Symbol('[z_1]'), dimensions[sympy.Symbol('z_1')])
        self.assertEqual(sympy.Symbol('[z_1]') ** -3, dimensions[sympy.Symbol('t')])

    def test_the_clock_can_be_dimensionless(self):
        # Hubert & Labahn 6.4's scaling does not act on t, which is the condition the
        # dependent-variable scheme is chosen by.  So t has dimension 1.
        system = ODESystem.from_equations(self.HL64)
        self.assertEqual(1, system.dimensions_of()[sympy.Symbol('t')])
        self.assertEqual(ODETranslator(system).scheme(),
                         ReductionScheme.DEP_VAR)

    def test_naming_physical_dimensions_would_change_none_of_this(self):
        # The enzyme chain has four structural dimensions.  A modeller would call three
        # of them concentration and one time, which says something about those
        # directions without changing them.
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        system = ChemicalReactionNetwork.from_diagram(
            self.ENZYME_CHAIN).to_ode_system()
        dimensions = system.dimensions_of()
        species = [dimensions[sympy.Symbol(name)] for name in ('e', 'f', 'x')]
        # All concentrations physically, and three different structural dimensions.
        self.assertEqual(3, len(set(species)))

    def test_the_translator_reads_dimensions_in_its_own_scaling(self):
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        translator = ODETranslator(system)
        self.assertEqual(system.dimensions_of(), translator.dimensions_of())

    def test_an_explicit_scaling_matrix_is_honoured(self):
        # A translator may hold a scaling other than the maximal one, and then the
        # dimensions are that one's.  Here the two agree, which is the point: the
        # argument is plumbed, not ignored.
        system = ODESystem.from_equations(self.MICHAELIS_MENTEN)
        matrix = system.maximal_scaling_matrix()
        self.assertEqual(system.dimensions_of(),
                         system.dimensions_of(scaling_matrix=matrix))


class TestPhysicalDimensions(TestCase):
    '''
    Physical dimensions are an overlay on the structural ones.  A dimensionally
    consistent system is invariant under its own changes of unit, so physical directions
    sit among the structural ones, usually strictly.  The gap is reduction that no choice
    of unit accounts for.
    '''

    MICHAELIS_MENTEN = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                        'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    ENZYME_CHAIN = 'x + e -> y + e\ny -> z\nz + f -> x + f'

    def michaelis_menten(self):
        return ODESystem.from_equations(self.MICHAELIS_MENTEN)

    def enzyme(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        return ChemicalReactionNetwork.from_diagram(self.ENZYME_CHAIN).to_ode_system()

    def test_a_few_declarations_determine_the_rest(self):
        # Two declarations out of seven symbols.  The structural weights fix the
        # relations between symbols, so the others follow.
        system = self.michaelis_menten()
        system.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        physical = system.physical_dimensions_of()

        time, concentration = sympy.Symbol('time'), sympy.Symbol('concentration')
        self.assertEqual(time, physical[sympy.Symbol('t')])
        self.assertEqual(concentration, physical[sympy.Symbol('s')])
        self.assertEqual(1 / time, physical[sympy.Symbol('k_2')])
        self.assertEqual(1 / (concentration * time), physical[sympy.Symbol('k_1')])

    def test_declaring_one_dimension_merges_structural_directions(self):
        # The enzyme chain gives e, f and x three different structural dimensions.
        # Declaring all three to be concentration identifies those directions, and
        # symbols that were never declared follow.
        system = self.enzyme()
        structural = system.dimensions_of()
        species = [structural[sympy.Symbol(name)] for name in ('e', 'f', 'x')]
        self.assertEqual(3, len(set(species)))

        system.set_dimensions({'t': 'time', 'e': 'concentration',
                               'f': 'concentration', 'x': 'concentration'})
        physical = system.physical_dimensions_of()
        self.assertEqual(
            1, len({physical[sympy.Symbol(name)] for name in ('e', 'f', 'x')}))
        self.assertEqual(physical[sympy.Symbol('e')], physical[sympy.Symbol('y')])
        self.assertEqual(physical[sympy.Symbol('e')], physical[sympy.Symbol('z')])

    def test_every_invariant_is_physically_dimensionless_too(self):
        # A change of unit is one of the scalings an invariant is invariant under, so an
        # invariant carries no dimension.  This is also the condition under which the
        # declarations are consistent.
        from desr.ode_translation import scale_action
        system = self.enzyme()
        system.set_dimensions({'t': 'time', 'e': 'concentration',
                               'f': 'concentration', 'x': 'concentration'})
        physical = system.physical_dimensions_of()
        translator = ODETranslator(system)
        for monomial in scale_action(system.symbols, translator.herm_mult_n):
            with self.subTest(invariant=str(monomial)):
                powers = monomial.as_powers_dict()
                self.assertEqual(1, sympy.simplify(sympy.prod(
                    [physical[s] ** powers.get(s, 0) for s in system.symbols])))

    def test_a_declaration_the_equations_contradict_is_refused(self):
        # k_2 multiplies a concentration to give a rate of change of concentration, so
        # it is an inverse time.  Declaring it a concentration has no solution.
        system = self.michaelis_menten()
        system.set_dimensions({'t': 'time', 'k_2': 'concentration'})
        with self.assertRaises(ValueError) as caught:
            system.physical_dimensions_of()
        self.assertIn('dimensionally consistent', str(caught.exception))

    def test_a_sum_is_not_a_dimension(self):
        system = self.michaelis_menten()
        with self.assertRaises(ValueError) as caught:
            system.set_dimension('t', 'time + length')
        self.assertIn('not a dimension', str(caught.exception))

    def test_a_symbol_of_another_system_is_refused(self):
        system = self.michaelis_menten()
        with self.assertRaises(ValueError) as caught:
            system.set_dimension('nonsense', 'time')
        self.assertIn('not a symbol of this system', str(caught.exception))

    @staticmethod
    def structural_names(dimension):
        '''The names in a dimension that are desr's own, written in brackets.'''
        return {name for name in dimension.free_symbols if str(name).startswith('[')}

    def in_declared_span(self, system, symbol):
        '''Whether a symbol's weight is a combination of the declared symbols' weights.'''
        matrix = system.maximal_scaling_matrix()
        symbols = list(system.symbols)
        declared = sympy.Matrix([[matrix[row, symbols.index(each)]
                                  for row in range(matrix.rows)]
                                 for each in system.physical_dimensions])
        weight = sympy.Matrix([[matrix[row, symbols.index(symbol)]
                                for row in range(matrix.rows)]])
        return declared.col_join(weight).rank() == declared.rank()

    def test_a_symbol_the_declarations_do_not_reach_keeps_a_name_of_desrs_own(self):
        # Declaring t and x reaches two of the enzyme chain's four directions.  A symbol
        # whose weight the declarations span gets declared names only; any other keeps a
        # structural name for the part no declaration reaches.  Nothing comes out 1
        # unless it is dimensionless.
        system = self.enzyme()
        system.set_dimensions({'t': 'time', 'x': 'concentration'})
        physical = system.physical_dimensions_of()

        self.assertEqual(sympy.Symbol('concentration'), physical[sympy.Symbol('x')])
        self.assertEqual(sympy.Symbol('time'), physical[sympy.Symbol('t')])
        reached = 0
        for symbol in system.symbols:
            with self.subTest(symbol=str(symbol)):
                spanned = self.in_declared_span(system, symbol)
                self.assertEqual(spanned, not self.structural_names(physical[symbol]))
                self.assertNotEqual(1, physical[symbol])
                reached += spanned
        # Some are reached and some are not, so both halves were tested.
        self.assertTrue(0 < reached < len(system.symbols))

    def test_the_mixed_dimensions_are_the_structural_ones_renamed(self):
        # Each declared name stands for the structural dimension of what it was declared
        # for.  Putting that back must give dimensions_of() exactly, for every symbol:
        # the mix-in renames and claims nothing else.
        for declarations in ({'t': 'time'}, {'t': 'time', 'x': 'concentration'},
                             {'k_2_3': '1/time', 'e': 'mass'}):
            with self.subTest(declared=declarations):
                system = self.enzyme()
                structural = system.dimensions_of()
                system.set_dimensions(declarations)
                physical = system.physical_dimensions_of()
                back = {}
                for symbol, dimension in system.physical_dimensions.items():
                    # A declared dimension is a single name to a power.
                    (name, power), = dimension.as_powers_dict().items()
                    back[name] = structural[symbol] ** sympy.Rational(1, power)
                for symbol in system.symbols:
                    self.assertEqual(
                        sympy.simplify(structural[symbol]),
                        sympy.simplify(physical[symbol].subs(back, simultaneous=True)),
                        str(symbol))

    def test_every_invariant_stays_dimensionless_however_little_is_declared(self):
        from desr.ode_translation import scale_action
        for declarations in ({}, {'t': 'time'}, {'t': 'time', 'x': 'concentration'}):
            with self.subTest(declared=declarations):
                system = self.enzyme()
                system.set_dimensions(declarations)
                physical = system.physical_dimensions_of()
                translator = ODETranslator(system)
                for monomial in scale_action(system.symbols, translator.herm_mult_n):
                    powers = monomial.as_powers_dict()
                    self.assertEqual(1, sympy.simplify(sympy.prod(
                        [physical[s] ** powers.get(s, 0) for s in system.symbols])))

    def test_declaring_the_rest_replaces_desrs_names(self):
        # The same system, said in full.  Only a declaration replaces a structural name.
        system = self.enzyme()
        system.set_dimensions({'t': 'time', 'x': 'concentration'})
        self.assertTrue(self.structural_names(
            system.physical_dimensions_of()[sympy.Symbol('e')]))

        system.set_dimensions({'e': 'concentration', 'f': 'concentration'})
        physical = system.physical_dimensions_of()
        concentration, time = sympy.Symbol('concentration'), sympy.Symbol('time')
        self.assertEqual(concentration, physical[sympy.Symbol('e')])
        # k_0_1 is second order, k_2_3 first, read off the equations as always.
        self.assertEqual(1 / (concentration * time), physical[sympy.Symbol('k_0_1')])
        self.assertEqual(1 / time, physical[sympy.Symbol('k_2_3')])
        for symbol, dimension in physical.items():
            self.assertFalse(self.structural_names(dimension), str(symbol))

    def test_nothing_declared_is_the_structural_dimensions(self):
        # Declaring nothing claims nothing: every dimension is desr's own.
        system = self.michaelis_menten()
        self.assertEqual({}, system.physical_dimensions)
        self.assertEqual(system.dimensions_of(), system.physical_dimensions_of())

    def test_naming_changes_nothing(self):
        # Physical dimensions are an overlay.  Whatever is declared, the scaling matrix,
        # the multiplier, its inverse, the structural dimensions and the reduced system
        # are the same.
        plain, named = self.enzyme(), self.enzyme()
        named.set_dimensions({'t': 'time', 'e': 'concentration',
                              'f': 'concentration', 'x': 'concentration'})

        self.assertEqual(plain.maximal_scaling_matrix(),
                         named.maximal_scaling_matrix())
        self.assertEqual(plain.dimensions_of(), named.dimensions_of())

        before = ODETranslator(plain)
        after = ODETranslator(named)
        self.assertEqual(before.herm_mult, after.herm_mult)
        self.assertEqual(before.inv_herm_mult, after.inv_herm_mult)
        self.assertEqual(before.r, after.r)
        self.assertEqual(before.translate(), after.translate())


class TestADimensionallyConsistentChangeOfVariables(TestCase):
    '''
    A change of variables that keeps the units straight leaves the number of scaling
    symmetries alone.  One that does not can raise it, and the extra symmetry is an
    artefact of the substitution rather than a property of the model.

    ``dx/dt = (a + b) x + b`` with ``c = a + b`` is the smallest case.  Writing ``c``
    in place of ``a + b`` and saying nothing else loses the fact that ``b`` and ``c``
    are added together, so desr is free to scale them separately.
    '''

    AS_WRITTEN = r'\frac{dx}{dt} &= (a + b) x + b'
    SUBSTITUTED = r'\frac{dx}{dt} &= (c) x + b'

    def count(self, system):
        return ODETranslator(system).num_scaling_symmetries

    def test_the_system_as_written_has_one(self):
        self.assertEqual(1, self.count(ODESystem.from_tex(self.AS_WRITTEN)))

    def test_substituting_silently_invents_a_second(self):
        # It is a symmetry of dx/dt = c x + b taken alone.  It rescales b and leaves
        # c alone, which is no change of units for a model in which c = a + b: nothing
        # in the model says b and c scale independently, only the substitution's
        # silence does.
        self.assertEqual(2, self.count(ODESystem.from_tex(self.SUBSTITUTED)))

    def test_requiring_the_same_unit_puts_it_back(self):
        system = ODESystem.from_tex(self.SUBSTITUTED)
        system.require_same_dimension('c', 'b')
        self.assertEqual(1, self.count(system))
        self.assertEqual(ODESystem.from_tex(self.AS_WRITTEN).maximal_scaling_matrix(),
                         system.maximal_scaling_matrix())

    def test_so_does_carrying_the_definition(self):
        # Keeping what c stands for keeps the count, even though the system now has a
        # symbol more.
        system = ODESystem.from_tex(self.AS_WRITTEN)
        system.add_definition('c', 'a+b')
        self.assertEqual(1, self.count(system))
        self.assertEqual(len(ODESystem.from_tex(self.AS_WRITTEN).symbols) + 1,
                         len(system.symbols))

    def test_the_reduction_is_smaller_when_the_symmetry_is_real(self):
        # What the invented symmetry buys, and why it is worth catching: it removes a
        # symbol the model still depends on.
        honest = ODESystem.from_tex(self.AS_WRITTEN)
        naive = ODESystem.from_tex(self.SUBSTITUTED)
        honest_reduced = ODETranslator(honest).translate()
        naive_reduced = ODETranslator(naive).translate()
        self.assertEqual(3, len(honest_reduced.symbols))
        self.assertEqual(2, len(naive_reduced.symbols))


class TestDimensionlessExpressions(TestCase):
    '''
    The quantities a scaling has to leave alone, which is what the exponent matrix is
    built from.  The claim that has to hold for every system, not only the tidy ones:
    their terms are its columns, all of them.
    '''

    EQUATIONS = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                 'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']

    def systems(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork

        with_initial = ODESystem.from_equations(self.EQUATIONS)
        with_initial.update_initial_conditions({'s': 's_0'})

        with_two_initial = ODESystem.from_equations(self.EQUATIONS)
        with_two_initial.update_initial_conditions({'s': 's_0', 'c': 'c_0'})

        with_constraint = ODESystem.from_equations(self.EQUATIONS)
        with_constraint.add_constraint(sympy.Symbol('k_2'), sympy.Symbol('k_m1'))

        conserved = ODESystem.from_equations(
            ['dn/dt = n*(r - k*p)', 'dp/dt = p*(k*n - d)', 'dw/dt = 0'])

        return (('plain', ODESystem.from_equations(self.EQUATIONS)),
                ('one initial condition', with_initial),
                ('two initial conditions', with_two_initial),
                ('a constraint', with_constraint),
                ('a conserved variable', conserved),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()),
                ('HL 6.4', ODESystem.from_equations(
                    ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'])))

    def test_their_terms_are_the_exponent_matrix_s_columns(self):
        # The whole claim.  A figure or a reader that works through these has worked
        # through everything the scaling matrix was computed from, with nothing left
        # over in the matrix that they never saw.
        for label, system in self.systems():
            with self.subTest(system=label):
                terms = sum(len(sympy.Add.make_args(row['scale_invariant']))
                            for row in system.dimensionless_expressions())
                self.assertEqual(system.exponent_matrix().shape[1], terms)

    def test_every_scaling_leaves_each_of_them_alone(self):
        # Why they are the right quantities: the scaling matrix annihilates every
        # term of every one of these, which is what it was solved for.
        for label, system in self.systems():
            scaling = system.maximal_scaling_matrix()
            symbols = list(system.symbols)
            for row in system.dimensionless_expressions():
                for term in sympy.Add.make_args(row['scale_invariant']):
                    with self.subTest(system=label, term=str(term)):
                        powers = term.as_powers_dict()
                        weights = scaling * sympy.Matrix(
                            [powers.get(symbol, 0) for symbol in symbols])
                        self.assertTrue(weights.is_zero_matrix)

    def test_an_initial_condition_is_reported_and_counted(self):
        system = ODESystem.from_equations(self.EQUATIONS)
        before = len(system.dimensionless_expressions())
        system.update_initial_conditions({'s': 's_0'})
        rows = system.dimensionless_expressions()

        self.assertEqual(before + 1, len(rows))
        self.assertEqual('initial condition', rows[-1]['kind'])
        self.assertEqual(sympy.Eq(sympy.Function('s')(0), sympy.Symbol('s_0')),
                         rows[-1]['statement'])
        self.assertEqual(sympy.Symbol('s') / sympy.Symbol('s_0'),
                         rows[-1]['scale_invariant'])

    def test_an_equation_row_holds_its_equation(self):
        # The scale-invariant quantity is (t/x) dx/dt, with the equation's right-hand
        # side in place of dx/dt.
        system = ODESystem.from_equations(self.EQUATIONS)
        t = system.independent_variable
        for row in system.dimensionless_expressions():
            with self.subTest(statement=str(row['statement'])):
                derivative = row['statement'].lhs
                symbol = derivative.expr
                self.assertEqual(sympy.Derivative(symbol, t), derivative)
                self.assertEqual(system.derivative_dict[symbol], row['statement'].rhs)
                self.assertEqual(0, sympy.simplify(
                    row['scale_invariant'] - t * row['statement'].rhs / symbol))

    def test_the_equations_come_first(self):
        # The order is the column order of the exponent matrix, and the equations are
        # the first block of it.
        system = ODESystem.from_equations(self.EQUATIONS)
        system.update_initial_conditions({'s': 's_0'})
        kinds = [row['kind'] for row in system.dimensionless_expressions()]
        self.assertEqual(['equation', 'equation', 'initial condition'], kinds)


class TestDimensionOfAMonomial(TestCase):
    '''
    ``[x]`` is read as the dimension of `x`, and that reading is defined for any
    monomial in the system's symbols, not only for the :math:`r` that name directions.
    '''

    def systems(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        return (('Michaelis-Menten', ODESystem.from_equations(
                    ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()),
                ('HL 6.6', ODESystem.from_equations(
                    ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                     'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])))

    @staticmethod
    def by_hand(monomial, system):
        '''The dimension worked out from the symbols' own dimensions, independently.'''
        dimensions = system.dimensions_of()
        powers = monomial.as_powers_dict()
        return sympy.simplify(sympy.prod(
            [dimensions[symbol] ** powers.get(symbol, 0)
             for symbol in system.symbols]))

    def test_it_agrees_with_multiplying_the_symbols_dimensions(self):
        for label, system in self.systems():
            translator = ODETranslator(system)
            for monomial in list(translator.forward_monomials()) + list(system.symbols):
                with self.subTest(system=label, monomial=str(monomial)):
                    self.assertEqual(self.by_hand(monomial, system),
                                     system.dimension_of(monomial))

    def test_every_invariant_is_dimensionless(self):
        for label, system in self.systems():
            translator = ODETranslator(system)
            for invariant in translator.invariant_monomials():
                with self.subTest(system=label, invariant=str(invariant)):
                    self.assertEqual(1, system.dimension_of(invariant))

    def test_a_symbol_agrees_with_dimensions_of(self):
        for label, system in self.systems():
            dimensions = system.dimensions_of()
            for symbol in system.symbols:
                with self.subTest(system=label, symbol=str(symbol)):
                    self.assertEqual(dimensions[symbol], system.dimension_of(symbol))

    def test_a_bracket_means_something_for_a_symbol_that_names_nothing(self):
        # The point of the reading.  [c] is not one of the names -- the direction is
        # named [e_0] -- and [c] still means a dimension, the same one.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        names, _ = system.dimension_matrix()
        self.assertNotIn(sympy.Symbol('[c]'), names)
        self.assertEqual(sympy.Symbol('[e_0]'), system.dimension_of(sympy.Symbol('c')))

    def test_a_sum_is_not_a_monomial(self):
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        with self.assertRaises(ValueError):
            system.dimension_of(sympy.Symbol('c') + sympy.Symbol('s'))


class TestDimensionMatrix(TestCase):
    '''
    :meth:`~desr.ode_system.ODESystem.dimension_matrix` says the same thing as
    :meth:`~desr.ode_system.ODESystem.dimensions_of`, in a shape a reader can read a
    column of.
    '''

    def systems(self):
        from desr.chemical_reaction_network import ChemicalReactionNetwork
        return (('Michaelis-Menten', ODESystem.from_equations(
                    ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
                     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])),
                ('prey-predator', ODESystem.from_equations(
                    ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )',
                     'dp/dt = s*p*(1 - h*p / n)'])),
                ('enzyme chain', ChemicalReactionNetwork.from_diagram(
                    'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()),
                ('HL 6.6', ODESystem.from_equations(
                    ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                     'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])),
                ('HL 6.4', ODESystem.from_equations(
                    ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'])))

    def test_a_column_is_that_symbol_s_dimension(self):
        # The whole claim.  Read a column down the names and the monomial that comes
        # out is what dimensions_of says, for every symbol of every system.
        for label, system in self.systems():
            with self.subTest(system=label):
                names, matrix = system.dimension_matrix()
                dimensions = system.dimensions_of()
                for column, symbol in enumerate(system.symbols):
                    monomial = sympy.prod([name ** matrix[row, column]
                                           for row, name in enumerate(names)])
                    self.assertEqual(dimensions[symbol], sympy.simplify(monomial),
                                     'column {} is not {}'.format(column, symbol))

    def test_it_is_the_scaling_matrix_up_to_row_signs(self):
        # Negating a row replaces lambda by 1/lambda, so this is the same scaling read
        # the other way up -- not a different matrix.
        for label, system in self.systems():
            with self.subTest(system=label):
                scaling = system.maximal_scaling_matrix()
                _, matrix = system.dimension_matrix()
                self.assertEqual(scaling.shape, matrix.shape)
                for row in range(scaling.shape[0]):
                    theirs, ours = list(scaling[row, :]), list(matrix[row, :])
                    self.assertIn(ours, (theirs, [-entry for entry in theirs]),
                                  'row {} is not +/- the scaling row'.format(row))

    def test_it_annihilates_the_exponent_matrix_too(self):
        # A negated row is still a scaling the system does not feel.
        for label, system in self.systems():
            with self.subTest(system=label):
                _, matrix = system.dimension_matrix()
                self.assertTrue(
                    (matrix * system.exponent_matrix()).is_zero_matrix)

    def test_hl_6_6_negates_its_row(self):
        # The case the convention exists for: z1 is the only symbol at weight +/-1
        # and it sits at -1, so the scaling matrix read as dimensions would have every
        # exponent backwards.
        system = ODESystem.from_equations(
            ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
             'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        self.assertEqual(sympy.Matrix([[3, -1, 5]]), system.maximal_scaling_matrix())
        names, matrix = system.dimension_matrix()
        self.assertEqual([sympy.Symbol('[z_1]')], names)
        self.assertEqual(sympy.Matrix([[-3, 1, -5]]), matrix)

    def test_michaelis_menten_needs_no_negation(self):
        # Where every name sits at +1 the two matrices agree, which is why reading a
        # scaling matrix as dimensions usually seems to work.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        _, matrix = system.dimension_matrix()
        self.assertEqual(system.maximal_scaling_matrix(), matrix)

    def test_equal_columns_are_exactly_equal_dimensions(self):
        for label, system in self.systems():
            with self.subTest(system=label):
                _, matrix = system.dimension_matrix()
                dimensions = system.dimensions_of()
                symbols = list(system.symbols)
                for left in range(len(symbols)):
                    for right in range(left + 1, len(symbols)):
                        same_column = (list(matrix[:, left])
                                       == list(matrix[:, right]))
                        same_dimension = (dimensions[symbols[left]]
                                          == dimensions[symbols[right]])
                        self.assertEqual(same_column, same_dimension,
                                         '{} and {}'.format(symbols[left],
                                                            symbols[right]))

    def test_which_way_up_a_row_ends_follows_the_naming_choice(self):
        # Michaelis-Menten's first direction holds t at +1 and both k_2 and k_m1 at
        # -1, so three symbols could name it and the sign is not forced by the
        # mathematics.  dimensions_of settles it, preferring +1, and the matrix
        # follows that -- it adds no choice of its own.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        scaling = system.maximal_scaling_matrix()
        alone_at_one = [symbol for column, symbol in enumerate(system.symbols)
                        if abs(scaling[0, column]) == 1 and scaling[1, column] == 0]
        self.assertEqual([sympy.Symbol('k_2'), sympy.Symbol('k_m1'),
                          sympy.Symbol('t')], alone_at_one)

        names, _ = system.dimension_matrix()
        self.assertEqual(sympy.Symbol('[t]'), names[0])
        self.assertIn(sympy.Symbol('[t]'),
                      system.dimensions_of()[sympy.Symbol('k_2')].free_symbols)

    def test_the_clock_names_its_direction_even_sitting_at_minus_one(self):
        # Where the two rules disagree.  This direction holds e_0 at +1 and t at -1,
        # so preferring +1 would name it [e_0]; the independent variable is preferred
        # ahead of that, and the row is negated to put the clock at +1.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        self.assertEqual((sympy.Symbol('e_0'), sympy.Symbol('k_1'),
                          sympy.Symbol('k_2'), sympy.Symbol('k_m1'),
                          sympy.Symbol('t'), sympy.Symbol('c'), sympy.Symbol('s')),
                         system.symbols)
        crafted = sympy.Matrix([[1, 0, 0, 0, -1, 0, 0]])

        names, matrix = system.dimension_matrix(crafted)
        self.assertEqual([sympy.Symbol('[t]')], names)
        self.assertEqual(sympy.Matrix([[-1, 0, 0, 0, 1, 0, 0]]), matrix)

        dimensions = system.dimensions_of(crafted)
        self.assertEqual(sympy.Symbol('[t]'), dimensions[sympy.Symbol('t')])
        self.assertEqual(1 / sympy.Symbol('[t]'), dimensions[sympy.Symbol('e_0')])

    def test_a_direction_the_clock_does_not_reach_falls_back_to_plus_one(self):
        # Michaelis-Menten's second direction has t at weight 0, so the clock is no
        # candidate and the +1 rule picks the first of e_0, c, s.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        names, _ = system.dimension_matrix()
        self.assertEqual([sympy.Symbol('[t]'), sympy.Symbol('[e_0]')], names)

    def test_a_direction_no_symbol_can_name_falls_back(self):
        # A row is primitive, but primitive does not mean it holds a +/-1: (2, 3)
        # holds neither, and then no symbol of the system has that dimension to be
        # named after.  The label counts from one, as the scaling factors do.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        crafted = sympy.Matrix([[2, 3, 0, 0, 0, 0, 0]])

        names, matrix = system.dimension_matrix(crafted)
        self.assertEqual([sympy.Symbol('[dimension_1]')], names)
        # Nothing is negated: there is no naming symbol whose sign could ask for it.
        self.assertEqual(crafted, matrix)

        dimensions = system.dimensions_of(crafted)
        label = sympy.Symbol('[dimension_1]')
        self.assertEqual(label ** 2, dimensions[sympy.Symbol('e_0')])
        self.assertEqual(label ** 3, dimensions[sympy.Symbol('k_1')])
        # And no symbol of the system has the bare dimension, which is the whole
        # reason the direction had to be labelled rather than named.
        self.assertNotIn(label, dimensions.values())

    def test_it_takes_the_scaling_it_is_given(self):
        # As dimensions_of does, so a reduction that uses something other than the
        # maximal scaling gets dimensions that match it.
        system = ODESystem.from_equations(
            ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
             'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        one_row = system.maximal_scaling_matrix()[0, :]
        names, matrix = system.dimension_matrix(one_row)
        self.assertEqual(1, matrix.shape[0])
        self.assertEqual(len(names), matrix.shape[0])
        dimensions = system.dimensions_of(one_row)
        for column, symbol in enumerate(system.symbols):
            monomial = sympy.prod([name ** matrix[row, column]
                                   for row, name in enumerate(names)])
            self.assertEqual(dimensions[symbol], sympy.simplify(monomial))


class TestConstructionEqualityAndSmallMethods(TestCase):

    def test_constraints_must_be_a_list_of_equalities(self):
        t, x, k = sympy.symbols('t x k')
        with self.assertRaises(TypeError) as caught:
            ODESystem._from_variables([t, x, k], [1, -k * x, None], indep_var=t,
                                      constraints=sympy.Eq(k, 1))
        self.assertIn('must be a list', str(caught.exception))
        with self.assertRaises(TypeError) as caught:
            ODESystem._from_variables([t, x, k], [1, -k * x, None], indep_var=t,
                                      constraints=[k - 1])
        self.assertIn('is not a sympy equality', str(caught.exception))

    def test_a_symbol_in_an_equation_that_is_not_among_the_variables(self):
        t, x, k = sympy.symbols('t x k')
        with self.assertRaises(RuntimeError) as caught:
            ODESystem._from_variables([t, x], [1, -k * x], indep_var=t)
        self.assertIn('not in the list of symbols', str(caught.exception))

    def test_a_parameter_against_a_conserved_variable_from_the_other_side(self):
        x, w, t = sympy.symbols('x w t')
        conserved = ODESystem({w: sympy.Integer(0), x: w * x})
        parameter = ODESystem({x: w * x})
        self.assertNotEqual(parameter, conserved)

    def test_the_same_equations_in_another_independent_variable(self):
        # dt/dt = 1, ds/dt = 1, dx/dt = x against dt/ds = 1, ds/ds = 1, dx/ds = x: the
        # same three right-hand sides, and not the same system.
        t, s, x = sympy.symbols('t s x')
        one = sympy.Integer(1)
        in_t = ODESystem({s: one, x: x})
        in_s = ODESystem({t: one, x: x}, indep_var=s)
        self.assertNotEqual(in_t, in_s)

    def test_collecting_terms_does_not_change_the_equations(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        before = system.copy()
        system.simplify_derivatives()
        self.assertEqual(before, system)
        for old, new in zip(before.derivatives, system.derivatives):
            if old is not None:
                self.assertEqual(0, sympy.expand(old - new))

    def test_the_same_dimension_requirements_are_kept_as_given(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        system.require_same_dimension('s', 'c')
        s, c = sympy.symbols('s c')
        self.assertEqual(((s, c),), system.dimension_requirements)

    def test_a_same_dimension_requirement_on_a_symbol_the_system_does_not_have(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        for lhs, rhs in (('q', 'c'), ('s', 'q*c')):
            with self.subTest(lhs=lhs, rhs=rhs):
                with self.assertRaises(ValueError) as caught:
                    system.require_same_dimension(lhs, rhs)
                self.assertIn('names q, which is not a symbol of this system',
                              str(caught.exception))
        self.assertEqual((), system.dimension_requirements)

    def test_the_dimension_of_something_that_is_not_a_monomial(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        with self.assertRaises(ValueError):
            system.dimension_of('s + c')

    def test_a_system_from_a_dict_with_initial_conditions(self):
        x, k, x_0, t = sympy.symbols('x k x_0 t')
        system = ODESystem.from_dict({x: -k * x}, initial_conditions={x: x_0})
        self.assertEqual({x: x_0}, dict(system.initial_conditions))
        self.assertIn(x_0, system.symbols)
        self.assertIn(x_0, system.parameters)

    def test_initial_conditions_at_construction_are_those_given_afterwards(self):
        # In each form an initial condition may be written.
        for conditions in ({'x': 'x_0'}, {'x(0)': 'x_0'}, {'x': 2}):
            with self.subTest(conditions=conditions):
                afterwards = ODESystem.from_equations(['dx/dt = -k*x'])
                afterwards.update_initial_conditions(dict(conditions))
                at_once = ODESystem.from_equations(['dx/dt = -k*x'],
                                                   initial_conditions=dict(conditions))
                self.assertEqual(dict(afterwards.initial_conditions),
                                 dict(at_once.initial_conditions))
                self.assertEqual(set(afterwards.symbols), set(at_once.symbols))
                self.assertEqual(afterwards, at_once)

    def test_building_from_a_dict_leaves_the_dict_alone(self):
        x, k = sympy.symbols('x k')
        rates = {x: -k * x}
        ODESystem.from_dict(rates)
        self.assertEqual([x], list(rates))
        self.assertEqual(-k * x, rates[x])

    def test_none_in_a_dict_declares_a_parameter(self):
        # #127: it failed with an AttributeError.  None is how `derivatives` holds a
        # parameter, so it means the same thing in a dict, in both constructors.
        x, k, m = sympy.symbols('x k m')
        for build in (ODESystem, ODESystem.from_dict):
            for rates in ({x: -k * x, m: None}, {'x': '-k*x', 'm': None}):
                with self.subTest(build=build, rates=rates):
                    system = build(rates)
                    self.assertEqual((k, m), system.parameters)
                    self.assertEqual((x,), system.dependents)
                    self.assertIsNone(system.derivatives[system.symbols.index(m)])

    def test_none_for_a_symbol_the_equations_use_is_that_parameter(self):
        x, k = sympy.symbols('x k')
        self.assertEqual(ODESystem({x: -k * x}), ODESystem({x: -k * x, k: None}))

    def test_a_system_builds_another_from_its_symbols_and_derivatives(self):
        # The point of reading None: one system's equations forward to another with its
        # parameters, including one no equation mentions.
        system = ODESystem.from_dict({'x': '-k*x', 'm': None})
        rebuilt = ODESystem(dict(zip(system.symbols, system.derivatives)))
        self.assertEqual(system, rebuilt)
        self.assertEqual(system.parameters, rebuilt.parameters)
        # A system in another variable, such as a reduced one in tau, needs it said:
        # without it, {tau: 1} reads as an equation for a dependent tau, in t.
        reduced = ODETranslator(ODESystem.from_equations(MICHAELIS_MENTEN)).translate()
        self.assertNotEqual(sympy.Symbol('t'), reduced.independent_variable)
        rebuilt = ODESystem(dict(zip(reduced.symbols, reduced.derivatives)),
                            indep_var=reduced.independent_variable)
        self.assertEqual(reduced, rebuilt)
        self.assertEqual(reduced.parameters, rebuilt.parameters)
        # The oracle can fail: `derivative_dict` holds only the symbols with an equation,
        # and loses the parameter nothing mentions.
        self.assertNotIn(sympy.Symbol('m'), ODESystem(system.derivative_dict).symbols)

    def test_a_system_is_not_declared_reduced(self):
        # A system is reduced when a reduction made it, which records how.
        import inspect
        for constructor in (ODESystem.from_equations, ODESystem.from_dict,
                            ODESystem.from_tex):
            with self.subTest(constructor=constructor.__name__):
                self.assertNotIn('is_reduced', inspect.signature(constructor).parameters)
        with self.assertRaises(TypeError):
            ODESystem(equations=['dx/dt = -k*x'], is_reduced=True)
        self.assertFalse(hasattr(ODESystem, 'constraint_symbols'))

    def test_the_constructors_options_are_given_by_name(self):
        # Removing an argument would otherwise slide the ones after it into its place.
        with self.assertRaises(TypeError):
            ODESystem.from_equations(['dx/dt = -k*x'], 't')
        with self.assertRaises(TypeError):
            ODESystem.from_dict({'x': '-k*x'}, 't')
        with self.assertRaises(TypeError):
            ODESystem.from_tex(r'\frac{dx}{dt} = -k x', ['k'])

    def test_a_symbol_given_twice_with_none_says_so(self):
        m = sympy.Symbol('m')
        with self.assertRaisesRegex(ValueError, 'm is given twice, None, declaring it a '
                                                'parameter and None, declaring it a parameter'):
            ODESystem({'x': '-k*x', 'm': None, m: None})

    def test_none_for_the_independent_variable_is_refused(self):
        x, k, t = sympy.symbols('x k t')
        with self.assertRaisesRegex(ValueError, 't is the independent variable'):
            ODESystem({x: -k * x, t: None})

    def test_substituting_with_or_without_expanding_gives_the_same_system(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        k_1, k = sympy.symbols('k_1 k')
        plain = system.subs({k_1: 2 * k})
        self.assertEqual(plain, system.expanded().subs({k_1: 2 * k}))
        self.assertEqual(plain, plain.expanded())


class TestWhatASystemPrintsAndFactors(TestCase):

    def test_its_repr_has_the_initial_conditions_and_the_constraints(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        system.update_initial_conditions({'s': 's_0'})
        e_0, s_0 = sympy.symbols('e_0 s_0')
        system.add_constraint(e_0, 2 * s_0)
        lines = repr(system).splitlines()
        self.assertIn('s(0) = s_0', lines)
        self.assertIn('e_0 == 2*s_0', lines)

    def test_factoring_after_a_substitution_gives_the_same_system(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        k_1, k = sympy.symbols('k_1 k')
        self.assertEqual(system.subs({k_1: 2 * k}),
                         system.subs({k_1: 2 * k}).factored())


class TestTheShortWays(TestCase):
    '''
    `translator` and `reduce_scaling_symmetries` are each defined as the lines they stand
    for.  They are held to that: the same translator, the same reduced system.
    '''

    SYSTEMS = {
        'Michaelis-Menten': MICHAELIS_MENTEN,
        'Hubert & Labahn 6.4': ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'],
        'Hubert & Labahn 6.6': ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
                                'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'],
    }

    def test_the_translator_is_the_one_built_from_the_system(self):
        for label, equations in self.SYSTEMS.items():
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                short, long = system.translator(), ODETranslator(system)
                self.assertEqual(long.scaling_matrix, short.scaling_matrix)
                self.assertEqual(long.herm_mult, short.herm_mult)
                self.assertEqual(long.scheme(), short.scheme())

    def test_its_options_reach_the_translator(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        named = system.translator(naming_scheme={'parameters': 'pi'})
        self.assertEqual('pi', named.naming_scheme['parameters'])

    def test_the_reduction_is_the_one_the_translator_gives(self):
        for label, equations in self.SYSTEMS.items():
            with self.subTest(system=label):
                system = ODESystem.from_equations(equations)
                long = ODETranslator(system).translate()
                short = system.reduce_scaling_symmetries()
                self.assertEqual(long, short)
                self.assertEqual(dict(long.named_symbols), dict(short.named_symbols))
                self.assertEqual(long.scheme, short.scheme)

    def test_its_options_reach_the_reduction(self):
        system = ODESystem.from_equations(self.SYSTEMS['Hubert & Labahn 6.6'])
        translator = ODETranslator(system)
        for options in ({'normalise_parameters': False}, {'include_auxiliaries': False},
                        {'rescale_clock': False}):
            with self.subTest(options=options):
                self.assertEqual(translator.translate(**options),
                                 system.reduce_scaling_symmetries(**options))

    def test_the_system_is_left_as_it_was(self):
        system = ODESystem.from_equations(MICHAELIS_MENTEN)
        before = system.copy()
        system.reduce_scaling_symmetries()
        self.assertEqual(before, system)
        self.assertEqual(before.symbols, system.symbols)


class TestTheTwoCompartmentModel(TestCase):
    '''
    What `docs/source/examples/linear_compartment.rst` shows.  Replacing the total loss
    rate `a_2 + a_12` by one symbol removes the sum that made `a_12` a rate, and the
    reduction then finds a third symmetry and a second unit of material.
    '''

    AS_WRITTEN = r'''
    \frac{dz_1}{dt} &= -a_1 z_1 + a_12 z_2\\
    \frac{dz_2}{dt} &= -(a_2 + a_12) z_2 + u_2
    '''
    LUMPED = r'''
    \frac{dz_1}{dt} &= -a_1 z_1 + a_12 z_2\\
    \frac{dz_2}{dt} &= -b_22 z_2 + u_2
    '''
    # The page's variable orders.  The parameters at the front are used as units: the
    # input, and the loss rate of compartment 2 under whichever name it has.
    ORDER_AS_WRITTEN = ['u_2', 'a_2', 'a_1', 'a_12', 't', 'z_1', 'z_2']
    ORDER_LUMPED = ['u_2', 'b_22', 'a_12', 'a_1', 't', 'z_1', 'z_2']
    ORDER_RELATED = ['a_2', 'u_2', 'a_1', 'a_12', 'b_22', 't', 'z_1', 'z_2']
    ORDER_SAME_UNIT = ['u_2', 'b_22', 'a_1', 'a_12', 't', 'z_1', 'z_2']

    def as_written(self):
        system = ODESystem.from_tex(self.AS_WRITTEN)
        system.reorder_symbols(self.ORDER_AS_WRITTEN)
        return system

    def lumped(self):
        system = ODESystem.from_tex(self.LUMPED)
        system.reorder_symbols(self.ORDER_LUMPED)
        return system

    def test_as_written_it_has_two_symmetries_and_one_unit_of_material(self):
        system = self.as_written()
        self.assertEqual(2, ODETranslator(system).num_scaling_symmetries)
        dimensions = system.dimensions_of()
        z_1, z_2 = sympy.symbols('z_1 z_2')
        self.assertEqual(dimensions[z_1], dimensions[z_2])
        self.assertEqual(2, len(system.reduce_scaling_symmetries().parameters))

    def test_as_written_time_is_in_units_of_the_loss_from_compartment_two(self):
        reduced = self.as_written().reduce_scaling_symmetries()
        t, a_1, a_2, a_12, u_2, z_1, z_2 = sympy.symbols('t a_1 a_2 a_12 u_2 z_1 z_2')
        images = reduced.named_symbols
        self.assertEqual(a_2 * t, images[reduced.independent_variable])
        self.assertEqual({a_2 * z_1 / u_2, a_2 * z_2 / u_2},
                         {images[symbol] for symbol in reduced.dependents})
        self.assertEqual({a_1 / a_2, a_12 / a_2},
                         {images[symbol] for symbol in reduced.parameters})

    def test_lumped_it_has_three_and_two_units(self):
        system = self.lumped()
        self.assertEqual(3, ODETranslator(system).num_scaling_symmetries)
        dimensions = system.dimensions_of()
        z_1, z_2 = sympy.symbols('z_1 z_2')
        self.assertNotEqual(dimensions[z_1], dimensions[z_2])
        self.assertEqual(1, len(system.reduce_scaling_symmetries().parameters))

    def test_the_lumped_reduction_is_true_of_the_model_as_written(self):
        # Put b_22 = a_2 + a_12 into what each reduced symbol denotes.  The reduced
        # equations must then hold along the model as written, by the chain rule.
        model = ODESystem.from_tex(self.AS_WRITTEN)
        reduced = self.lumped().reduce_scaling_symmetries()
        a_2, a_12, b_22 = sympy.symbols('a_2 a_12 b_22')
        denotes = {symbol: monomial.subs(b_22, a_2 + a_12)
                   for symbol, monomial in reduced.named_symbols.items()}
        rates = {symbol: (sympy.Integer(0) if rate is None else rate)
                 for symbol, rate in zip(model.symbols, model.derivatives)}

        def rate_of(expression):
            return sum(sympy.diff(expression, symbol) * rate
                       for symbol, rate in rates.items())

        clock = reduced.independent_variable
        clock_rate = rate_of(denotes[clock])
        checked = 0
        for symbol, rate in zip(reduced.symbols, reduced.derivatives):
            if symbol == clock or rate is None:
                continue
            claimed = rate.subs(denotes, simultaneous=True) * clock_rate
            self.assertEqual(0, sympy.simplify(rate_of(denotes[symbol]) - claimed))
            checked += 1
        self.assertEqual(2, checked)
        # And the parameter it depends on is not a monomial in the model's own.
        kappa = next(iter(reduced.parameters))
        self.assertEqual(sympy.Symbol('a_1') / (a_2 + a_12), denotes[kappa])

    def test_the_relation_or_the_same_unit_gives_two_symmetries_back(self):
        related = ODESystem.from_tex(self.LUMPED)
        related.add_definition('b_22', 'a_2 + a_12')
        related.reorder_symbols(self.ORDER_RELATED)
        same_unit = ODESystem.from_tex(self.LUMPED)
        same_unit.require_same_dimension('b_22', 'a_12')
        same_unit.reorder_symbols(self.ORDER_SAME_UNIT)
        z_1, z_2 = sympy.symbols('z_1 z_2')
        for system in (related, same_unit):
            self.assertEqual(
                2, ODETranslator(system).num_scaling_symmetries)
            dimensions = system.dimensions_of()
            self.assertEqual(dimensions[z_1], dimensions[z_2])
        self.assertEqual(3, len(related.reduce_scaling_symmetries().parameters))
        self.assertEqual(2, len(same_unit.reduce_scaling_symmetries().parameters))


class TestTheConstructor(TestCase):
    '''
    ODESystem takes only forms that say which derivative belongs to which symbol: a dict,
    or the equations as text, named as equations or as LaTeX.
    '''

    EQUATIONS = ['dx/dt = -k*x + y', 'dy/dt = x']
    TEX = r'\frac{dx}{dt} &= -k x + y \\ \frac{dy}{dt} &= x'

    def test_the_three_forms_build_the_system_the_from_methods_build(self):
        x, y, k = sympy.symbols('x y k')
        expected = ODESystem.from_equations(self.EQUATIONS)
        self.assertEqual(expected, ODESystem(equations=self.EQUATIONS))
        self.assertEqual(expected, ODESystem(equations='\n'.join(self.EQUATIONS)))
        self.assertEqual(ODESystem.from_tex(self.TEX), ODESystem(tex=self.TEX))
        self.assertEqual(ODESystem.from_dict({x: -k * x + y, y: x}),
                         ODESystem({x: -k * x + y, y: x}))
        # And they are one system written three ways.
        self.assertEqual(expected.derivative_dict, ODESystem(tex=self.TEX).derivative_dict)
        self.assertEqual(expected.derivative_dict,
                         ODESystem({x: -k * x + y, y: x}).derivative_dict)

    def test_the_pairing_is_in_the_syntax(self):
        # The two systems parallel lists could not tell apart by looking.
        x, y = sympy.symbols('x y')
        growth = ODESystem({x: x, y: y})
        swapped = ODESystem({x: y, y: x})
        self.assertNotEqual(growth, swapped)
        self.assertEqual(x, growth.derivative_dict[x])
        self.assertEqual(y, swapped.derivative_dict[x])

    def test_options_reach_the_parser(self):
        system = ODESystem(equations=['dx/dt = -k*x'], initial_conditions={'x': 'x_0'},
                           parameters=['k'])
        self.assertEqual({sympy.Symbol('x'): sympy.Symbol('x_0')}, system.initial_conditions)
        # primes reaches from_tex: read as a derivative, x' gives x an equation.
        primed = ODESystem(tex=r"x' &= -k x", primes='derivative')
        self.assertEqual(-sympy.Symbol('k') * sympy.Symbol('x'),
                         primed.derivative_dict[sympy.Symbol('x')])

    def test_parallel_lists_are_refused(self):
        t, x, k = sympy.symbols('t x k')
        for arguments in (([t, x, k], [1, -k * x, None]), ([t, x, k],)):
            with self.subTest(arguments=len(arguments)):
                with self.assertRaises(TypeError) as caught:
                    ODESystem(*arguments)
                self.assertIn('parallel lists', str(caught.exception))

    def test_the_dict_may_hold_strings(self):
        x, k, s = sympy.symbols('x k s')
        self.assertEqual(ODESystem({x: -k * x}), ODESystem({'x': '-k*x'}))
        self.assertEqual(ODESystem({x: -k * x}, indep_var=s),
                         ODESystem({'x': '-k*x'}, indep_var='s'))

    def test_a_list_of_equations_without_its_keyword_is_refused(self):
        with self.assertRaises(TypeError) as caught:
            ODESystem(self.EQUATIONS)
        self.assertIn('equations=', str(caught.exception))

    def test_a_string_without_a_keyword_is_refused(self):
        for text in ('dx/dt = -k*x', self.TEX):
            with self.assertRaises(TypeError) as caught:
                ODESystem(text)
            self.assertIn('equations=', str(caught.exception))
            self.assertIn('tex=', str(caught.exception))

    def test_exactly_one_form(self):
        with self.assertRaises(TypeError) as caught:
            ODESystem()
        self.assertIn('none was given', str(caught.exception))
        with self.assertRaises(TypeError) as caught:
            ODESystem(equations=self.EQUATIONS, tex=self.TEX)
        self.assertIn('equations= and tex= were given', str(caught.exception))


class TestEquationsSayTheirIndependentVariable(TestCase):
    '''
    The independent variable of a system is the variable its derivatives are taken with
    respect to, and a line `dx/ds = ...` says that it is `s`.  The dict form says it
    without any parsing, `ODESystem({x: rate}, indep_var=s)`, so it is what the equations
    are compared against.

    `t` is the default.  A line written in `t` settles that it is `t`, and then a line
    such as `da/db = 3` is what it has always been, a relation among the parameters `da`
    and `db`.  Only when no line is in `t` do the lines themselves say.
    '''

    def setUp(self):
        self.x, self.y, self.k = sympy.symbols('x y k')

    def in_the_variable(self, name):
        x, y, k = self.x, self.y, self.k
        return ODESystem({x: -k*x, y: k*x - y}, indep_var=sympy.Symbol(name))

    def test_the_lines_say_which_it_is(self):
        for name in ('s', 'tau', 'x_1', 'time'):
            with self.subTest(independent_variable=name):
                read = ODESystem(equations=['dx/d{} = -k*x'.format(name),
                                            'dy/d{} = k*x - y'.format(name)])
                self.assertEqual(sympy.Symbol(name), read.independent_variable)
                self.assertEqual(self.in_the_variable(name), read)
                self.assertEqual(read, ODESystem.from_equations(
                    ['dx/d{} = -k*x'.format(name), 'dy/d{} = k*x - y'.format(name)],
                    indep_var=name))

    def test_t_is_still_read_and_is_still_the_default(self):
        self.assertEqual(self.in_the_variable('t'),
                         ODESystem(equations=['dx/dt = -k*x', 'dy/dt = k*x - y']))
        # No derivative line at all leaves nothing to read.
        self.assertEqual(sympy.Symbol('t'),
                         ODESystem(equations=[]).independent_variable)

    def test_the_lines_a_system_prints_read_back_as_the_system(self):
        for name in ('t', 's', 'tau'):
            with self.subTest(independent_variable=name):
                system = self.in_the_variable(name)
                printed = [line for line in repr(system).splitlines()
                           if not line.startswith('parameters:')]
                self.assertEqual(3, len(printed))
                self.assertEqual(system, ODESystem(equations=printed))

    def test_spaces_do_not_change_the_reading(self):
        space, time, c = sympy.symbols('space time c')
        written = ODESystem({space: -c*space}, indep_var=time)
        for line in ('dspace/dtime = -c*space', 'd space / d time = -c*space',
                     '  d space/d time=-c*space', 'd space / dtime == -c*space'):
            with self.subTest(line=line):
                self.assertEqual(written, ODESystem(equations=[line]))
        self.assertEqual(ODESystem({self.x: -self.k*self.x}),
                         ODESystem(equations=['d x / d t = -k*x']))

    def test_beside_a_line_in_t_a_ratio_of_parameters_is_a_constraint(self):
        # da and db are parameters of the system, and da/db = 3 relates them.  Nothing
        # about it is a derivative, whichever way it is spaced.
        da, db, x = sympy.symbols('da db x')
        for relation in ('da/db = 3', 'd a / d b = 3'):
            with self.subTest(relation=relation):
                system = ODESystem(equations=['dx/dt = da*x - db*x', relation])
                self.assertEqual(sympy.Symbol('t'), system.independent_variable)
                self.assertEqual({da, db}, set(system.parameters))
                self.assertEqual((x,), tuple(system.dependents))
                self.assertEqual(1, len(system.constraints))
                self.assertEqual({da, db}, set(system.constraints[0].free_symbols))

    def test_a_symbol_named_d_is_an_ordinary_symbol(self):
        d, k, n, x = sympy.symbols('d k n x')
        # As a parameter, in a rate and in a relation.
        system = ODESystem(equations=['dx/dt = d*k*x/(d + n)', 'd/k = 3'])
        self.assertEqual(ODESystem({x: d*k*x/(d + n)}).derivatives, system.derivatives)
        self.assertEqual({d, k, n}, set(system.parameters))
        self.assertEqual({d, k}, set(system.constraints[0].free_symbols))
        # As a dependent variable, and as the independent variable.
        self.assertEqual(ODESystem({d: -k*d}), ODESystem(equations=['dd/dt = -k*d']))
        self.assertEqual(ODESystem({x: -k*x}, indep_var=d),
                         ODESystem(equations=['dx/dd = -k*x']))

    def test_a_name_that_is_a_number_is_not_a_derivative(self):
        d1, d2 = sympy.symbols('d1 d2')
        system = ODESystem(equations=['dx/dt = d1*x - d2*x', 'd1/d2 = 3'])
        self.assertEqual({d1, d2}, set(system.parameters))
        self.assertEqual(1, len(system.constraints))

    def test_lines_in_two_variables_and_none_in_t_are_refused_by_name(self):
        with self.assertRaises(ValueError) as caught:
            ODESystem(equations=['dx/ds = -k*x', 'dy/du = k*x - y'])
        message = str(caught.exception)
        for part in ('dx/ds', 'dy/du', 's and u', 'indep_var'):
            self.assertIn(part, message)
        # And saying which settles it: what is left is then a relation, here a refused one.
        with self.assertRaises(ValueError) as caught:
            ODESystem(equations=['dx/ds = -k*x', 'dy/du = k*x - y'], indep_var='s')
        self.assertIn('derivative with respect to u', str(caught.exception))

    def test_a_refused_line_in_another_variable_says_what_it_looks_like(self):
        cases = (
            (dict(equations=['dx/dt = -k*x', 'dy/ds = -y']), 'dy/ds', 's', 't'),
            (dict(equations=['dx/dt = -k*x'], indep_var='s'), 'dx/dt', 't', 's'),
            (dict(equations=['dx/ds = -k*x', 'd y / d t = -y'], indep_var='s'),
             'd y / d t', 't', 's'),
        )
        for options, line, written_in, independent in cases:
            with self.subTest(line=line, independent_variable=independent):
                with self.assertRaises(ValueError) as caught:
                    ODESystem(**options)
                message = str(caught.exception)
                self.assertIn(line, message)
                self.assertIn('derivative with respect to {}'.format(written_in), message)
                self.assertIn('the independent variable is {}'.format(independent), message)

    def test_parse_de_reads_the_same_lines(self):
        from desr.ode_system import parse_de
        space, c = sympy.symbols('space c')
        self.assertEqual((space, -c*space),
                         parse_de('d space / d time = -c*space', indep_var='time'))
        self.assertEqual((self.x, -self.k*self.x), parse_de('dx/dt == -k*x'))
