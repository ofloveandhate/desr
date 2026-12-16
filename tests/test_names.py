'''
Names are kept as written, and a reduction's own names are indexed.

desr does not interpret a name: ``x1`` and ``x_1`` are two symbols.  What it owes the
writer is that every name survives a round trip through TeX, so ``to_tex`` writes each
name in a form ``from_tex`` reads back as that name, and two names never share a TeX
form.  The names a reduction generates carry their index as a subscript, ``kappa_1``,
``nu_1``, ``xi_1``, so that reduced equations typeset as a paper writes them.
'''
from unittest import TestCase

import sympy

from desr import ODESystem, ODETranslator
from desr.ode_translation import ReductionScheme
from desr.chemical_reaction_network import ChemicalReactionNetwork, ChemicalSpecies, Complex, Reaction
from desr.tex_tools import expr_to_tex

#: Names of every shape desr writes: digits as part of a name or after an underscore,
#: Greek letters, several subscripts, accents, primes, and names sympy would style or read
#: as its own (``xdot``, ``Alpha``, ``Lambda``, ``lambda``).
NAMES = ['x', 'x1', 'x_1', 'x12', 'kappa12', 'alpha', 'totalCdc25', 'Cdc25P',
         'CO2', 'H2O', 'k2a', 'k_25', 'k_m1', 'x1_a', 'k_0_1', 'k_max', 'x_alpha',
         'xdot', 'xhat', 'Alpha', 'Lambda', 'lambda', 'x_tilde', 'Cdk_tilde', 'V_25prime']

#: Hubert & Labahn's Example 6.4, in their notation.
HL_6_4 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

MICHAELIS_MENTEN = ['dx/dt = -k_1*x*y + k_2*y', 'dy/dt = k_1*x*y - k_2*y']


def read_back(system):
    return ODESystem.from_tex(system.to_tex())


class TestEveryNameReadsBack(TestCase):

    def test_a_system_in_each_name_reads_its_own_tex_back(self):
        k = sympy.Symbol('k')
        for name in NAMES:
            with self.subTest(name=name):
                x = sympy.Symbol(name)
                system = ODESystem({x: -k * x})
                back = read_back(system)
                self.assertEqual(set(back.symbols), set(system.symbols))
                self.assertEqual(back.derivative_dict, system.derivative_dict)

    def test_no_two_names_share_a_tex_form(self):
        written = {name: expr_to_tex(sympy.Symbol(name)) for name in NAMES}
        self.assertEqual(len(set(written.values())), len(NAMES), written)

    def test_a_subscript_is_sympys(self):
        '''A name with its underscore is typeset as sympy typesets it.'''
        for name in ['x_1', 'k_25', 'kappa_0', 'nu_12']:
            with self.subTest(name=name):
                self.assertEqual(sympy.latex(sympy.Symbol(name)),
                                 expr_to_tex(sympy.Symbol(name)))

    def test_digits_that_are_part_of_a_name_are_not_a_subscript(self):
        '''The oracle can fail: sympy alone typesets x1 and x_1 alike.'''
        self.assertEqual(sympy.latex(sympy.Symbol('x1')), sympy.latex(sympy.Symbol('x_1')))
        self.assertNotEqual(expr_to_tex(sympy.Symbol('x1')), expr_to_tex(sympy.Symbol('x_1')))

    def test_x1_and_x_1_are_two_symbols(self):
        x1, x_1, k = sympy.symbols('x1 x_1 k')
        system = ODESystem({x1: -k * x_1, x_1: k * x1})
        self.assertEqual(4, len(system.symbols))
        self.assertEqual(read_back(system).derivative_dict, system.derivative_dict)

    def test_a_networks_species_keep_their_names(self):
        species = [ChemicalSpecies('x1'), ChemicalSpecies('x_1')]
        complexes = [Complex({species[0]: 1}), Complex({species[1]: 1})]
        system = ChemicalReactionNetwork(species, complexes,
                                         [Reaction(*complexes)]).to_ode_system()
        self.assertEqual({sympy.Symbol('x1'), sympy.Symbol('x_1')}, set(system.dependents))


class TestDigitsAsSubscripts(TestCase):
    '''
    The opt-in pair: ``to_tex(digits_as_subscripts=True)`` typesets ``z1`` as sympy does,
    :math:`z_1`, and ``from_tex(subscripts_as_digits=True)`` reads that back as ``z1``.
    '''

    #: Names whose digits are part of them, and names they must not disturb.
    WRITTEN = ['dz1/dt = -k25*z1*z2 + alpha1*z2',
               'dz2/dt = k_m1*z1 - totalCdc25*z2 + c1_tilde*k1_2']

    def test_a_name_is_typeset_as_sympy_typesets_it(self):
        for name in ['z1', 'k25', 'alpha1', 'totalCdc25', 'x', 'k_m1']:
            with self.subTest(name=name):
                expected = sympy.latex(sympy.Symbol(name)).replace('_{m1}', '_{-1}')
                self.assertEqual(expected, expr_to_tex(sympy.Symbol(name),
                                                       digits_as_subscripts=True))

    def test_the_default_is_unchanged(self):
        self.assertEqual('\\mathrm{z1}', expr_to_tex(sympy.Symbol('z1')))

    def test_the_pair_reads_a_system_back(self):
        system = ODESystem(equations=self.WRITTEN)
        tex = system.to_tex(digits_as_subscripts=True)
        self.assertNotIn('mathrm', tex)
        self.assertEqual(system, ODESystem.from_tex(tex, subscripts_as_digits=True))

    def test_without_the_reading_option_the_subscripts_are_names(self):
        system = ODESystem(equations=self.WRITTEN)
        read = ODESystem.from_tex(system.to_tex(digits_as_subscripts=True))
        self.assertIn(sympy.Symbol('z_1'), read.symbols)
        self.assertNotIn(sympy.Symbol('z1'), read.symbols)

    def test_only_a_subscript_of_digits_joins_the_name(self):
        read = ODESystem.from_tex(r'\frac{dz_{1}}{dt} = -k_{-1} z_{1} + c_{a} \alpha_{2}',
                                  subscripts_as_digits=True)
        self.assertEqual({'t', 'z1', 'k_m1', 'c_a', 'alpha2'}, set(map(str, read.symbols)))

    def test_x1_and_x_1_together_are_refused_rather_than_merged(self):
        '''Both are typeset x_{1}, so the pair reads one symbol with two equations.'''
        system = ODESystem({'x1': '-k*x_1', 'x_1': 'k*x1'})
        tex = system.to_tex(digits_as_subscripts=True)
        with self.assertRaisesRegex(ValueError, 'x1 is given two equations'):
            ODESystem.from_tex(tex, subscripts_as_digits=True)


class TestGeneratedNames(TestCase):

    def test_the_parameter_scheme_indexes_its_names(self):
        reduced = ODETranslator(ODESystem(equations=MICHAELIS_MENTEN)).translate()
        self.assertEqual(['tau', 'nu_1', 'nu_2'], [str(s) for s in reduced.symbols])

    def test_the_general_scheme_indexes_its_names(self):
        # The invariant `t` is kept beside the clock `t`, so it takes the next `nu`.
        reduced = ODETranslator(ODESystem(equations=HL_6_4)).translate_general(
            normalise_parameters=False, rescale_clock=False)
        self.assertEqual({'t', 'xi_1', 'nu_1', 'nu_2'}, set(map(str, reduced.symbols)))

    def test_a_pattern_is_indexed_whatever_it_is(self):
        for pattern, first in (('theta', 'theta_1'), ('aux', 'aux_1'), ('c_', 'c_1')):
            with self.subTest(pattern=pattern):
                translator = ODETranslator(ODESystem(equations=MICHAELIS_MENTEN),
                                           naming_scheme={'dependents': pattern})
                self.assertIn(sympy.Symbol(first), translator.translate().symbols)

    def test_every_reduction_reads_its_own_tex_back(self):
        translator = ODETranslator(ODESystem(equations=MICHAELIS_MENTEN))
        hubert_labahn = ODETranslator(ODESystem(equations=HL_6_4))
        for label, reduce in (('translate', translator.translate),
                              ('translate_parameter', translator.translate_parameter),
                              ('translate_general', translator.translate_general),
                              ('translate_dep_var', hubert_labahn.translate_dep_var)):
            with self.subTest(label):
                reduced = reduce()
                back = read_back(reduced)
                self.assertEqual(set(back.symbols), set(reduced.symbols))
                self.assertEqual(back.derivative_dict, reduced.derivative_dict)

    def test_the_reduced_system_is_hubert_and_labahns(self):
        '''
        Example 6.4 (p. 502): with y = z_1 z_2 and x = z_1 the reduced system is
        dy/dt = y (1 + 1/t) and (1/x) dx/dt = 1 + y.  desr's auxiliary is xi_1 = 1/z_1, the
        paper's x inverted, so its equation is turned into one for x = 1/xi_1 to compare.
        desr's nu_1 is their y.
        '''
        reduced = ODETranslator(ODESystem(equations=HL_6_4)).translate_dep_var()
        t, z_1, z_2, xi_1, nu_1, x = sympy.symbols('t z_1 z_2 xi_1 nu_1 x')
        self.assertEqual({xi_1: 1 / z_1, nu_1: z_1 * z_2},
                         {s: reduced.named_symbols[s] for s in (xi_1, nu_1)})
        rates = reduced.derivative_dict
        self.assertEqual(0, sympy.simplify(rates[nu_1] - nu_1 * (1 + 1 / t)))
        # x = 1/xi_1, so dx/dt = -x**2 dxi_1/dt.
        dx_dt = -x ** 2 * rates[xi_1].subs(xi_1, 1 / x)
        self.assertEqual(0, sympy.simplify(dx_dt / x - (1 + nu_1)))


class TestAKeptNameMeetingAGeneratedOne(TestCase):
    '''
    A dimensionless parameter is kept under its own name.  Given a name a scheme generates
    for another column, the reduced system would have two symbols of that name, and every
    scheme refuses it by name (#113).  Each case reduces when the parameter is called ``h``
    instead, so the refusal is about the name alone.
    '''

    PREDATOR_PREY = ['dx/dt = a*x - a*{}*x - b*x*y', 'dy/dt = b*x*y - c*y']
    #: Hubert & Labahn 6.4 with a dimensionless rate; its symmetry leaves t alone.
    HL_6_4 = ['dz_1/dt = z_1*(1+z_1*z_2) - {}*z_1', 'dz_2/dt = z_2*(1/t - z_1*z_2)']

    CASES = {
        'parameter scheme, kappa_1': (PREDATOR_PREY, 'kappa_1', 'translate_parameter',
                                      ReductionScheme.PARAMETER),
        'general scheme, auxiliary mu_1': (PREDATOR_PREY, 'mu_1', 'translate_general',
                                           ReductionScheme.GENERAL),
        'dependent-variable scheme, auxiliary xi_1': (HL_6_4, 'xi_1', 'translate_dep_var',
                                                      ReductionScheme.DEP_VAR),
    }

    def test_each_scheme_refuses_it_by_name(self):
        for label, (equations, name, method, _) in self.CASES.items():
            with self.subTest(label):
                system = ODESystem(equations=[e.format(name) for e in equations])
                with self.assertRaisesRegex(
                        ValueError,
                        'would use the name {} for two of its symbols.*naming_scheme'.format(name)):
                    getattr(ODETranslator(system), method)()

    def test_each_reduces_with_another_name(self):
        '''With ``h``, the reduction succeeds and still generates the name for its column.'''
        for label, (equations, name, method, scheme) in self.CASES.items():
            with self.subTest(label):
                translator = ODETranslator(ODESystem(equations=[e.format('h') for e in equations]))
                self.assertIn(sympy.Symbol('h'), getattr(translator, method)().symbols)
                self.assertIn(sympy.Symbol(name), translator.column_names(scheme))


class TestAClockNamedLikeAnotherSymbol(TestCase):
    '''
    `independent` set to a name the reduced system already has: refused as every other
    name given twice is, pointing to the naming scheme, and not as a substitution the
    caller never asked for.
    '''

    HL_6_4 = ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)']
    HL_6_6 = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
              'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']

    def test_each_scheme_refuses_it_by_name(self):
        for label, equations, method in (('dependent-variable', self.HL_6_4, 'translate_dep_var'),
                                         ('general', self.HL_6_6, 'translate_general')):
            for name in ('xi_1', 'nu_1'):
                with self.subTest(scheme=label, name=name):
                    translator = ODETranslator(ODESystem(equations=equations),
                                               naming_scheme={'independent': name})
                    with self.assertRaisesRegex(
                            ValueError,
                            'would use the name {} for two of its symbols.*naming_scheme'
                            .format(name)):
                        getattr(translator, method)()


class TestANameThatIsNotAName(TestCase):
    '''
    A naming scheme gives names, and each has to read back as that one symbol.  The clock
    was once called `2*u`, spelt like an expression.
    '''

    SYSTEM = ['dx/dt = -k*x*t']

    def test_each_is_refused_when_the_translator_is_built(self):
        for scheme in ({'independent': '2*u'}, {'independent': 'a b'},
                       {'dependents': ['u', 'v+1']}, {'parameters': 'k*'},
                       {'auxiliaries': '1x'}, {'definitions': '+1'}):
            with self.subTest(scheme=scheme):
                with self.assertRaisesRegex(ValueError, 'not a name'):
                    ODETranslator(ODESystem(equations=self.SYSTEM), naming_scheme=scheme)

    def test_a_name_is_accepted(self):
        # The oracle can fail: these are names.
        for scheme in ({'independent': 'u'}, {'independent': sympy.Symbol('s')},
                       {'dependents': ['X']}, {'parameters': 'c_'}, {'definitions': '_bar'}):
            with self.subTest(scheme=scheme):
                ODETranslator(ODESystem(equations=self.SYSTEM), naming_scheme=scheme)


class TestTwoEquationsForOneSymbol(TestCase):
    '''One symbol given two equations is refused, however the system is given.'''

    def test_refused_in_every_form(self):
        cases = {
            'equations': lambda: ODESystem(equations=['dx/dt = -x', 'dx/dt = -2*x']),
            'tex': lambda: ODESystem(tex='\\frac{dx}{dt} = -x \\\\ \\frac{dx}{dt} = -2 x'),
            'dict': lambda: ODESystem({'x': '-x', sympy.Symbol('x'): '-2*x'}),
        }
        for label, build in cases.items():
            with self.subTest(label):
                with self.assertRaisesRegex(
                        ValueError, r'^x is given two equations, dx/dt = -x and dx/dt = -2\*x\.$'):
                    build()

    def test_one_equation_each_is_a_system(self):
        system = ODESystem(equations=['dx/dt = -x', 'dy/dt = -2*y'])
        self.assertEqual(2, len(system.dependents))
