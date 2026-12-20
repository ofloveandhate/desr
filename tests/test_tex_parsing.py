'''
Reading the LaTeX that papers are actually written in.

The constructs here were all taken from one place: the Tyson cell-cycle system as
once transcribed in a script under `examples/`, which needed sixty lines of
hand-rolled regex preprocessing before `from_tex` would look at it.  That preprocessing is
the specification, and this is it in test form.

Two rules decided in conversation, both chosen so that a wrong reading is loud rather than
silent:

  - A prime is a **name** by default (`V_{25}'` is one of two forms of an enzyme, not a
    derivative).  `primes='derivative'` opts into the other reading, where a prime is
    meaningful only on the left-hand side, and a double prime -- a second derivative --
    raises, because this library is first-order only.
  - A ``:=`` line is a definition.  A ``=`` line relating parameters the system has is a
    constraint, and one giving a symbol a number is a value; a ``=`` line that mentions a
    dependent variable or a new name is refused, pointing to ``:=``.
'''
import re
from unittest import TestCase

import sympy

from desr.ode_system import ODESystem
from desr.ode_translation import ODETranslator
from desr.tex_tools import TexParseError, expr_to_tex, tex_to_sympy, tex_to_sympy_one_line


class TestTextMode(TestCase):
    '''
    `\\textrm{...}`, `\\text{...}` and `\\mathrm{...}` hold a literal name.  Inside them a
    space is part of the name, which is what makes `[total Cdc25]` readable at all: a space
    means multiplication everywhere else in the tex.
    '''

    def test_textrm_is_stripped(self):
        self.assertEqual(tex_to_sympy_one_line(r'\textrm{Cyclin}'), sympy.Symbol('Cyclin'))

    def test_text_and_mathrm_too(self):
        for command in ('text', 'mathrm'):
            with self.subTest(command=command):
                self.assertEqual(tex_to_sympy_one_line(r'\%s{Cyclin}' % command),
                                 sympy.Symbol('Cyclin'))

    def test_concentration_brackets_inside_text_mode(self):
        self.assertEqual(tex_to_sympy_one_line(r'\textrm{[Cyclin]}'),
                         sympy.Symbol('Cyclin'))

    def test_a_space_inside_text_mode_is_part_of_the_name(self):
        self.assertEqual(tex_to_sympy_one_line(r'\textrm{[total Cdc25]}'),
                         sympy.Symbol('totalCdc25'))

    def test_text_mode_inside_a_subscript(self):
        self.assertEqual(tex_to_sympy_one_line(r'k_{\textrm{wee}}'),
                         sympy.Symbol('k_wee'))

    def test_adjacent_species_still_multiply(self):
        self.assertEqual(tex_to_sympy_one_line(r'\textrm{[Cyclin]} \textrm{[Cdk]}'),
                         sympy.Symbol('Cyclin') * sympy.Symbol('Cdk'))


class TestBrackets(TestCase):
    '''
    A bare `[...]` is usually a grouping paren and occasionally a concentration.  The
    contents say which, and when they genuinely do not, that is an error rather than a
    guess.
    '''

    def test_brackets_around_an_expression_are_a_group(self):
        x, y = sympy.symbols('x y')
        self.assertEqual(tex_to_sympy_one_line(r'k [x + y]'),
                         sympy.Symbol('k') * (x + y))

    def test_brackets_around_one_name_are_harmless(self):
        # Read either way, `[x]` is the same expression.
        self.assertEqual(tex_to_sympy_one_line(r'[x]'), sympy.Symbol('x'))

    def test_several_bare_names_in_brackets_is_ambiguous(self):
        # `AB` the species, or `A*B` the product?  Only `\textrm` can say.
        with self.assertRaises(TexParseError) as caught:
            tex_to_sympy_one_line(r'[A B]')
        self.assertIn('textrm', str(caught.exception))

    def test_bracket_contents_that_cannot_be_a_name(self):
        with self.assertRaises(TexParseError):
            tex_to_sympy_one_line(r'\textrm{[2x]}')


class TestDelimitersAndFractions(TestCase):
    ''' The noise that papers are full of. '''

    def test_left_and_right_are_stripped(self):
        x, y = sympy.symbols('x y')
        self.assertEqual(tex_to_sympy_one_line(r'k_a \left( x - y \right)'),
                         sympy.Symbol('k_a') * (x - y))

    def test_implicit_multiplication_before_a_parenthesis(self):
        x, y = sympy.symbols('x y')
        self.assertEqual(tex_to_sympy_one_line(r'k_3 (x - y)'),
                         sympy.Symbol('k_3') * (x - y))

    def test_a_fraction_still_works(self):
        x = sympy.Symbol('x')
        self.assertEqual(tex_to_sympy_one_line(r'\frac{k_a x}{K_a + x}'),
                         sympy.Symbol('k_a') * x / (sympy.Symbol('K_a') + x))

    def test_a_minus_in_a_subscript_still_becomes_m(self):
        # Long-standing convention: k_{-1} is the symbol k_m1.  Flattening `_{...}` naively
        # would give `k_-1`, which is not a name at all.
        self.assertEqual(tex_to_sympy_one_line(r'k_{-1} C'),
                         sympy.Symbol('k_m1') * sympy.Symbol('C'))

    def test_a_multi_character_subscript_is_flattened(self):
        self.assertEqual(tex_to_sympy_one_line(r'V_{25}'), sympy.Symbol('V_25'))


class TestLinesThatCollapse(TestCase):
    '''
    An equation whose two sides are already comparable is not an equation: sympy.Eq
    evaluates it to a boolean.  Such a line states nothing about any system, and returning
    the boolean loses it -- `from_tex` then asked the boolean for its `.lhs` and died with
    `'BooleanTrue' object has no attribute 'lhs'`.

    This is what `x(0) = 0` used to do, because the implicit-multiplication rule read it
    as `x*0 = 0`.  That line is now recognised as an initial condition before that rule
    runs, so it no longer reaches here; see `TestInitialConditionLines`.  The guard stays
    for the lines that really do collapse.
    '''

    DYNAMIC = '\n'.join([r'\frac{d}{dt}x &= k_1 - k_2 x \\',
                         r'\frac{d}{dt}y &= k_2 x - k_3 y'])

    def test_a_tautology_is_refused(self):
        with self.assertRaises(TexParseError) as caught:
            tex_to_sympy_one_line(r'k_1 &= k_1')
        self.assertIn('nothing about the system', str(caught.exception))

    def test_a_falsehood_says_so(self):
        with self.assertRaises(TexParseError) as caught:
            tex_to_sympy_one_line(r'0 &= 1')
        self.assertIn('no system satisfies it', str(caught.exception))

    def test_from_tex_reports_it_instead_of_an_attribute_error(self):
        with self.assertRaises(TexParseError):
            ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'k_1 &= k_1')

    def test_a_variable_applied_to_something_other_than_zero_still_multiplies(self):
        # The rule that a name against a parenthesis is multiplication is unchanged for
        # everything but the literal zero, so this collapses as it always did.
        with self.assertRaises(TexParseError):
            tex_to_sympy_one_line(r'x\left(0 + 0\right) &= 0')

    def test_a_real_equation_is_untouched(self):
        x = sympy.Symbol('x')
        self.assertEqual(tex_to_sympy_one_line(r'k_4 &= k_1 + x'),
                         sympy.Eq(sympy.Symbol('k_4'), sympy.Symbol('k_1') + x))

    def test_a_line_that_is_not_an_equation_is_untouched(self):
        self.assertEqual(tex_to_sympy_one_line(r'k_{-1} C'),
                         sympy.Symbol('k_m1') * sympy.Symbol('C'))


class TestDerivativeNotation(TestCase):
    ''' Both ways a paper writes a derivative. '''

    def test_the_named_form(self):
        t, x = sympy.symbols('t x')
        self.assertEqual(tex_to_sympy_one_line(r'\frac{dx}{dt}'), sympy.Derivative(x, t))

    def test_the_leibniz_form(self):
        # `\frac{d}{dt}x` is how most papers write it, and from_tex used to refuse it.
        t, x = sympy.symbols('t x')
        self.assertEqual(tex_to_sympy_one_line(r'\frac{d}{dt}x'), sympy.Derivative(x, t))

    def test_the_leibniz_form_with_a_text_mode_variable(self):
        t = sympy.Symbol('t')
        self.assertEqual(tex_to_sympy_one_line(r'\frac{d}{dt}\textrm{[Cyclin]}'),
                         sympy.Derivative(sympy.Symbol('Cyclin'), t))


class TestAFractionIsADerivativeOnlyAsAWholeLeftHandSide(TestCase):
    '''
    `\\frac{dx}{dt}` standing as the whole left-hand side of a line is the derivative of
    x.  Everywhere else a `\\frac` is a fraction: on a right-hand side `\\frac{da}{db}` is
    the ratio of the symbols da and db, and `\\frac{d k}{d + n}` is d*k over d + n.  A
    symbol named d, or one whose name begins with d, is an ordinary symbol.

    The systems are compared against the dict form, which is not parsed.
    '''

    def setUp(self):
        self.a, self.b, self.d, self.k, self.n, self.x = sympy.symbols('a b d k n x')
        self.da, self.db = sympy.symbols('da db')

    def test_a_right_hand_side_with_a_symbol_named_d(self):
        d, k, n, x = self.d, self.k, self.n, self.x
        system = ODESystem.from_tex(r'\frac{dx}{dt} = \frac{d k}{d + n}')
        self.assertEqual(ODESystem({x: d*k/(d + n)}), system)
        self.assertEqual({d, k, n}, set(system.parameters))
        self.assertEqual(system, ODESystem(equations=['dx/dt = d*k/(d + n)']))

    def test_on_the_right_it_is_a_ratio_wherever_it_stands(self):
        da, db, k, x = self.da, self.db, self.k, self.x
        expected = ODESystem({x: k*x*da/db})
        for rhs in (r'\frac{da}{db} k x', r'k \frac{da}{db} x', r'k x \frac{da}{db}'):
            with self.subTest(rhs=rhs):
                self.assertEqual(expected, ODESystem.from_tex(r'\frac{dx}{dt} = ' + rhs))

    def test_on_the_right_a_space_is_a_product_as_everywhere(self):
        # d*a over d*b, which is a/b whether the fraction comes first or last.
        a, b, x = self.a, self.b, self.x
        expected = ODESystem({x: a*x/b})
        for rhs in (r'\frac{d a}{d b} x', r'x \frac{d a}{d b}'):
            with self.subTest(rhs=rhs):
                self.assertEqual(expected, ODESystem.from_tex(r'\frac{dx}{dt} = ' + rhs))

    def test_nothing_on_a_right_hand_side_is_a_derivative(self):
        for rhs in (r'\frac{da}{db}', r'\frac{d a}{d b}', r'\frac{dy}{dt}',
                    r'\frac{d k}{d + n}'):
            with self.subTest(rhs=rhs):
                parsed = tex_to_sympy_one_line(r'\frac{dx}{dt} = ' + rhs)
                self.assertFalse(parsed.rhs.has(sympy.Derivative))
                self.assertIsInstance(parsed.lhs, sympy.Derivative)

    def test_the_whole_left_hand_side_is_a_derivative_however_it_is_written(self):
        k = self.k
        for lhs, of, in_ in ((r'\frac{dx}{dt}', 'x', 't'), (r'\frac{d x}{d t}', 'x', 't'),
                             (r'\frac{d}{dt} x', 'x', 't'), (r'\frac{dx_{1}}{d\tau}', 'x_1', 'tau'),
                             (r'\frac{d\delta}{dt}', 'delta', 't'),
                             (r'\frac{dd}{dt}', 'd', 't'), (r'\frac{dx}{dd}', 'x', 'd')):
            with self.subTest(lhs=lhs):
                variable, clock = sympy.Symbol(of), sympy.Symbol(in_)
                self.assertEqual(ODESystem({variable: -k*variable}, indep_var=clock),
                                 ODESystem.from_tex(lhs + ' = -k ' + of.replace('delta', r'\delta')))

    def test_tex_in_a_string_that_was_not_written_raw(self):
        # '\f' is a form feed there, and a form feed is white space: at the start of the
        # text it is stripped, and \frac arrives as `rac`.
        raw = r'\frac{dx}{dt} = -k \frac{x}{n} \\ \frac{dn}{dt} = -n'
        cooked = '\frac{dx}{dt} = -k \frac{x}{n} \\\\ \frac{dn}{dt} = -n'
        self.assertIn('\x0c', cooked)
        self.assertEqual(ODESystem.from_tex(raw), ODESystem.from_tex(cooked))
        self.assertEqual(2, len(ODESystem.from_tex(cooked).dependents))

    def test_a_ratio_of_symbols_whose_names_begin_with_d_is_not_a_derivative(self):
        # \delta over \delta_2 relates two parameters.  With the backslashes gone it
        # would look like d(elta)/d(elta_2).
        delta, delta_2, x = sympy.symbols('delta delta_2 x')
        system = ODESystem.from_tex(
            r'\frac{dx}{dt} = \delta x - \delta_2 x \\ \frac{\delta}{\delta_2} = 3')
        self.assertEqual({delta, delta_2}, set(system.parameters))
        self.assertEqual((x,), tuple(system.dependents))
        self.assertEqual(1, len(system.constraints))

    def test_a_left_hand_side_that_is_more_than_the_derivative_is_not_one(self):
        # The line is not `derivative = rate`, and nothing of it is dropped to make it so.
        with self.assertRaises(TexParseError):
            ODESystem.from_tex(r'\frac{dx}{dt} + y = -k x')
        parsed = tex_to_sympy_one_line(r'\frac{dx}{dt} + y = -k x')
        self.assertIn(sympy.Symbol('y'), parsed.lhs.free_symbols)

    def test_a_rate_in_dy_and_dt_where_y_and_t_are_the_systems_own_is_refused(self):
        # On a right-hand side \frac{dy}{dt} is the ratio of the symbols dy and dt.  When
        # y is a dependent variable of this system and t its independent variable, that
        # ratio is what the derivative of y looks like, and a rate cannot contain one.
        refused = (
            dict(tex=r'\frac{dx}{dt} = -k \frac{dy}{dt} \\ \frac{dy}{dt} = -y'),
            dict(tex=r'\frac{dy}{dt} = -y \\ \frac{dx}{dt} = -k x \frac{dy}{dt}'),
            dict(tex=r'\frac{dx}{ds} = -k \frac{dy}{ds} \\ \frac{dy}{ds} = -y'),
            dict(equations=['dx/dt = -k*dy/dt', 'dy/dt = -y']),
            dict(equations=['dx/dt = -k*dt*dy', 'dy/dt = -y']),
            dict(derivative_dict={'x': '-k*dy/dt', 'y': '-y'}),
            dict(derivative_dict={'x': '-k*dx/dt'}),
        )
        for options in refused:
            with self.subTest(**options):
                with self.assertRaises(ValueError) as caught:
                    ODESystem(**options)
                message = str(caught.exception)
                self.assertIn('derivative of', message)
                self.assertIn('first order', message)

    def test_the_same_symbols_are_ordinary_when_they_are_not_the_systems_own(self):
        dy, dt, ds, k, x, y = sympy.symbols('dy dt ds k x y')
        t, s = sympy.symbols('t s')
        accepted = (
            # y is not a variable of the system.
            (dict(tex=r'\frac{dx}{dt} = -k x \frac{dy}{dt}'), {x: -k*x*dy/dt}, t),
            # dt alone, a time step, and dy alone.
            (dict(tex=r'\frac{dx}{dt} = -k x dt \\ \frac{dy}{dt} = -y dy'),
             {x: -k*x*dt, y: -y*dy}, t),
            # dy and dt in a system whose independent variable is s.
            (dict(tex=r'\frac{dx}{ds} = -k \frac{dy}{dt} \\ \frac{dy}{ds} = -y'),
             {x: -k*dy/dt, y: -y}, s),
            # dy and ds apart, in different rates, in a system in s.
            (dict(equations=['dx/ds = -k*dy', 'dy/ds = -y*ds']), {x: -k*dy, y: -y*ds}, s),
        )
        for options, rates, clock in accepted:
            with self.subTest(**options):
                self.assertEqual(ODESystem(rates, indep_var=clock), ODESystem(**options))

    def test_a_rate_that_is_a_derivative_is_refused(self):
        # However it is given: a system is first order and explicit, so each rate is an
        # expression in the symbols.
        x, y, t = sympy.symbols('x y t')
        with self.assertRaises(ValueError) as caught:
            ODESystem({x: -x*sympy.Derivative(y, t), y: -y})
        self.assertIn('derivative', str(caught.exception))
        self.assertIn('dx/dt', str(caught.exception))


class TestTheOtherFractionCommands(TestCase):
    '''
    `\\dfrac`, `\\tfrac` and `\\cfrac` set the same fraction as `\\frac`, at another size.
    Each line here is compared with the same line written with `\\frac`.
    '''

    COMMANDS = ('dfrac', 'tfrac', 'cfrac')

    def assert_reads_as_frac(self, template):
        expected = ODESystem.from_tex(template.replace('FRAC', r'\frac'))
        for command in self.COMMANDS:
            with self.subTest(command=command, tex=template):
                self.assertEqual(expected,
                                 ODESystem.from_tex(template.replace('FRAC', '\\' + command)))

    def test_on_a_right_hand_side(self):
        a, b, x = sympy.symbols('a b x')
        self.assertEqual(ODESystem({x: a*x/b}),
                         ODESystem.from_tex(r'\frac{dx}{dt} = \frac{a x}{b}'))
        self.assert_reads_as_frac(r'\frac{dx}{dt} = FRAC{a x}{b}')
        self.assert_reads_as_frac(r'\frac{dx}{dt} = -k x FRAC{a}{b + x}')
        self.assert_reads_as_frac(r'\frac{dx}{dt} = FRAC{a}{b} FRAC{x}{c}')

    def test_no_symbol_is_made_of_the_commands_first_letter(self):
        a, b = sympy.symbols('a b')
        for command in self.COMMANDS:
            with self.subTest(command=command):
                system = ODESystem.from_tex(r'\frac{dx}{dt} = \%s{a x}{b}' % command)
                self.assertEqual({a, b}, set(system.parameters))

    def test_as_the_derivative_on_a_left_hand_side(self):
        self.assert_reads_as_frac(r'FRAC{dx}{dt} = -k x')
        self.assert_reads_as_frac(r'FRAC{d}{dt} x = -k x')
        self.assert_reads_as_frac(r'FRAC{dx}{ds} = -k FRAC{x}{s}')

    def test_a_command_that_only_ends_in_frac_is_not_frac(self):
        # \tfract is not \tfrac followed by `t`; it is a command desr does not know (#108).
        with self.assertRaisesRegex(TexParseError, r'\\tfract is not a command desr reads'):
            tex_to_sympy_one_line(r'a \tfract')


class TestPrimes(TestCase):
    ''' A prime is a name unless asked otherwise, and never a second derivative. '''

    def test_a_prime_is_part_of_the_name_by_default(self):
        self.assertEqual(tex_to_sympy_one_line(r"V_{25}'"), sympy.Symbol('V_25prime'))

    def test_a_double_prime_is_part_of_the_name_by_default(self):
        self.assertEqual(tex_to_sympy_one_line(r"V_{2}''"),
                         sympy.Symbol('V_2primeprime'))

    def test_a_prime_on_the_left_can_mean_a_derivative(self):
        t, x = sympy.symbols('t x')
        parsed = tex_to_sympy_one_line(r"x' = -k x", primes='derivative')
        self.assertEqual(parsed.lhs, sympy.Derivative(x, t))

    def test_a_second_derivative_is_refused(self):
        # This library is first-order only, so a double prime read as a derivative is a
        # violation of its assumptions and is caught at parse time.
        with self.assertRaises(TexParseError) as caught:
            tex_to_sympy_one_line(r"x'' = -k x", primes='derivative')
        self.assertIn('second', str(caught.exception).lower())

    def test_a_prime_on_the_right_is_refused(self):
        # Under primes='derivative' there is no way to represent it, so say so eagerly
        # rather than read it as something it is not.
        with self.assertRaises(TexParseError):
            tex_to_sympy_one_line(r"x = y'", primes='derivative')

    def test_an_unknown_primes_option_is_refused(self):
        with self.assertRaises(ValueError):
            tex_to_sympy_one_line(r'x', primes='whatever')


class TestLineClassification(TestCase):
    '''
    A line is one of three things: an equation of the system, a constraint among
    parameters, or a definition of something in terms of dependent variables.
    '''

    DYNAMIC = '\n'.join([r'\frac{d}{dt}x &= k_1 - k_2 x \\',
                         r'\frac{d}{dt}y &= k_2 x - k_3 y'])

    def test_derivative_lines_become_the_system(self):
        system = ODESystem.from_tex(self.DYNAMIC)
        self.assertEqual(set(map(str, system.dependents)), {'x', 'y'})
        self.assertEqual(set(map(str, system.parameters)), {'k_1', 'k_2', 'k_3'})

    def test_a_relation_among_parameters_the_system_has_is_a_constraint(self):
        tex = self.DYNAMIC + '\\\\\n' + r'k_3 &= k_1 + k_2'
        system = ODESystem.from_tex(tex)
        self.assertEqual(len(system.constraints), 1)

    def test_a_new_name_written_with_equals_is_refused_and_pointed_to_coloneq(self):
        tex = self.DYNAMIC + '\\\\\n' + r'k_4 &= k_1 + k_2'
        with self.assertRaises(TexParseError) as caught:
            ODESystem.from_tex(tex)
        self.assertIn(':=', str(caught.exception))

    def test_a_new_name_written_with_coloneq_is_a_defined_parameter(self):
        for definition in (r'k_4 &:= k_1 + k_2', r'k_4 &\coloneqq k_1 + k_2'):
            with self.subTest(definition=definition):
                system = ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + definition)
                self.assertIn(sympy.Symbol('k_4'), system.parameters)
                self.assertEqual(system.constraints, [])

    def test_a_relation_with_a_dependent_written_with_equals_is_refused(self):
        tex = self.DYNAMIC + '\\\\\n' + r'z &= k_1 - x'
        with self.assertRaises(TexParseError) as caught:
            ODESystem.from_tex(tex)
        message = str(caught.exception)
        self.assertIn('z', message)
        self.assertIn(':=', message)

    def test_a_definition_with_a_dependent_is_an_abbreviation(self):
        tex = self.DYNAMIC + '\\\\\n' + r'z &:= k_1 - x'
        system = ODESystem.from_tex(tex)
        self.assertNotIn(sympy.Symbol('z'), system.symbols)
        self.assertEqual(system.abbreviations, (sympy.Symbol('z'),))

    CHAINED = [r'\frac{d}{dt}x &= k_1 - k_2 w \\',
               r'\frac{d}{dt}y &= k_2 x - k_3 y \\']

    def test_a_definition_referring_to_another_is_written_out_through_it(self):
        # w := z + y and z := k_1 - x mean w = k_1 - x + y, in whichever order they are
        # written: without a cycle the answer does not depend on the order.
        x, k_1, k_2, y = sympy.symbols('x k_1 k_2 y')
        expected = k_1 - k_2 * (k_1 - x + y)
        for definitions in ([r'w &:= z + y \\', r'z &:= k_1 - x'],
                            [r'z &:= k_1 - x \\', r'w &:= z + y']):
            with self.subTest(order=definitions):
                system = ODESystem.from_tex('\n'.join(self.CHAINED + definitions))
                self.assertEqual(
                    sympy.expand(system.expanded().derivative_dict[x] - expected), 0)
                self.assertFalse({sympy.Symbol('w'), sympy.Symbol('z')}
                                 & set(system.symbols))

    def test_definitions_in_a_cycle_are_refused_by_name(self):
        tex = '\n'.join(self.CHAINED + [r'w &:= z + y \\', r'z &:= w - x'])
        with self.assertRaises(TexParseError) as caught:
            ODESystem.from_tex(tex)
        message = str(caught.exception)
        self.assertIn('cycle', message)
        self.assertIn('w', message)
        self.assertIn('z', message)

    def test_a_definition_through_an_abbreviation_is_an_abbreviation(self):
        # K := k y moves, so L := K c moves too, and neither is left behind as a parameter.
        tex = '\n'.join([r'\frac{d}{dt}x &= -L x \\',
                         r'\frac{d}{dt}y &= x - y \\',
                         r'K &:= k y \\',
                         r'L &:= K c'])
        system = ODESystem.from_tex(tex)
        x, y, k, c = sympy.symbols('x y k c')
        self.assertEqual(system.constraints, [])
        self.assertEqual(set(system.abbreviations), {sympy.Symbol('K'), sympy.Symbol('L')})
        self.assertEqual(sympy.expand(system.expanded().derivative_dict[x] + k * y * c * x), 0)

    def test_an_abbreviation_given_a_value_is_refused(self):
        tex = '\n'.join([r'\frac{d}{dt}x &= -K x \\',
                         r'\frac{d}{dt}y &= x - y \\',
                         r'K &:= k y \\',
                         r'K &= 3'])
        with self.assertRaises(TexParseError) as caught:
            ODESystem.from_tex(tex)
        self.assertIn('K', str(caught.exception))


class TestTheTysonCellCycleSystem(TestCase):
    '''
    The system that motivated all of this: the cell-cycle control network of Sible &
    Tyson, Methods 41 (2007) 238-247, transcribed from their Figure 2.  Seven derivative
    lines and four definitions, every one of which involves a dependent variable.
    '''

    DERIVATIVE_LINES = r'''\frac{d}{dt}\textrm{[Cyclin]} &= k_1 - k_2 \textrm{[Cyclin]} - k_3 \textrm{[Cyclin]} \textrm{[Cdk]} \\
\frac{d}{dt}\textrm{[MPF]} &= k_3 \textrm{[Cyclin]} \textrm{[Cdk]} - k_2 \textrm{[MPF]} - k_{\textrm{wee}} \textrm{[MPF]} + k_{25} \textrm{[preMPF]} \\
\frac{d}{dt}\textrm{[preMPF]} &= -k_2 \textrm{[preMPF]} + k_{\textrm{wee}} \textrm{[MPF]} - k_{25} \textrm{[preMPF]} \\
\frac{d}{dt}\textrm{[Cdc25P]} &= \frac{k_a \textrm{[MPF]}\left( \textrm{[total Cdc25]} - \textrm{[Cdc25P]} \right)}{K_a + \textrm{[total Cdc25]} - \textrm{[Cdc25P]}} - \frac{k_b \textrm{[PPase]} \textrm{[Cdc25P]}}{K_b + \textrm{[Cdc25P]}} \\
\frac{d}{dt}\textrm{[Wee1P]} &= \frac{k_e \textrm{[MPF]}\left( \textrm{[total Wee1]} - \textrm{[Wee1P]} \right)}{K_e + \textrm{[total Wee1]} - \textrm{[Wee1P]}} - \frac{k_f \textrm{[PPase]} \textrm{[Wee1P]}}{K_f + \textrm{[Wee1P]}} \\
\frac{d}{dt}\textrm{[IEP]} &= \frac{k_g \textrm{[MPF]}\left( \textrm{[total IE]} - \textrm{[IEP]} \right)}{K_g + \textrm{[total IE]} - \textrm{[IEP]}} - \frac{k_h \textrm{[PPase]} \textrm{[IEP]}}{K_h + \textrm{[IEP]}} \\
\frac{d}{dt}\textrm{[APC]} &= \frac{k_c \textrm{[IEP]}\left( \textrm{[total APC]} - \textrm{[APC]} \right)}{K_c + \textrm{[total APC]} - \textrm{[APC]}} - \frac{k_d \textrm{[PPase]} \textrm{[APC]}}{K_d + \textrm{[APC]}}'''

    DEFINITION_LINES = r'''\textrm{[Cdk]} &:= \textrm{[total Cdk]} - \textrm{[MPF]} - \textrm{[preMPF]} \\
k_{25} &:= V_{25}' \left( \textrm{[total Cdc25]} - \textrm{[Cdc25P]} \right) + V_{25}'' \textrm{[Cdc25P]} \\
k_{\textrm{wee}} &:= V_{\textrm{wee}}' \textrm{[Wee1P]} + V_{\textrm{wee}}'' \left( \textrm{[total Wee1]} - \textrm{[Wee1P]} \right) \\
k_2 &:= V_2' \left( \textrm{[total APC]} - \textrm{[APC]} \right) + V_2'' \textrm{[APC]}'''

    TEX = DERIVATIVE_LINES + ' \\\\\n' + DEFINITION_LINES

    SPECIES = ('Cyclin', 'MPF', 'preMPF', 'Cdc25P', 'Wee1P', 'IEP', 'APC')

    def test_the_dynamic_lines_parse(self):
        system = ODESystem.from_tex(self.DERIVATIVE_LINES)
        self.assertEqual(set(map(str, system.dependents)), set(self.SPECIES))

    def test_a_fraction_inside_a_fraction_survives(self):
        # The Cdc25P line is a difference of two quotients, each with a `\left(...\right)`
        # and text-mode names inside.  Normalising the commands away first is what leaves
        # the \frac with no nested braces for the fraction regex to trip over.
        system = ODESystem.from_tex(self.DERIVATIVE_LINES)
        rate = system.derivative_dict[sympy.Symbol('Cdc25P')]
        for expected in ('k_a', 'K_a', 'k_b', 'K_b', 'PPase', 'totalCdc25'):
            with self.subTest(name=expected):
                self.assertIn(sympy.Symbol(expected), rate.free_symbols)

    def test_the_species_names_come_through_intact(self):
        system = ODESystem.from_tex(self.DERIVATIVE_LINES)
        names = set(map(str, system.symbols))
        for expected in self.SPECIES + ('Cdk', 'k_wee', 'k_25', 'totalCdc25'):
            with self.subTest(name=expected):
                self.assertIn(expected, names)

    def test_every_definition_is_an_abbreviation(self):
        # All four mention a dependent variable, so each names something that moves.
        system = ODESystem.from_tex(self.TEX)
        self.assertEqual(set(map(str, system.abbreviations)),
                         {'Cdk', 'k_25', 'k_wee', 'k_2'})

    def test_written_with_equals_they_are_refused_and_pointed_to_coloneq(self):
        with self.assertRaises(TexParseError) as caught:
            ODESystem.from_tex(self.TEX.replace('&:=', '&='))
        self.assertIn(':=', str(caught.exception))

    def test_the_whole_thing_as_written(self):
        system = ODESystem.from_tex(self.TEX)
        abbreviations = {sympy.Symbol(n) for n in ('Cdk', 'k_25', 'k_wee', 'k_2')}
        self.assertFalse(abbreviations & set(system.symbols))
        # The equations keep the paper's names.
        self.assertTrue(system.derivative_dict[sympy.Symbol('Cyclin')].has(sympy.Symbol('Cdk')))
        self.assertEqual(set(map(str, system.dependents)), set(self.SPECIES))
        # The primes are names here, so both forms of each enzyme survive as parameters.
        for expected in ('V_25prime', 'V_25primeprime', 'V_weeprime', 'V_2primeprime'):
            with self.subTest(name=expected):
                self.assertIn(sympy.Symbol(expected), system.parameters)

    def test_it_reduces(self):
        from desr import ODETranslator
        system = ODESystem.from_tex(self.TEX)
        translator = ODETranslator(system)
        self.assertTrue(translator.translate().symbols)

    def test_which_species_drives_which_as_in_their_figure_2(self):
        # Equations 4 to 7.  MPF drives the forward rate of Cdc25P, Wee1P and IEP, and
        # IEP drives APC's.  The transcription once had MPF in equation 7 as well, which
        # left IEP in no equation but its own.
        system = ODESystem.from_tex(self.DERIVATIVE_LINES)
        MPF, IEP = sympy.symbols('MPF IEP')
        rates = {str(symbol): rate for symbol, rate in system.derivative_dict.items()}
        for driven in ('Cdc25P', 'Wee1P', 'IEP'):
            with self.subTest(species=driven):
                self.assertTrue(rates[driven].has(MPF))
        self.assertTrue(rates['APC'].has(IEP))
        self.assertFalse(rates['APC'].has(MPF))
        # Every species appears in some equation other than its own.
        for name in self.SPECIES:
            with self.subTest(species=name):
                self.assertTrue(any(rate.has(sympy.Symbol(name))
                                    for other, rate in ODESystem.from_tex(
                                        self.TEX).expanded().derivative_dict.items()
                                    if str(other) not in (name, 't')))

    # What docs/source/examples/cell_cycle.rst says about this model.

    # The page's variable order.  The reduction uses as units the parameters at the front:
    # the five totals, then V_2'' and k_h.
    USED_AS_UNITS = ('totalWee1', 'totalCdk', 'totalAPC', 'totalIE', 'totalCdc25',
                     'V_2primeprime', 'k_h')
    REMAINING_PARAMETERS = ('PPase',
                            'K_a', 'K_b', 'K_c', 'K_d', 'K_e', 'K_f', 'K_g', 'K_h',
                            'k_1', 'k_3',
                            'k_a', 'k_b', 'k_c', 'k_d', 'k_e', 'k_f', 'k_g',
                            'V_25prime', 'V_25primeprime',
                            'V_weeprime', 'V_weeprimeprime', 'V_2prime')
    TOTAL_OF = {'Cyclin': 'totalCdk', 'MPF': 'totalCdk', 'preMPF': 'totalCdk',
                'Cdc25P': 'totalCdc25', 'Wee1P': 'totalWee1', 'IEP': 'totalIE',
                'APC': 'totalAPC'}

    def reduction(self):
        from desr import ODETranslator
        system = ODESystem.from_tex(self.TEX)
        system.reorder_symbols(
            self.USED_AS_UNITS + self.REMAINING_PARAMETERS + ('t',) + self.SPECIES)
        translator = ODETranslator(system)
        return system, translator, translator.translate()

    def test_the_order_names_every_variable_once(self):
        system = ODESystem.from_tex(self.TEX)
        order = self.USED_AS_UNITS + self.REMAINING_PARAMETERS + ('t',) + self.SPECIES
        self.assertEqual(len(order), len(set(order)))
        self.assertEqual(set(order), set(map(str, system.symbols)))

    def test_seven_symmetries_remove_seven_of_thirty_parameters(self):
        system, translator, reduced = self.reduction()
        self.assertEqual(30, len(system.parameters))
        self.assertEqual(7, translator.num_scaling_symmetries)
        self.assertEqual(23, len(reduced.parameters))
        self.assertEqual(7, len(reduced.dependents))

    def test_every_reduced_equation_is_true(self):
        from oracles import false_equations
        system, _, reduced = self.reduction()
        self.assertEqual([], false_equations(system, reduced))

    def test_the_species_have_five_units_of_concentration(self):
        system, _, _ = self.reduction()
        dimensions = system.dimensions_of()
        units = {str(species): dimensions[species] for species in system.dependents}
        self.assertEqual(5, len(set(units.values())))
        self.assertEqual(units['Cyclin'], units['MPF'])
        self.assertEqual(units['MPF'], units['preMPF'])
        four = {units[name] for name in ('Cdc25P', 'Wee1P', 'IEP', 'APC')}
        self.assertEqual(4, len(four))
        self.assertNotIn(units['MPF'], four)

    def test_the_phosphatase_appears_only_times_one_of_four_rate_constants(self):
        # So scaling it up and those four down by the same factor is a symmetry:
        # substitute, and every equation is unchanged.
        system, translator, _ = self.reduction()
        PPase = sympy.Symbol('PPase')
        partners = sympy.symbols('k_b k_d k_f k_h')
        scale = sympy.Symbol('lambda_', positive=True)
        moved = {PPase: scale * PPase}
        moved.update({k: k / scale for k in partners})
        touched = 0
        for rate in system.derivatives:
            if rate is None:
                continue
            self.assertEqual(0, sympy.simplify(rate.subs(moved, simultaneous=True) - rate))
            touched += rate.has(PPase)
        self.assertEqual(4, touched)
        # And it is among the symmetries the library finds: this direction is in the
        # row space of the scaling matrix.
        direction = sympy.Matrix([[1 if s == PPase else -1 if s in partners else 0
                                   for s in system.symbols]])
        A = translator.scaling_matrix
        self.assertEqual(A.rank(), sympy.Matrix.vstack(A, direction).rank())

    def test_the_seven_parameters_at_the_front_are_the_ones_set_to_one(self):
        system, translator, _ = self.reduction()
        substitutions = translator.substitutions()
        set_to_one = {str(symbol) for symbol, image in substitutions.items() if image == 1}
        self.assertEqual(set(self.USED_AS_UNITS), set_to_one)

    def test_each_species_is_measured_in_its_total(self):
        _, _, reduced = self.reduction()
        images = set(reduced.named_symbols[symbol] for symbol in reduced.dependents)
        expected = {sympy.Symbol(species) / sympy.Symbol(total)
                    for species, total in self.TOTAL_OF.items()}
        self.assertEqual(expected, images)

    def test_time_is_measured_against_the_degradation_of_cyclin_by_all_the_apc(self):
        _, _, reduced = self.reduction()
        t, V, total = sympy.symbols('t V_2primeprime totalAPC')
        self.assertEqual(V * total * t, reduced.named_symbols[reduced.independent_variable])

    def test_the_michaelis_constants_become_fractions_of_the_totals(self):
        _, _, reduced = self.reduction()
        images = set(reduced.named_symbols.values())
        for constants, total in (('ab', 'totalCdc25'), ('cd', 'totalAPC'),
                                 ('ef', 'totalWee1'), ('gh', 'totalIE')):
            for letter in constants:
                with self.subTest(constant='K_' + letter):
                    self.assertIn(sympy.Symbol('K_' + letter) / sympy.Symbol(total), images)

    def test_the_reduced_cyclin_equation_is_the_original_in_fractions(self):
        # Synthesis, less degradation at a rate between V_2'/V_2'' and 1 according to the
        # fraction of APC that is active, less binding to the Cdk that is free.
        _, _, reduced = self.reduction()
        denotes = {image: symbol for symbol, image in reduced.named_symbols.items()}

        def reduced_symbol(text):
            return denotes[sympy.sympify(text)]

        cyclin, mpf, pre, apc = (reduced_symbol(species + '/' + self.TOTAL_OF[species])
                                 for species in ('Cyclin', 'MPF', 'preMPF', 'APC'))
        synthesis = reduced_symbol('k_1/(V_2primeprime*totalAPC*totalCdk)')
        binding = reduced_symbol('k_3*totalCdk/(V_2primeprime*totalAPC)')
        ratio = reduced_symbol('V_2prime/V_2primeprime')
        expected = (synthesis - (ratio * (1 - apc) + apc) * cyclin
                    - binding * cyclin * (1 - mpf - pre))
        self.assertEqual(0, sympy.expand(reduced.expanded().derivative_dict[cyclin] - expected))

    def test_the_reduced_equations_are_written_with_the_abbreviations(self):
        # As the paper writes them: the reduced Cyclin equation uses Cdk_tilde and
        # k_2_tilde, which stand for the free Cdk and the degradation rate in the
        # reduction's units.
        _, _, reduced = self.reduction()
        denotes = {image: symbol for symbol, image in reduced.named_symbols.items()}
        cyclin = denotes[sympy.sympify('Cyclin/totalCdk')]
        rate = reduced.derivative_dict[cyclin]
        for name in ('Cdk_tilde', 'k_2_tilde'):
            with self.subTest(name=name):
                self.assertTrue(rate.has(sympy.Symbol(name)))
        self.assertEqual(set(map(str, reduced.abbreviations)),
                         {'Cdk_tilde', 'k_25_tilde', 'k_wee_tilde', 'k_2_tilde'})

    def test_the_default_order_removes_as_many_parameters_with_other_units(self):
        from desr import ODETranslator
        from oracles import false_equations
        _, translator, _ = self.reduction()
        default = ODESystem.from_tex(self.TEX)
        other = ODETranslator(default)
        reduced = other.translate()
        self.assertEqual(7, other.num_scaling_symmetries)
        self.assertEqual(23, len(reduced.parameters))
        self.assertEqual([], false_equations(default, reduced))
        self.assertNotEqual(set(other.auxiliary_monomials()),
                            set(translator.auxiliary_monomials()))
        # The four species with a unit of their own are measured in Michaelis constants.
        images = set(map(str, reduced.named_symbols.values()))
        for expected in ('APC/K_c', 'Cdc25P/K_a', 'IEP/K_g', 'Wee1P/K_e'):
            with self.subTest(monomial=expected):
                self.assertIn(expected, images)


class TestMultiLine(TestCase):
    ''' tex_to_sympy over a whole block. '''

    def test_lines_separated_by_double_backslash_only(self):
        # A paper's tex is one long string broken by `\\`, not necessarily by newlines.
        parsed = tex_to_sympy(r'\frac{d}{dt}x &= -k x \\ \frac{d}{dt}y &= k x')
        self.assertEqual(len(parsed), 2)
        for equation in parsed:
            self.assertIsInstance(equation.lhs, sympy.Derivative)


class TestInitialConditionLines(TestCase):
    '''
    `C(0) = C_0` is how a paper writes an initial condition, and how `to_tex` has always
    written one.  It has to be recognised before implicit multiplication runs, which would
    read `C(0)` as `C*0`.  It comes back as an applied undefined function, the way a
    derivative line comes back as a sympy.Derivative, so the caller classifies the line by
    what it is.
    '''

    DYNAMIC = '\n'.join([r'\frac{d}{dt}x &= k_1 - k_2 x \\',
                         r'\frac{d}{dt}y &= k_2 x - k_3 y'])

    def test_a_variable_at_zero_parses_as_a_function_at_zero(self):
        parsed = tex_to_sympy_one_line(r'x\left(0\right) &= x_0')
        self.assertEqual(parsed, sympy.Eq(sympy.Function('x')(0), sympy.Symbol('x_0')))

    def test_the_bare_parenthesis_form_works_too(self):
        self.assertEqual(tex_to_sympy_one_line(r'x(0) = x_0'),
                         sympy.Eq(sympy.Function('x')(0), sympy.Symbol('x_0')))

    def test_a_zero_initial_condition_parses(self):
        self.assertEqual(tex_to_sympy_one_line(r'x\left(0\right) &= 0'),
                         sympy.Eq(sympy.Function('x')(0), sympy.Integer(0)))

    def test_the_number_may_come_first(self):
        # A paper may write `x_0 = x(0)`.
        self.assertEqual(tex_to_sympy_one_line(r'x_0 = x\left(0\right)'),
                         sympy.Eq(sympy.Function('x')(0), sympy.Symbol('x_0')))

    def test_both_sides_at_zero_is_refused(self):
        with self.assertRaises(TexParseError) as caught:
            tex_to_sympy_one_line(r'x\left(0\right) = y\left(0\right)')
        self.assertIn('both sides', str(caught.exception))

    def test_a_product_with_a_parenthesis_is_still_a_product(self):
        x, y = sympy.symbols('x y')
        self.assertEqual(tex_to_sympy_one_line(r'k_3 (x - y)'),
                         sympy.Symbol('k_3') * (x - y))

    def test_a_variable_at_t_is_not_an_initial_condition(self):
        # Only the literal zero, so nothing else changes meaning.
        parsed = tex_to_sympy_one_line(r'k_4 = x(t)')
        self.assertEqual(parsed, sympy.Eq(sympy.Symbol('k_4'),
                                          sympy.Symbol('x') * sympy.Symbol('t')))

    def test_a_text_mode_species_name_works(self):
        parsed = tex_to_sympy_one_line(r'\textrm{[ES]}\left(0\right) &= 0')
        self.assertEqual(parsed, sympy.Eq(sympy.Function('ES')(0), sympy.Integer(0)))

    def test_from_tex_records_it_as_an_initial_condition(self):
        system = ODESystem.from_tex(
            self.DYNAMIC + '\\\\\n' + r'x\left(0\right) &= x_0')
        self.assertEqual(system.initial_conditions,
                         {sympy.Symbol('x'): sympy.Symbol('x_0')})

    def test_from_tex_takes_a_zero(self):
        system = ODESystem.from_tex(
            self.DYNAMIC + '\\\\\n' + r'x\left(0\right) &= 0')
        self.assertEqual(system.initial_conditions,
                         {sympy.Symbol('x'): sympy.Symbol('x_0')})
        self.assertEqual(system.parameter_values[sympy.Symbol('x_0')], sympy.Integer(0))

    def test_an_initial_condition_for_something_that_is_not_dependent_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'k_1\left(0\right) &= 1')
        self.assertIn('not a dependent variable', str(caught.exception))


class TestParameterValueLines(TestCase):
    '''
    A symbol given a number is a value, which is what a paper means by `k_1 = 2`.  A
    constraint cannot hold one anyway: `add_constraint` refuses a side that is zero, so
    `C_0 = 0` had nowhere to go at all.
    '''

    DYNAMIC = '\n'.join([r'\frac{d}{dt}x &= k_1 - k_2 x \\',
                         r'\frac{d}{dt}y &= k_2 x - k_3 y'])

    def test_a_number_is_a_value_not_a_constraint(self):
        system = ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'k_1 &= 2')
        self.assertEqual(system.parameter_values[sympy.Symbol('k_1')], sympy.Integer(2))
        self.assertEqual(system.constraints, [])

    def test_a_zero_value_is_taken(self):
        system = ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'k_1 &= 0')
        self.assertEqual(system.parameter_values[sympy.Symbol('k_1')], sympy.Integer(0))

    def test_the_number_may_come_first(self):
        system = ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'2 &= k_1')
        self.assertEqual(system.parameter_values[sympy.Symbol('k_1')], sympy.Integer(2))

    def test_a_relation_among_parameters_is_still_a_constraint(self):
        system = ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + r'k_3 &= k_1 + k_2')
        self.assertEqual(len(system.constraints), 1)
        self.assertEqual(system.parameter_values, {})

    def test_a_dependent_given_a_number_is_refused_with_its_initial_condition_form(self):
        # It says something about the trajectory, not about a parameter.  x has an equation
        # of its own, so it cannot be defined; the message says how a starting value is
        # written.
        for definition in (r'x &= 2', r'x &:= 2'):
            with self.subTest(line=definition):
                with self.assertRaises(TexParseError) as caught:
                    ODESystem.from_tex(self.DYNAMIC + '\\\\\n' + definition)
                self.assertTrue('x(0)' in str(caught.exception)
                                or 'equation of its own' in str(caught.exception))

    def test_values_are_checked_against_the_constraints_in_the_same_tex(self):
        tex = self.DYNAMIC + '\\\\\n' + '\\\\\n'.join(
            [r'k_3 &= k_1 + k_2', r'k_1 &= 1', r'k_2 &= 1', r'k_3 &= 3'])
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(tex)
        self.assertIn('do not satisfy it', str(caught.exception))

    def test_values_are_checked_against_the_definitions_in_the_same_tex(self):
        tex = self.DYNAMIC + '\\\\\n' + '\\\\\n'.join(
            [r'k_4 &:= k_1 + k_2', r'k_1 &= 1', r'k_2 &= 1', r'k_4 &= 3'])
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(tex)
        self.assertIn('do not satisfy it', str(caught.exception))


class TestTexRoundTrip(TestCase):
    '''
    `to_tex` and `from_tex` should be inverse.  Initial conditions were being written and
    not read, and values were not being written at all.
    '''

    TEX = '\n'.join(['\\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\',
                     '\\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\',
                     '\\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\',
                     '\\frac{dP}{dt} &= k_2 C'])

    def system(self):
        system = ODESystem.from_tex(self.TEX)
        system.update_initial_conditions({'S': 'S_0', 'E': 'E_0', 'C': 0, 'P': 0})
        system.add_definition('K_m := (k_m1 + k_2) / k_1')
        system.add_constraint('k_m1 = 2*k_2')
        return system

    def test_the_equations_survive(self):
        system = self.system()
        self.assertEqual(ODESystem.from_tex(system.to_tex()).derivative_dict,
                         system.derivative_dict)

    def test_the_initial_conditions_survive(self):
        system = self.system()
        self.assertEqual(ODESystem.from_tex(system.to_tex()).initial_conditions,
                         system.initial_conditions)

    def test_the_constraints_survive(self):
        system = self.system()
        self.assertEqual(ODESystem.from_tex(system.to_tex()).constraints,
                         system.constraints)

    def test_the_definitions_survive(self):
        system = self.system()
        self.assertEqual(ODESystem.from_tex(system.to_tex()).definitions,
                         system.definitions)

    def test_the_values_survive(self):
        system = self.system()
        self.assertEqual(ODESystem.from_tex(system.to_tex()).parameter_values,
                         system.parameter_values)

    def test_to_tex_writes_the_values(self):
        self.assertIn('C_{0} &= 0', self.system().to_tex())

    def test_a_second_pass_changes_nothing(self):
        once = self.system().to_tex()
        self.assertEqual(ODESystem.from_tex(once).to_tex(), once)


class TestAccents(TestCase):
    '''
    A name ending in `_tilde`, `_hat` or `_bar` is typeset with that accent over the name,
    not its subscript: wide over a base of more than one glyph, as a multi-letter name is
    one, and narrow over a single letter or a single Greek letter.
    '''

    def tex(self, name):
        return expr_to_tex(sympy.Symbol(name))

    def test_a_multi_letter_name_takes_the_wide_accent(self):
        self.assertEqual(self.tex('Cdk_tilde'), '\\widetilde{Cdk}')
        self.assertEqual(self.tex('Cdk_hat'), '\\widehat{Cdk}')
        self.assertEqual(self.tex('Cdk_bar'), '\\overline{Cdk}')

    def test_a_single_letter_takes_the_narrow_accent_and_keeps_its_subscript(self):
        self.assertEqual(self.tex('k_25_tilde'), '\\tilde{k}_{25}')
        self.assertEqual(self.tex('k_wee_hat'), '\\hat{k}_{wee}')
        self.assertEqual(self.tex('x_bar'), '\\bar{x}')

    def test_a_greek_letter_is_one_glyph(self):
        self.assertEqual(self.tex('nu_tilde'), '\\tilde{\\nu}')
        self.assertEqual(self.tex('kappa_1_hat'), '\\hat{\\kappa}_{1}')

    def test_the_reduced_cell_cycle_states_its_abbreviations_with_them(self):
        system = ODESystem.from_tex(TestTheTysonCellCycleSystem.TEX)
        reduced = ODETranslator(system).translate().to_tex()
        self.assertIn('\\widetilde{Cdk} &:= ', reduced)
        self.assertIn('\\tilde{k}_{25} &:= ', reduced)


class TestTheTexSaysItsIndependentVariable(TestCase):
    '''
    The independent variable of a system is the variable its derivatives are taken with
    respect to, and `\\frac{dz}{ds}` says that it is `s`.  The dict form says it without
    any parsing, so it is what the TeX is compared against.

    In TeX every derivative is written in the one independent variable, or the TeX is
    refused.  A prime under `primes='derivative'` does not name a variable, so it is in
    whichever one the other lines or `indep_var` say, and in `t` if nothing says.
    '''

    def setUp(self):
        self.x, self.y, self.k = sympy.symbols('x y k')
        self.s, self.t, self.u = sympy.symbols('s t u')

    def in_the_variable(self, clock):
        x, y, k = self.x, self.y, self.k
        return ODESystem({x: -k*x, y: k*x - y}, indep_var=clock)

    def test_the_variable_written_is_the_systems(self):
        z, s = sympy.symbols('z s')
        system = ODESystem.from_tex(r'\frac{dz}{ds} = \frac{z}{s}')
        self.assertEqual(s, system.independent_variable)
        self.assertEqual(ODESystem({z: z/s}, indep_var=s), system)
        self.assertEqual(self.in_the_variable(self.s), ODESystem(
            tex=r'\frac{dx}{ds} = -k x \\ \frac{dy}{ds} = k x - y'))

    def test_t_is_still_read_and_is_the_default(self):
        self.assertEqual(self.in_the_variable(self.t), ODESystem(
            tex=r'\frac{dx}{dt} = -k x \\ \frac{dy}{dt} = k x - y'))

    def test_a_systems_own_tex_reads_back_as_the_system(self):
        for name in ('t', 's', 'tau', 'x_1'):
            with self.subTest(independent_variable=name):
                system = self.in_the_variable(sympy.Symbol(name))
                self.assertEqual(system, ODESystem.from_tex(system.to_tex()))

    def test_two_variables_are_refused_by_name(self):
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(r'\frac{dx}{ds} = -k x \\ \frac{dy}{du} = k x - y')
        message = str(caught.exception)
        self.assertIn('s and u', message)
        # The symbols, not the pairs sympy keeps them in.
        self.assertNotIn('(s, 1)', message)
        # A line in t settles nothing in TeX: a derivative in b beside one in t is two.
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(r'\frac{dx}{dt} = da x - db x \\ \frac{da}{db} = 3')
        self.assertIn('t and b', str(caught.exception))

    def test_indep_var_says_it_for_tex_that_does_not(self):
        x, k = self.x, self.k
        primed = r"x' = -k x"
        self.assertEqual(ODESystem({x: -k*x}),
                         ODESystem.from_tex(primed, primes='derivative'))
        for given in ('s', self.s):
            with self.subTest(indep_var=given):
                self.assertEqual(ODESystem({x: -k*x}, indep_var=self.s),
                                 ODESystem.from_tex(primed, primes='derivative',
                                                    indep_var=given))
        self.assertEqual(ODESystem({x: -k*x}, indep_var=self.s),
                         ODESystem(tex=primed, primes='derivative', indep_var='s'))

    def test_a_prime_is_in_the_variable_the_other_lines_say(self):
        mixed = "x' = -k x \\\\ \\frac{dy}{ds} = k x - y"
        self.assertEqual(self.in_the_variable(self.s),
                         ODESystem.from_tex(mixed, primes='derivative'))

    def test_indep_var_that_agrees_with_the_tex_changes_nothing(self):
        tex = r'\frac{dx}{ds} = -k x \\ \frac{dy}{ds} = k x - y'
        self.assertEqual(ODESystem.from_tex(tex), ODESystem.from_tex(tex, indep_var='s'))

    def test_indep_var_that_contradicts_the_tex_is_refused(self):
        with self.assertRaises(ValueError) as caught:
            ODESystem.from_tex(r'\frac{dx}{ds} = -k x', indep_var='t')
        message = str(caught.exception)
        self.assertIn('indep_var', message)
        self.assertIn('t', message)
        self.assertIn('written in s', message)


DECAY = ODESystem(equations=['dx/dt = -k*x'])


class TestDotNotation(TestCase):
    '''
    A dot over a variable is its derivative with respect to time (#106), and is one only as
    a whole left-hand side.  The dot does not name the time it is in.
    '''

    def test_a_dot_is_the_derivative(self):
        for tex in (r'\dot{x} = -k x', r'\dot x = -k x', r'\dot{x} &= -k x'):
            with self.subTest(tex=tex):
                self.assertEqual(DECAY, ODESystem.from_tex(tex))

    def test_the_time_is_the_one_the_other_lines_give(self):
        system = ODESystem.from_tex(r'\dot{x} = -k x \\ \frac{dy}{ds} = x')
        self.assertEqual(sympy.Symbol('s'), system.independent_variable)

    def test_a_higher_dot_is_refused_as_a_higher_derivative(self):
        with self.assertRaisesRegex(TexParseError, r'\\ddot\{x\} is a derivative of order 2'):
            ODESystem.from_tex(r'\ddot{x} = -k x')

    def test_a_dot_in_a_rate_is_refused(self):
        with self.assertRaisesRegex(TexParseError, r'\\dot\{y\} is a derivative.*a rate cannot'):
            ODESystem.from_tex(r'\frac{dx}{dt} = -k \dot{y}')

    def test_a_higher_dot_in_a_rate_is_named_as_written(self):
        # The refusal names the derivative that was written, not a first derivative.
        for command in (r'\ddot', r'\dddot'):
            with self.subTest(command=command):
                with self.assertRaisesRegex(
                        TexParseError,
                        '^' + re.escape(command + '{y}') + ' is a derivative.*a rate cannot'):
                    ODESystem.from_tex(r'\frac{dx}{dt} = -k ' + command + '{y}')


class TestEveryCommandIsKnownOrRefused(TestCase):
    '''
    A command is a letter, a multiplication sign, space, or one of the structures desr
    reads; any other is refused by name and never becomes a symbol (#108).
    '''

    def rate(self, tex):
        return ODESystem.from_tex(r'\frac{dx}{dt} = ' + tex).derivative_dict[sympy.Symbol('x')]

    def test_multiplication_signs(self):
        a, x = sympy.symbols('a x')
        for sign in (r'\cdot', r'\times'):
            with self.subTest(sign=sign):
                self.assertEqual(a * x, self.rate('a {} x'.format(sign)))

    def test_spacing_is_space(self):
        a, x = sympy.symbols('a x')
        # A command made of letters ends at the first non-letter, so \quad needs the space
        # that ends it; \quadx is a command of its own.
        for space in (r'\,', r'\;', r'\:', r'\!', r'\quad ', r'\qquad ', r'\ '):
            with self.subTest(space=space):
                self.assertEqual(a * x, self.rate('a{}x'.format(space)))

    def test_a_greek_letter_is_its_name(self):
        self.assertEqual(-sympy.Symbol('alpha') * sympy.Symbol('x'), self.rate(r'-\alpha x'))

    def test_any_other_command_is_refused_by_name(self):
        for command in (r'\foo', r'\exp', r'\ln', r'\sin', r'\vec'):
            with self.subTest(command=command):
                with self.assertRaisesRegex(TexParseError, r'\{} is not a command desr reads'
                                            .format(command)):
                    self.rate(r'{}(x) x'.format(command))


class TestGroupsPowersAndProducts(TestCase):
    '''Braces group, an exponent is one character or a group, and operands side by side
    multiply (#109).'''

    def rate(self, tex):
        return ODESystem.from_tex(r'\frac{dx}{dt} = ' + tex).derivative_dict[sympy.Symbol('x')]

    def test_an_exponent_in_braces(self):
        k, x, n = sympy.symbols('k x n')
        self.assertEqual(-k * x ** 2, self.rate('-k x^{2}'))
        self.assertEqual(-k * x ** (n + 1), self.rate('-k x^{n+1}'))
        self.assertEqual(-k * x ** 2 * n, self.rate('-k x^2 n'))

    def test_a_group_is_its_content(self):
        a, x = sympy.symbols('a x')
        self.assertEqual(a * x, self.rate('{a} x'))

    def test_a_fraction_against_a_name_is_a_product(self):
        a, b, x = sympy.symbols('a b x')
        self.assertEqual(-a * x / b, self.rate(r'-\frac{a}{b}x'))
        self.assertEqual(self.rate(r'-\frac{a}{b}x'), self.rate(r'-\frac{a}{b} x'))

    def test_an_exponent_that_tex_would_cut_short_is_refused(self):
        for tex in ('x^23', 'x^ab'):
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, r'is read by TeX as'):
                    self.rate(tex)


class TestNamesPythonOrSympyWouldClaim(TestCase):
    '''``lambda``, the other keywords, ``Lambda`` and ``Chi`` are symbols in every form;
    ``None`` is not (#110).'''

    def test_in_equations_a_dict_and_tex(self):
        lam, x = sympy.Symbol('lambda'), sympy.Symbol('x')
        expected = ODESystem({x: -lam * x})
        for built in (ODESystem(equations=['dx/dt = -lambda*x']),
                      ODESystem({'x': '-lambda*x'}),
                      ODESystem(tex=r'\frac{dx}{dt} = -\lambda x')):
            self.assertEqual(expected, built)

    def test_keywords_and_sympys_names(self):
        x = sympy.Symbol('x')
        for word in ('in', 'is', 'and', 'if', 'True', 'False', 'Lambda', 'Chi'):
            with self.subTest(word=word):
                system = ODESystem(equations=['dx/dt = -{}*x'.format(word)])
                self.assertEqual(-sympy.Symbol(word) * x, system.derivative_dict[x])

    def test_none_is_not_a_name(self):
        with self.assertRaises(TypeError):
            ODESystem(equations=['dx/dt = -None*x'])


class TestEveryNameReadsBack(TestCase):
    '''
    Every name is written in TeX so that it reads back as itself (#107, #114, #116): the
    round trip through ``to_tex`` and ``from_tex`` is the identity.
    '''

    NAMES = ['xdot', 'xhat', 'xvec', 'xbold', 'xabs', 'xprime', 'V_25prime', 'Alpha', 'lamda',
             'x_prime', 'x_1_prime',
             'x_1_2', 'k_0_1', 'k_max', 'V_mem', 'x_alpha', 'alpha_1', 'lambda', 'Lambda',
             'x_tilde', 'Cdk_tilde', 'k_25_tilde', 'alpha_hat', 'x1', 'totalCdc25']

    def test_a_system_in_each_name_reads_back(self):
        k = sympy.Symbol('k')
        for name in self.NAMES:
            with self.subTest(name=name):
                x = sympy.Symbol(name)
                system = ODESystem({x: -k * x})
                self.assertEqual(system, ODESystem.from_tex(system.to_tex()))

    def test_and_so_does_its_initial_condition(self):
        for name in ['alpha', 'nu_0', 'x_alpha', 'k_0_1', 'x1']:
            with self.subTest(name=name):
                system = ODESystem({name: '-k*{}'.format(name)})
                system.update_initial_conditions({name: 'c'})
                self.assertEqual(system, ODESystem.from_tex(system.to_tex()))

    def test_a_reduced_system_with_initial_conditions_reads_back(self):
        system = ODESystem(equations=['dx/dt = -k_1*x*y + k_2*y', 'dy/dt = k_1*x*y - k_2*y',
                                      'x(0) = x_0', 'y(0) = y_0'])
        reduced = ODETranslator(system).translate_parameter()
        self.assertEqual(reduced, ODESystem.from_tex(reduced.to_tex()))

    def test_how_some_names_are_written(self):
        written = {'xdot': 'xdot', 'Alpha': 'Alpha', 'k_0_1': 'k_{0,1}', 'k_max': 'k_{max}',
                   'k_m1': 'k_{-1}', 'V_25prime': "V_{25}'", 'x_alpha': 'x_{\\alpha}'}
        for name, tex in written.items():
            with self.subTest(name=name):
                self.assertEqual(tex, expr_to_tex(sympy.Symbol(name)))

    def test_a_prime_written_as_tex_writes_it(self):
        primed = sympy.Symbol('xprime')
        for tex in ("x'", r'x^{\prime}', r'x^\prime'):
            with self.subTest(tex=tex):
                self.assertEqual(primed, tex_to_sympy_one_line(tex))


class TestTexWrittenByHand(TestCase):
    '''What a paper writes, read as TeX means it; not only what desr writes.'''

    def test_accents_and_subscripts(self):
        k_25_tilde, x = sympy.symbols('k_25_tilde x')
        self.assertEqual(-k_25_tilde * x, tex_to_sympy_one_line(r'-\tilde{k}_{25} x'))
        self.assertEqual(-k_25_tilde * x, tex_to_sympy_one_line(r'-\tilde{k_{25}} x'))

    def test_a_comma_separates_subscripts(self):
        self.assertEqual(sympy.Symbol('k_0_1'), tex_to_sympy_one_line(r'k_{0, 1}'))

    def test_a_dot_over_a_greek_letter(self):
        alpha = sympy.Symbol('alpha')
        self.assertEqual(ODESystem({alpha: -alpha}),
                         ODESystem.from_tex(r'\dot{\alpha} = -\alpha'))

    def test_a_d_is_a_differential_only_before_a_letter(self):
        d_1, dt = sympy.symbols('d_1 dt')
        self.assertEqual(sympy.Eq(d_1 / dt, 1), tex_to_sympy_one_line(r'\frac{d_1}{dt} = 1'))

    def test_a_letter_that_is_not_ascii_is_refused(self):
        for tex in ('y = α x', 'y = x²'):
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, 'cannot be read'):
                    tex_to_sympy_one_line(tex)

    def test_an_accent_or_dot_over_nothing_is_refused(self):
        for tex in (r'y = \dot', r'y = \tilde', r'y = \tilde{}'):
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, 'is not over one name'):
                    tex_to_sympy_one_line(tex)


class TestPrimesThatAreNotADerivative(TestCase):
    '''Under ``primes='derivative'`` a prime is a derivative only on a bare left-hand side;
    anywhere else it is refused, never dropped.'''

    def test_a_prime_anywhere_else_is_refused(self):
        for tex in (r"x'(0) = 1", r"x^{\prime}(0) = 1", r"\frac{dx'}{dt} = 1",
                    r"\frac{dx}{dt^{\prime}} = 1", r"\dot{x'} = 1", r"x' + y = 1"):
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, "primes='derivative'"):
                    tex_to_sympy_one_line(tex, primes='derivative')

    def test_on_the_right_it_says_so(self):
        with self.assertRaisesRegex(TexParseError, 'prime on the right'):
            tex_to_sympy_one_line(r"x' = -k y'", primes='derivative')

    def test_the_bare_left_hand_side_is_the_derivative(self):
        x, k, t = sympy.symbols('x k t')
        self.assertEqual(sympy.Eq(sympy.Derivative(x, t), -k * x),
                         tex_to_sympy_one_line(r"x' = -k x", primes='derivative'))


class TestVexingParses(TestCase):
    '''What TeX shows two ways, or other than it reads, is refused.'''

    def test_two_numbers_side_by_side(self):
        with self.assertRaisesRegex(TexParseError, 'two numbers side by side'):
            tex_to_sympy_one_line('y = 2 3 x')

    def test_a_number_with_two_points(self):
        with self.assertRaisesRegex(TexParseError, r'1\.2\.3 is not a number'):
            tex_to_sympy_one_line('y = 1.2.3')

    def test_a_product_directly_after_a_division(self):
        for tex in ('y = a/b c', 'y = 1/2x', 'y = a/b (c + d)'):
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, 'directly after a division'):
                    tex_to_sympy_one_line(tex)

    def test_an_explicit_product_after_a_division_is_left_to_right(self):
        a, b, c = sympy.symbols('a b c')
        self.assertEqual(a * c / b, tex_to_sympy_one_line('a/b * c'))
        self.assertEqual(a * c / b, tex_to_sympy_one_line(r'\frac{a}{b} c'))


class TestANameFromBracketsOrTextStandsApart(TestCase):
    '''``k[ATP]`` is shown as k times [ATP], and is read so; likewise text mode.'''

    def test_a_concentration_beside_a_name_is_a_product(self):
        k, k_1, alpha, atp, adp = sympy.symbols('k k_1 alpha ATP ADP')
        for tex, expected in ((r'k[ATP]', k * atp), (r'k_1[ATP]', k_1 * atp),
                              (r'[ATP][ADP]', atp * adp), (r'k\textrm{ATP}', k * atp),
                              (r'\alpha\textrm{ATP}', alpha * atp)):
            with self.subTest(tex=tex):
                self.assertEqual(expected, tex_to_sympy_one_line(tex))

    def test_what_follows_a_name_still_attaches_to_it(self):
        for tex, name in ((r'\mathrm{x1}_{a}', 'x1_a'), (r"\textrm{V}'", 'Vprime'),
                          (r'[ATP]_{0}', 'ATP_0')):
            with self.subTest(tex=tex):
                self.assertEqual(sympy.Symbol(name), tex_to_sympy_one_line(tex))


class TestABackslashLostToAPythonString(TestCase):
    '''In a string that was not written raw, ``'\\tau'`` is a tab and ``au``; it is refused.'''

    def test_an_escape_that_ate_a_command_is_refused(self):
        for tex, command in (('y = -\tau x', 'tau'), ('y = -\beta x', 'beta'),
                             ('y = a \times b', 'times'), ('y = -\alpha x', 'alpha'),
                             ('y = \rho x', 'rho'), ('y = \varepsilon x', 'varepsilon')):
            with self.subTest(command=command):
                with self.assertRaisesRegex(TexParseError, r'backslash of \\{}'.format(command)):
                    tex_to_sympy_one_line(tex)

    def test_a_tab_or_a_line_ending_is_still_space(self):
        a, b, k, x = sympy.symbols('a b k x')
        self.assertEqual(a * b, tex_to_sympy_one_line('a\tb'))
        self.assertEqual(sympy.Eq(sympy.Symbol('y'), k * x), tex_to_sympy_one_line('y = k x\r'))


class TestDelimitersPairUp(TestCase):
    '''A parenthesis, brace or square bracket without its partner is refused.'''

    def test_each_unpaired_delimiter_is_refused(self):
        cases = {'y = (x + 1': r'\( is not closed', 'y = x + 1)': r"'\)' is left over",
                 'y = {x + 1': r'\{ is not closed', 'y = x + 1}': r"'\}' is left over",
                 'y = [x + 1': r'\[ is not closed', 'y = x + 1]': r'\] closes nothing',
                 r'y = \left( x \right]': r'\] closes nothing',
                 r'y = \frac{a}{b': 'A brace is not closed',
                 r'y = x^{2': 'A brace is not closed'}
        for tex, message in cases.items():
            with self.subTest(tex=tex):
                with self.assertRaisesRegex(TexParseError, message):
                    tex_to_sympy_one_line(tex)


class TestEveryLineOfASystemIsAnEquation(TestCase):

    def test_a_line_that_is_not_is_refused(self):
        for line in (r'x + k', r'x(0)', r'\dot{x}'):
            with self.subTest(line=line):
                with self.assertRaisesRegex(TexParseError, 'is not an equation'):
                    ODESystem.from_tex(r'\frac{dx}{dt} = -k x \\ ' + line)
