"""
Numerical translation between an :class:`~desr.ode_system.ODESystem` and its reduction.

:mod:`desr` reduces a system symbolically.  This module carries numeric values and
numeric solutions across the same
reduction.  It turns parameter values and initial conditions of the original system into
their counterparts in the reduced system, and turns a numerical solution of the reduced
system back into a solution of the original one.

This module needs :mod:`numpy`.  It is deliberately not imported by ``desr/__init__.py``,
so :mod:`desr` itself keeps no numerical dependencies.

All three reduction schemes are supported, and they differ in what you must supply to come
back.  The reduction hides :math:`r` scaling symmetries in :math:`r` *auxiliaries*.

- Under the general and dependent-variable schemes the auxiliaries are variables of the
  reduced system, so a solution of it already carries them and nothing else is needed.
- Under the parameter scheme they are not, and neither they are when the general scheme is
  used with ``include_auxiliaries=False``.  Then :meth:`NumericTranslator.reverse` needs
  ``known_values``: :math:`r` values of the original system that you already know.  Without
  them the original system is not determined, since an entire :math:`r`-parameter family of
  them share the same reduction.
"""

import sympy

try:
    import numpy as np
except ImportError:  # pragma: no cover
    raise ImportError('desr.numerics requires numpy.  Install it.')

# ReductionScheme lives in ode_translation, next to the reductions it names, so that asking
# a translator which scheme applies does not drag numpy in.  Re-exported here because this
# is where it was first introduced and where it is most often wanted.
from .ode_translation import ODETranslator, ReductionScheme, _int_inv
from .ode_system import ODESystem
from .sympy_helper import to_symbol, monomial_to_powers

__all__ = ['NumericTranslator', 'InsufficientKnownValues', 'ConflictingKnownValues',
           'CONSISTENCY_TOLERANCE', 'ReductionScheme']


class InsufficientKnownValues(ValueError):
    '''
    Raised when the values supplied to :meth:`NumericTranslator.reverse` do not pin down a
    unique original system.  The message says which values would.
    '''
    pass


class ConflictingKnownValues(ValueError):
    '''
    Raised when the values supplied to :meth:`NumericTranslator.reverse` cannot all hold at
    once given the reduced values: they determine the same scale, and disagree about it.
    '''
    pass


# Relative tolerance within which known values must agree with each other and with the
# reduced values.  Known values are measurements and reduced values are numerical solutions,
# so this is looser than machine precision but far tighter than any real disagreement.
#
# Defined in `desr.sympy_helper` so that `desr.ode_system` can use the same number when it
# checks parameter values against the system's constraints.  It cannot import this module
# to get it: numerics needs numpy, and `import desr` must not.  Re-exported here, where it
# was first written and where `__all__` still names it.
from .sympy_helper import CONSISTENCY_TOLERANCE


def _first(value):
    '''The first sample of an array, or the value itself if it is a scalar.'''
    value = np.asarray(value)
    return value.reshape(-1)[0] if value.ndim else value[()]


def _agree(first, second, tolerance):
    '''
    Whether two values, or two series, are the same to a relative `tolerance`.

    Relative to the larger of the two series overall, so that a series passing through
    zero is not held to an absolute tolerance of nothing at that one sample.
    '''
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    scale = max(float(np.max(np.abs(first))), float(np.max(np.abs(second))))
    return bool(np.all(np.abs(first - second) <= tolerance * scale))


def _eval_monomial(values, exponents, column):
    '''
    Evaluate one monomial: the product of ``values`` raised to the powers in one column.

    Every exponent produced by the reduction is an integer, so negative values are raised to
    integer powers and come through exactly.  There is no need to work in logarithms, and no
    restriction to positive data.
    '''
    result = 1.0
    for i in range(exponents.rows):
        power = exponents[i, column]
        if power != 0:
            result = result * values[i] ** int(power)
    return result


class NumericTranslator(object):
    '''
    Carry numbers back and forth across a reduction.

    Args:
        reduced (ODESystem): A reduced system, as
            :meth:`~desr.ode_translation.ODETranslator.translate` returns one.  It carries
            the system it came from and the whole change of variables, so nothing else has
            to be supplied -- and nothing else *can* be, which is the point.  Handing over
            a system, a translator and a reduced system separately meant three things that
            had to agree with nothing making them agree, and a translator adjusted by a
            column operation after it made the reduced system no longer describes it.

    :meth:`~desr.ode_system.ODESystem.numeric_translator` is the shorter way to say
    ``NumericTranslator(reduced)``, and needs no import.

    Dictionaries handed in and out are keyed by the actual symbols of each system.  Values
    may be scalars or :class:`numpy.ndarray`, so a whole time series translates in one call.

    Attributes:
        scheme (str): Which reduction scheme produced the reduced system.
        reduced (ODESystem): The reduced system.
        system (ODESystem): The system it was reduced from.

    Take the prey-predator system, which reduces by the parameter scheme.

    >>> import numpy
    >>> from desr.numerics import NumericTranslator
    >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
    >>> system = ODESystem.from_equations(equations)
    >>> translator = ODETranslator(system)
    >>> numeric = NumericTranslator(translator.translate())
    >>> numeric.scheme
    ReductionScheme.PARAMETER

    The system has three scaling symmetries, so three values must be known to
    come back.  The value of `r` tells us this (for the parameter scheme it's exact).

    >>> numeric.r
    3
    >>> numeric.carries_auxiliaries
    False

    You can translate a state of the original system into the reduced one.

    >>> K, d, h, k, r, s, t, n, p = system.symbols
    >>> original = {t: 2.0, n: 1.0, p: 0.5, K: 5.0, d: 0.7, h: 1.3, k: 0.9, r: 1.1, s: 0.4}
    >>> reduced_values = numeric.forward(original)
    >>> sorted(str(x) for x in reduced_values)
    ['kappa_1', 'kappa_2', 'kappa_3', 'nu_1', 'nu_2', 'tau']

    And you can reverse-translate, given three values we already know.

    >>> recovered = numeric.reverse(reduced_values, known_values={d: 0.7, s: 0.4, k: 0.9})
    >>> [round(float(recovered[x]), 10) for x in (t, n, p)]
    [2.0, 1.0, 0.5]
    >>> [round(float(recovered[x]), 10) for x in (K, h, r)]
    [5.0, 1.3, 1.1]
    '''

    def __init__(self, reduced):
        if (reduced.forward_monomials is None or reduced.original_system is None
                or reduced.reduction_scaling_matrix is None):
            raise ValueError(
                'This reduced system carries no record of how it was made, so there is '
                'nothing to translate against.  A system that `translate` produced carries '
                'the system it came from and what each of its columns denotes; one '
                'assembled by hand does not, and nothing can work out what its symbols '
                'mean.  Reduce the original system with an ODETranslator instead.')

        self.reduced = reduced
        self.system = reduced.original_system
        self.scheme = reduced.scheme

        # The dependent-variable scheme's multiplier is indexed by the symbols other than
        # the independent variable, because that is the system it reduces.
        if self.scheme == ReductionScheme.DEP_VAR:
            self._acted = [v for v in self.system.symbols
                           if v != self.system.independent_variable]
        else:
            self._acted = list(self.system.symbols)

        monomials = list(reduced.forward_monomials)
        # Each monomial's exponent vector over the original symbols *is* its column of the
        # multiplier, so the record reconstructs the matrices exactly -- with no translator
        # that could have moved on in the meantime.
        multiplier = sympy.Matrix(
            [monomial_to_powers(monomial, self._acted) for monomial in monomials]).T
        # The auxiliary block has one column per scaling the reduction removed.  The
        # dependent-variable scheme takes out the clock's row and column of the multiplier.
        # The clock's column of that scaling is zero, so the scaling keeps all its rows.
        r = reduced.reduction_scaling_matrix.rows
        self._herm_mult_i = multiplier[:, :r]
        self._herm_mult_n = multiplier[:, r:]
        self._inv_herm_mult = _int_inv(multiplier)

        by_monomial = {monomial: name
                       for name, monomial in reduced.named_symbols.items()}
        # A column with no symbol in the reduced system is one it did not keep -- normalised
        # away, or dropped.  Either way its value is unknown here and None says so; see
        # `reverse`, which asks for it rather than assuming the 1 the reduction chose.
        self._auxiliaries = [by_monomial.get(monomial) for monomial in monomials[:r]]
        self._invariants = [by_monomial.get(monomial) for monomial in monomials[r:]]

        # The reduced system's own clock is the original one only when it denotes it.  Where
        # a clock invariant was identified with it, it denotes that rescaled clock instead,
        # exactly as the parameter scheme's tau does, and the two must not be equated.
        self._shares_indep_var = (
            reduced.named_symbols.get(reduced.independent_variable)
            == self.system.independent_variable)
        self._growth_rates = None

    @property
    def r(self):
        '''
        int: The number of scaling symmetries, and so the number of auxiliaries the
        reduction hides.  When the reduced system does not carry them, this is how many
        values :meth:`reverse` needs in ``known_values``.
        '''
        return self._herm_mult_i.cols

    @property
    def carries_auxiliaries(self):
        '''
        bool: Whether the reduced system carries the auxiliaries itself.  When it
        does, :meth:`reverse` needs no ``known_values``.

        A reduction may carry some of its auxiliaries and *normalise* the rest, which
        determines them just as well: a normalised auxiliary is 1 by the reduction's own
        choice of units.  So this asks whether every auxiliary is accounted for, by being
        carried or by having been normalised, and not whether any symbol is carried.
        '''
        return bool(self._auxiliaries) and all(x is not None for x in self._auxiliaries)

    @property
    def auxiliary_names(self):
        '''
        tuple: The auxiliaries of the reduced system, empty if it carries none.

        An auxiliary the reduction normalised is not named here, having no symbol in the
        reduced system to be named by; :attr:`~desr.ode_system.ODESystem.normalisations`
        is where those are reported.  Nor is one the reduction identified with the
        independent variable: its value is the clock's, and the clock is not an auxiliary.
        So this can be shorter than :attr:`r`, and it agrees with the reduced system's own
        :attr:`~desr.ode_system.ODESystem.auxiliary_names`.

        *symbols*, not *variables*: an auxiliary may be a parameter of the reduced system
        rather than something that varies.  With ``normalise_parameters=False`` the general
        scheme keeps the auxiliaries that are monomials in the original parameters, and
        those are parameters.
        '''
        clock = self.reduced.independent_variable
        return tuple(x for x in self._auxiliaries
                     if isinstance(x, sympy.Symbol) and x != clock)

    @property
    def invariant_names(self):
        '''
        tuple: The symbols of the reduced system that are invariants.

        *symbols* for the same reason: under the parameter scheme the invariants include
        the reduced parameters, which do not vary.
        '''
        return tuple(self._invariants)

    def forward(self, values):
        '''
        Translate values of the original system into values of the reduced system.

        Args:
            values (dict): Values of symbols of the original system.  Anything the given
                values determine is returned, so a partial dictionary is fine -- passing
                only the parameters and the independent variable translates the time axis.

        Returns:
            dict: Keyed by the symbols of the reduced system.

        Raises:
            ValueError: If ``values`` names something that is not a symbol of the original
                system, or determines nothing at all.
        '''
        values = self._check(values, self.system.symbols, 'the original system')
        ordered = [values.get(v) for v in self._acted]

        result = {}
        result.update(self._evaluate(ordered, self._herm_mult_i, self._auxiliaries))
        result.update(self._evaluate(ordered, self._herm_mult_n, self._invariants))
        if self._shares_indep_var and values.get(self.system.independent_variable) is not None:
            result[self.reduced.independent_variable] = values[self.system.independent_variable]

        if not result:
            raise ValueError(
                'The values given determine nothing.  Supply values for more of: '
                '{}.'.format(', '.join(map(str, self._acted))))
        return result

    def reverse(self, values, known_values=None, auxiliaries=None, invariants_at=None,
                tolerance=CONSISTENCY_TOLERANCE, **solver_options):
        '''
        Translate values of the reduced system back into values of the original system.

        There are two situations, told apart by the shape of ``values``.

        **A single point** -- every value a scalar.  Any symbol of the original system may
        be given in ``known_values``, since at one point a dependent variable is just a
        number.  Purely arithmetic.

        **A series** -- some value an array, such as a solution over time.  Then
        ``known_values`` may name only *parameters* of the original system.  A dependent
        variable is a function of time, not a number, and the series already says how it
        varies; giving it a single value would mix point translation with series
        translation.  If the reduced system does not carry its auxiliaries and
        they vary along the solution, they are recovered by integrating their equations
        -- see :meth:`recover_auxiliaries` -- which needs :mod:`scipy`.

        Args:
            values (dict): Values of symbols of the reduced system.  A partial dictionary
                is fine; anything it determines is returned.
            known_values (dict, optional): Values of symbols of the original system that
                you already know.  Needed when the reduced system does not carry the
                auxiliaries -- see :attr:`carries_auxiliaries` -- and rejected when
                it does, since then the original system is already determined.  In a series,
                parameters only.
            auxiliaries (iter, optional): The :attr:`r` auxiliary values themselves, in the
                order of :attr:`auxiliary_names`, as an alternative to ``known_values``.
                Obtain them from :meth:`auxiliaries_from` at a single point.  This is how a
                point value of a dependent variable is used to translate a series.
            invariants_at (callable, optional): Series only, and only when the auxiliaries
                have to be integrated: ``f(t)`` returning the invariants at time ``t``.  See
                :meth:`recover_auxiliaries`.
            tolerance (float): Relative tolerance for the known values to agree with each
                other and with the reduced values.
            **solver_options: Series only: passed to :func:`scipy.integrate.solve_ivp` if
                the auxiliaries have to be integrated.

        Returns:
            dict: Keyed by the symbols of the original system.

        Raises:
            InsufficientKnownValues: If the auxiliaries are needed and neither
                ``known_values`` nor ``auxiliaries`` pins them down.
            ConflictingKnownValues: If the known values contradict each other.
        '''
        values = self._check(values, self.reduced.symbols, 'the reduced system')
        if known_values is not None and auxiliaries is not None:
            raise ValueError('Give known_values or auxiliaries, not both.')

        if any(np.ndim(v) for v in values.values()):
            found = self._reverse_series(values, known_values, auxiliaries, invariants_at,
                                         tolerance, solver_options)
        else:
            found = self._reverse_point(values, known_values, auxiliaries, tolerance)

        ordered = list(found) + [values.get(v) for v in self._invariants]
        result = self._evaluate(ordered, self._inv_herm_mult, self._acted)
        if self._shares_indep_var and values.get(self.reduced.independent_variable) is not None:
            # The reduced clock denotes the original one, and the other reduced values
            # determine the original time as well, through its monomial.  Where the two
            # agree, the clock is returned as given, since the monomial is only as
            # accurate as everything that went into it.
            #
            # They need not agree.  Hubert & Labahn's reduced system (21)-(22) involves t
            # only as t d/dt, so if (x(t), y(t)) solves it then so does (x(c t), y(c t))
            # for any constant c, and nothing about a reduced solution says c is 1.
            # Their Theorem 6.5 has this constant: the original solution is at time
            # t / c.  The monomial gives that time, so it is what is returned.
            given = values[self.reduced.independent_variable]
            rebuilt = result.get(self.system.independent_variable)
            if rebuilt is None or _agree(rebuilt, given, tolerance):
                result[self.system.independent_variable] = given

        if not result:
            raise ValueError(
                'The values given determine nothing.  Supply values for more of: '
                '{}.'.format(', '.join(map(str, self._invariants))))
        return result

    def _carried_auxiliaries(self, values, known_values, auxiliaries):
        '''Read the auxiliaries from the reduced values when the reduced system has them.'''
        if known_values or auxiliaries is not None:
            raise ValueError(
                'Neither known_values nor auxiliaries is needed here: the reduced system '
                'carries the auxiliaries {} itself, so the original system is '
                'already determined.'.format(', '.join(map(str, self._auxiliaries))))
        missing = [x for x in self._auxiliaries if values.get(x) is None]
        if missing:
            raise InsufficientKnownValues(
                'No value given for the auxiliar{} {}, which the original system '
                'cannot be recovered without.'.format(
                    'y' if len(missing) == 1 else 'ies', # pluralization, lol
                    ', '.join(map(str, missing)))) # the vars to report
        return [values[x] for x in self._auxiliaries]

    def _given_auxiliaries(self, auxiliaries):
        auxiliaries = list(auxiliaries)
        if len(auxiliaries) != self.r:
            raise ValueError('Expected {} auxiliary value{}, not {}.'.format(
                self.r, '' if self.r == 1 else 's', len(auxiliaries)))
        if any(np.ndim(x) for x in auxiliaries):
            raise ValueError('The auxiliaries must be single numbers: their values at one '
                             'point, from which a series is rebuilt.')
        return auxiliaries

    def _reverse_point(self, values, known_values, auxiliaries, tolerance):
        '''
        One point.  The auxiliaries need not be constant along a solution to have a value
        here, so this works under every scheme, and any symbol may be a known value.
        '''
        if self.carries_auxiliaries:
            return self._carried_auxiliaries(values, known_values, auxiliaries)
        if auxiliaries is not None:
            return self._given_auxiliaries(auxiliaries)
        return self.auxiliaries_from(values, known_values or {}, tolerance)

    def _reverse_series(self, values, known_values, auxiliaries, invariants_at, tolerance,
                        solver_options):
        '''
        A series.  Known values must be parameters; a dependent variable given a single
        value is the caller mixing the two situations up.
        '''
        if self.carries_auxiliaries:
            return self._carried_auxiliaries(values, known_values, auxiliaries)
        return self.recover_auxiliaries(values, known_values, auxiliaries,
                                        invariants_at=invariants_at, tolerance=tolerance,
                                        **solver_options)

    def _reject_time_varying(self, known_values):
        '''In a series, a known value of anything but a parameter is a category error.'''
        constants = set(self.system.parameters)
        for variable in known_values:
            if variable in constants:
                continue
            hint = self.system.initial_conditions.get(variable)
            if hint is not None:
                remedy = ('If you know its initial value, supply {}, which stands for '
                          '{}(0).'.format(hint, variable))
            else:
                remedy = ('To use a value of it at one point, compute the auxiliaries there '
                          'with auxiliaries_from() and pass them as auxiliaries=.')
            raise ValueError(
                '{} is a function of time, but a series is being translated, and the series '
                'already says how {} varies.  A single value for it mixes point translation '
                'with series translation.  {}'.format(variable, variable, remedy))

    def auxiliaries_from(self, values, known_values, tolerance=CONSISTENCY_TOLERANCE,
                         allowed=None):
        '''
        Solve for the auxiliaries at one point, from values you already know there.

        Each original symbol is a monomial in the auxiliaries and the invariants, so every
        known value gives one equation in the :attr:`r` auxiliaries.  Any number of known
        values may be supplied: too few, or a set that happens to constrain the same scale
        twice, raises :class:`InsufficientKnownValues` with a message saying what would
        complete it; more than :attr:`r` is fine provided they agree, and
        :class:`ConflictingKnownValues` is raised if they do not.

        This is the point situation of :meth:`reverse`: ``values`` should be scalars, the
        reduced values at the one point where the known values hold, and any symbol of the
        original system may be known there.  The result can then be handed to
        :meth:`reverse` as ``auxiliaries=`` to translate a whole series.

        Args:
            values (dict): Values of symbols of the reduced system at one point.
            known_values (dict): Values of symbols of the original system at that point,
                each a single number.
            tolerance (float): Relative tolerance for the known values to agree with each
                other and with the reduced values.
            allowed (iter, optional): Restrict which symbols may be known.  Used by the
                series situation, where only parameters may.

        Returns:
            list: The auxiliary values, in the order of the columns of
            :attr:`~desr.ode_translation.ODETranslator.herm_mult_i`.
        '''
        known_values = {to_symbol(k): v for k, v in known_values.items()}
        allowed = list(self._acted) if allowed is None else list(allowed)
        unusable = set(known_values) - set(allowed)
        if unusable:
            raise InsufficientKnownValues(
                'Cannot use {} to determine the original system.  Expected some of: '
                '{}.'.format(', '.join(sorted(map(str, unusable))),
                             ', '.join(map(str, allowed))))
        for variable, known in known_values.items():
            if np.ndim(known):
                raise ValueError(
                    'The known value of {} must be a single number, not an array: its value '
                    'at the one point being translated.'.format(variable))

        W = self._inv_herm_mult
        columns = [self._acted.index(k) for k in known_values]
        # One row per known value: its exponents in the auxiliaries.
        coefficients = sympy.Matrix(len(columns), self.r,
                                    lambda row, j: W[j, columns[row]])

        # Divide out of each known value the part the invariants contribute.  What is left
        # is a monomial in the auxiliaries alone.
        invariants = [None if values.get(y) is None else _first(values[y])
                      for y in self._invariants]
        residuals = []
        for (variable, known), i in zip(known_values.items(), columns):
            needed = [self._invariants[j] for j in range(len(self._invariants))
                      if W[self.r + j, i] != 0]
            absent = [y for y in needed if values.get(y) is None]
            if absent:
                raise InsufficientKnownValues(
                    'Cannot use the known value of {} without values for {} from the '
                    'reduced system.'.format(variable, ', '.join(map(str, absent))))
            if known == 0:
                raise ValueError(
                    'The known value of {} is zero, and a zero cannot determine a scale.  '
                    'Every symbol of the original system is a product of powers of the '
                    'reduced ones, so no rescaling turns a nonzero value into zero or back.  '
                    'Supply the value of a symbol that is nonzero here.'.format(variable))
            invariant_part = _eval_monomial(invariants, W[self.r:, :], i)
            if invariant_part == 0:
                zero = [y for y in needed if _first(values[y]) == 0]
                raise ValueError(
                    'The known value of {} cannot be used: at this point the reduced '
                    'value{} of {} {} zero, and a zero cannot determine a scale.  Supply the '
                    'value of a symbol that is nonzero here instead.'.format(
                        variable, '' if len(zero) == 1 else 's', ', '.join(map(str, zero)),
                        'is' if len(zero) == 1 else 'are'))
            residuals.append(known / invariant_part)

        # An auxiliary the reduced system still carries is an equation in its own right:
        # the reduced values state it outright.  Added after the known-value rows, so the
        # agreement check below -- which zips against known_values and stops there -- goes
        # on reporting only what the caller supplied.  Without these the caller would be
        # asked to re-state something the reduced system already knows.
        for column, auxiliary in enumerate(self._auxiliaries):
            if not isinstance(auxiliary, sympy.Symbol) or values.get(auxiliary) is None:
                continue
            coefficients = coefficients.col_join(
                sympy.Matrix(1, self.r,
                             lambda _, j, c=column: 1 if j == c else 0))
            residuals.append(_first(values[auxiliary]))

        rank = coefficients.rank()
        if rank < self.r:
            # Before saying more are needed, make sure the ones given do not already
            # contradict each other -- that is the more useful thing to report.
            self._check_consistent(coefficients, residuals, known_values, tolerance)
            raise InsufficientKnownValues(
                self._shortfall(coefficients, known_values, invariants, allowed))

        # Solve on an independent subset, then hold every known value to the answer.
        independent = list(coefficients.T.rref()[1])
        square = coefficients.extract(independent, range(self.r))
        exponents = square.inv()
        if not all(entry.is_integer for entry in exponents):
            # The scaling acts on the chosen symbols only through powers sharing a common
            # factor, so they fix the scale only up to a root of unity: unique over the
            # reals for odd degree, a sign choice for even.  Resolving that is not implemented.
            index = abs(square.det())
            raise NotImplementedError(
                'Recovering the original system from the known values {} would need roots '
                'of degree {}, which is not yet supported.  The scaling acts on these '
                'symbols only through powers with a common factor of {}, so between them '
                'they fix the scale of the original system only up to such a root{}.  Supply '
                'instead a known value of a symbol that the scaling acts on with power '
                '1.'.format(', '.join(map(str, known_values)), index, index,
                            ', whose sign would be undetermined' if index % 2 == 0 else ''))
        auxiliaries = [_eval_monomial([residuals[row] for row in independent], exponents.T, j)
                       for j in range(self.r)]

        disagreements = []
        for row, ((variable, known), residual) in enumerate(zip(known_values.items(),
                                                                residuals)):
            implied = _eval_monomial(auxiliaries, coefficients.T, row)
            if not np.isclose(implied, residual, rtol=tolerance, atol=0):
                disagreements.append((variable, known, known * implied / residual))
        if disagreements:
            raise ConflictingKnownValues(self._conflict(known_values, disagreements))
        return auxiliaries

    @property
    def auxiliaries_are_constant(self):
        '''
        bool: Whether the auxiliaries are constant along a solution.

        When they are, recovering the original system is arithmetic.  When they are not,
        they satisfy :math:`dx_j/dt = x_j H_j`, which :meth:`recover_auxiliaries` integrates
        when a series is translated.

        The auxiliaries are always constant under the parameter scheme, and they are
        constant under the general scheme whenever the original system is autonomous -- so
        the integration is rarer than it looks.
        '''
        return all(rate == 0 for rate in self.auxiliary_growth_rates())

    def auxiliary_growth_rates(self):
        '''
        The relative growth rates of the auxiliaries.

        The reduction gives each auxiliary an equation of the form
        :math:`dx_j / dt = x_j H_j`, where :math:`H_j` involves the invariants and the
        independent variable but never the auxiliaries themselves.  The auxiliaries are
        therefore a quadrature on top of the invariants, not coupled to them, which is what
        makes ``include_auxiliaries=False`` a legitimate thing to do.

        Returns:
            list: One :math:`H_j` per auxiliary, as a :mod:`sympy` expression.

        An autonomous system has auxiliaries that do not move, even under the general
        scheme, so recovering the original system needs no integration.

        Asked here with ``normalise_parameters=False``, so that there are auxiliaries left
        to measure: a general reduction normalises away exactly the auxiliaries that are
        monomials in the parameters alone, which are exactly the ones that cannot move, so
        the ones it keeps are always the moving ones.

        >>> from desr.numerics import NumericTranslator
        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )', 'dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> autonomous = translator.translate_general(
        ...     normalise_parameters=False).numeric_translator()
        >>> autonomous.scheme
        ReductionScheme.GENERAL
        >>> autonomous.auxiliary_growth_rates()
        [0, 0, 0]
        >>> autonomous.auxiliaries_are_constant
        True

        A system with the independent variable in its right-hand side need not be so kind.

        >>> equations = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...              'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']
        >>> system = ODESystem.from_equations(equations)
        >>> system.reorder_symbols(['t', 'z_1', 'z_2'])
        >>> translator = ODETranslator(system)
        >>> moving = translator.translate_general(
        ...     include_auxiliaries=False).numeric_translator()
        >>> moving.carries_auxiliaries
        False
        >>> moving.auxiliaries_are_constant
        False
        >>> moving.auxiliary_growth_rates()
        [(2*nu_1*nu_2 - 1)/(3*t)]
        '''
        if self._growth_rates is None:
            if self.scheme == ReductionScheme.PARAMETER:
                # The parameter scheme normalises only parameters, so its auxiliaries never
                # move, and the reduced system does not carry them to ask.
                self._growth_rates = [sympy.Integer(0)] * self.r
            else:
                moving = set(self.system.dependents) | {self.system.independent_variable}
                monomials = list(self.reduced.forward_monomials)[:self.r]
                carrier, named = None, []
                rates = []
                for column, name in enumerate(self._auxiliaries):
                    if not (monomials[column].free_symbols & moving):
                        # A monomial in the original parameters alone cannot move,
                        # whatever the reduction did with it.  Reading this off the
                        # monomial rather than off an equation is what lets a normalised
                        # auxiliary answer at all: it has no symbol left to ask.
                        rates.append(sympy.Integer(0))
                        continue
                    if name is not None:
                        rates.append(
                            sympy.simplify(self.reduced.derivative_dict[name] / name))
                        # An auxiliary that is the clock is the independent variable, which
                        # every rate may involve; it is not one the others may not.
                        if name != self.reduced.independent_variable:
                            named.append(name)
                        continue
                    # Dropped by `include_auxiliaries=False`, and it moves, so its equation
                    # is the one thing the record cannot supply.  Reduce the same system
                    # by the same multiplier, keeping the auxiliaries, to recover it.
                    if carrier is None:
                        carrier = self._auxiliary_carrier()
                        # The carrier names its symbols by its own defaults.  Read its
                        # equations in this reduction's symbols, matched by the monomial
                        # each one denotes.
                        mine = {monomial: symbol for symbol, monomial
                                in self.reduced.named_symbols.items()}
                        to_mine = {symbol: mine[monomial] for symbol, monomial
                                   in carrier.named_symbols.items()
                                   if monomial in mine and mine[monomial] != symbol}
                        # By the quantity each stands for, not by position: an auxiliary
                        # that is the clock is the carrier's clock, not one of its
                        # auxiliaries.
                        carried = {monomial: symbol for symbol, monomial
                                   in carrier.named_symbols.items()}
                    kept = carried[monomials[column]]
                    rates.append(sympy.simplify(
                        carrier.derivative_dict[kept] / kept).subs(
                            to_mine, simultaneous=True))
                    if kept != carrier.independent_variable:
                        named.append(kept)

                for rate, name in zip(rates, self._auxiliaries):
                    if named and rate.has(*named):
                        raise ValueError(
                            'The equation for {} depends on an auxiliary, so the '
                            'auxiliaries are not a quadrature.'.format(name))
                self._growth_rates = rates
        return list(self._growth_rates)

    def _auxiliary_carrier(self):
        '''
        The same system reduced by the same multiplier, keeping every auxiliary.

        Needed only for an auxiliary that both moves and was dropped, whose equation is the
        one thing :attr:`~desr.ode_system.ODESystem.forward_monomials` cannot supply: a
        monomial says what a symbol *is*, not how it changes, and for everything else that
        is enough because a monomial in the parameters alone provably does not change.

        The multiplier is the one this reduction recorded, so the reduction this produces
        is the same one -- it is not a second guess at which invariants were wanted.
        '''
        from .ode_translation import ODETranslator

        multiplier = sympy.Matrix.hstack(self._herm_mult_i, self._herm_mult_n)
        translator = ODETranslator(self.system, hermite_multiplier=multiplier)
        if translator.r != self.r:
            raise ValueError(
                'This reduction has {} scaling symmetries and the system has {}, so the '
                'auxiliaries it dropped cannot be recovered.'.format(self.r, translator.r))
        # Against the same clock as this reduction, so that the rates read off it are
        # rates along the series this translator is given.
        clock = self.reduced.named_symbols[self.reduced.independent_variable]
        return translator.translate_general(
            include_auxiliaries=True, normalise_parameters=False,
            rescale_clock=clock != self.system.independent_variable)

    def recover_auxiliaries(self, values, known_values=None, auxiliaries=None,
                            invariants_at=None, tolerance=CONSISTENCY_TOLERANCE,
                            **solver_options):
        '''
        Recover the auxiliaries along a series, when the reduced system does not
        carry them.

        This is what :meth:`reverse` does for a series; call it directly to see the
        auxiliaries themselves rather than the original system rebuilt from them.

        The auxiliaries obey :math:`dx_j / dt = x_j H_j`, driven by the invariants and
        uncoupled from each other, so they are recovered by integrating
        :math:`d(\\log|x_j|)/dt = H_j` once along the solution from their values at the
        first sample.  Their sign cannot change, since :math:`x_j = 0` is invariant, so it
        is fixed at the start and only the magnitude is integrated.  When the auxiliaries
        turn out to be constant no integration happens at all.

        The values at the first sample come from one of two places: from ``known_values``,
        which in a series may name only *parameters* of the original system; or from
        ``auxiliaries`` directly, as computed by :meth:`auxiliaries_from` at a point -- the
        way to use a point value of a dependent variable, such as an initial condition for
        a system that has no parameter standing for it.

        **An auxiliary the reduced system still carries is read from the series.**  A
        reduction that normalised its constant auxiliaries and kept one that moves has
        that one in its solution already, so it counts as known, is returned as given,
        and is not integrated a second time.  Only what is neither carried nor constant
        is integrated.

        **A series cannot pass through a point where a rate divides by zero.**  The rate's
        denominator is evaluated along the samples first, and a zero is refused, because
        the integrator does not fail on a rate that is not finite -- it never returns.
        One case is not a singularity and is not refused: a reduction kept in Hubert &
        Labahn's form writes :math:`\\tau / t` for an invariant :math:`\\tau` that is a
        constant multiple of the clock, which is :math:`0/0` at the origin and a constant
        everywhere.  That quotient is replaced by its constant.

        Args:
            values (dict): Values of symbols of the reduced system: the independent
                variable as an array of times, and every invariant as an array of the same
                length or a scalar.
            known_values (dict, optional): Values of parameters of the original system.
            auxiliaries (iter, optional): The :attr:`r` auxiliary values at the first
                sample, as an alternative to ``known_values``.
            invariants_at (callable, optional): ``f(t)`` returning the invariants at time
                ``t``, in the order of :attr:`invariant_names`.  Pass the ``sol``
                attribute of a :func:`scipy.integrate.solve_ivp` result computed with
                ``dense_output=True`` for the most accurate integration.  Without it the
                sampled values are interpolated.
            tolerance (float): Relative tolerance for the known values to agree with each
                other and with the reduced values.
            **solver_options: Passed to :func:`scipy.integrate.solve_ivp`.

        Returns:
            list: One value per auxiliary, in the order of the columns of
            :attr:`~desr.ode_translation.ODETranslator.herm_mult_i`: an array along the
            series if it moves, a scalar if it is constant.
        '''
        values = self._check(values, self.reduced.symbols, 'the reduced system')
        if self.carries_auxiliaries:
            raise ValueError(
                'The reduced system carries the auxiliaries {} itself, so there is '
                'nothing to recover.  Read them from the solution.'.format(
                    ', '.join(map(str, self._auxiliaries))))
        if known_values is not None and auxiliaries is not None:
            raise ValueError('Give known_values or auxiliaries, not both.')

        times = values.get(self.reduced.independent_variable)
        if times is None:
            raise ValueError('No values given for {}, the independent variable of the '
                             'reduced system.'.format(self.reduced.independent_variable))
        times = np.asarray(times, dtype=float)
        absent = [y for y in self._invariants if values.get(y) is None]
        if absent:
            raise ValueError('No values given for the invariant{} {}.'.format(
                '' if len(absent) == 1 else 's', ', '.join(map(str, absent))))
        sampled = np.array([np.broadcast_to(np.asarray(values[y], dtype=float), times.shape)
                            for y in self._invariants])

        # An auxiliary the reduced system still carries is in the series already.  A
        # reduction that normalised its constant auxiliaries and kept one that moves is
        # the usual case: the constants come from known values, and the one that moves
        # is read off the solution rather than integrated a second time.
        carried = {column: values[auxiliary]
                   for column, auxiliary in enumerate(self._auxiliaries)
                   if isinstance(auxiliary, sympy.Symbol)
                   and values.get(auxiliary) is not None}

        if auxiliaries is not None:
            start = self._given_auxiliaries(auxiliaries)
        else:
            known_values = {to_symbol(k): v for k, v in (known_values or {}).items()}
            self._reject_time_varying(known_values)
            at_first = {self.reduced.independent_variable: times[0]}
            at_first.update(dict(zip(self._invariants, sampled[:, 0])))
            # Their first values, so that `auxiliaries_from` counts each carried
            # auxiliary as the equation it is and asks only for what is still free.
            at_first.update({self._auxiliaries[column]: _first(series)
                             for column, series in carried.items()})
            constants = [v for v in self._acted if v in self.system.parameters]
            start = self.auxiliaries_from(at_first, known_values, tolerance,
                                          allowed=constants)

        rates = self.auxiliary_growth_rates()
        recovered = list(start)
        # Only what is neither carried nor constant has to be integrated.  A constant
        # stays a scalar, so anything rebuilt from it and a constant invariant is a
        # scalar too, as a constant should be.
        moving = [column for column, rate in enumerate(rates)
                  if rate != 0 and column not in carried]
        if moving:
            integrated = self._integrate_auxiliaries(
                times, sampled, [start[column] for column in moving],
                [rates[column] for column in moving], invariants_at, solver_options)
            for column, series in zip(moving, integrated):
                recovered[column] = series
        for column, series in carried.items():
            recovered[column] = series
        return recovered

    def _integrate_auxiliaries(self, times, sampled, start, rates, invariants_at, options):
        '''Integrate d(log|x|)/dt = H along the solution.  Needs scipy.'''
        try:
            from scipy.integrate import solve_ivp
        except ImportError:  # pragma: no cover
            raise ImportError(
                'Recovering auxiliaries that vary along the solution needs scipy.  '
                'Install it with `pip install scipy`.')

        if invariants_at is None:
            from scipy.interpolate import CubicSpline
            invariants_at = CubicSpline(times, sampled, axis=1)

        # Both before anything is integrated: a rate that is not finite makes the solver
        # shrink its step for ever rather than fail, so a singular series has to be
        # caught here or it is never caught at all.
        rates = self._without_clock_ratios(rates, times, sampled)
        self._refuse_singular_rates(rates, times, sampled)

        rate_of = sympy.lambdify([self.reduced.independent_variable, list(self._invariants)],
                                 list(rates), modules='numpy')
        signs = [np.sign(float(x)) for x in start]
        if any(sign == 0 for sign in signs):
            raise ValueError(
                'An auxiliary is zero at the first time point, where the change of '
                'variables is singular, so the solution cannot be translated back.')

        at_start = np.asarray(rate_of(times[0], np.asarray(invariants_at(times[0]))),
                              dtype=float)
        if not np.all(np.isfinite(at_start)):
            raise ValueError(
                'The rate of an auxiliary is not finite at {} = {}, the first '
                'point of the series, so it cannot be integrated from there.'.format(
                    self.reduced.independent_variable, times[0]))

        integrated = solve_ivp(
            lambda t, u: np.asarray(rate_of(t, np.asarray(invariants_at(t))), dtype=float),
            (times[0], times[-1]), np.log(np.abs([float(x) for x in start])),
            t_eval=times, **dict({'rtol': 1e-10, 'atol': 1e-12}, **options))
        if not integrated.success:  # pragma: no cover
            raise RuntimeError('Could not integrate the auxiliaries: {}'.format(
                integrated.message))
        return [sign * np.exp(row) for sign, row in zip(signs, integrated.y)]

    def _without_clock_ratios(self, rates, times, sampled):
        '''
        Rewrite the rates so that an invariant which is a constant multiple of the clock
        no longer appears divided by it.

        Hubert & Labahn write a system as :math:`t\\,dz/dt = z \\star F`, so a reduction
        that keeps their form carries a :math:`1/t` in every rate, and an invariant such
        as :math:`\\tau = k_{23} t` beside it.  The quotient :math:`\\tau / t` is the constant
        :math:`k_{23}`, but at :math:`t = 0` it is evaluated as :math:`0/0`.  Nothing is
        singular there; the form only writes it that way.

        Each such invariant is replaced by its constant times the clock, with the
        constant read off the series at a sample where the clock is not zero, and the
        :math:`t` then cancels.  An invariant that involves anything which moves is left
        alone, since its quotient by the clock is not a constant.

        Args:
            rates (list of sympy.Expr): The growth rates, in the reduced symbols.
            times (numpy.ndarray): The clock along the series.
            sampled (numpy.ndarray): The invariants along the series, one row each.

        Returns:
            list of sympy.Expr
        '''
        clock = self.reduced.independent_variable
        if not self._shares_indep_var:
            # The clock is itself a rescaled time, so the invariant that was a multiple
            # of the original one has already been identified with it.
            return list(rates)
        away = np.flatnonzero(times != 0)
        if not len(away):
            return list(rates)
        sample = away[0]

        original_clock = self.system.independent_variable
        constants = set(self.system.parameters)
        monomials = list(self.reduced.forward_monomials)[self.r:]
        multiples = {}
        for row, (invariant, monomial) in enumerate(zip(self._invariants, monomials)):
            if not isinstance(invariant, sympy.Symbol) or invariant == clock:
                continue
            if (monomial / original_clock).free_symbols <= constants:
                multiples[invariant] = float(sampled[row, sample] / times[sample]) * clock
        if not multiples:
            return list(rates)
        return [sympy.cancel(sympy.together(rate.subs(multiples))) for rate in rates]

    def _refuse_singular_rates(self, rates, times, sampled):
        '''
        Refuse a series along which a growth rate divides by zero.

        Read off the rate's own denominator, evaluated along the samples, because that is
        the exact condition: a system such as Hubert & Labahn 6.6 has a :math:`1/t` in
        its equations, and it cannot be integrated through
        :math:`t = 0` in any coordinates.

        Raises:
            ValueError: naming the rate, what it divides by, and where that is zero.
        '''
        clock = self.reduced.independent_variable
        arguments = [clock, list(self._invariants)]
        for rate in rates:
            denominator = sympy.denom(sympy.together(rate))
            if not denominator.free_symbols:
                continue
            along = np.broadcast_to(np.asarray(
                sympy.lambdify(arguments, denominator, modules='numpy')(times, sampled),
                dtype=float), times.shape)
            zeros = np.flatnonzero(along == 0)
            if len(zeros):
                raise ValueError(
                    'The auxiliaries cannot be recovered along this series.  '
                    'Their rate {} divides by {}, which is zero at {} = {}.  The system '
                    'is singular there in these variables, so a series has to stay away '
                    'from that point.'.format(
                        rate, denominator, clock, times[zeros[0]]))

    def _evaluate(self, ordered, exponents, outputs):
        result = {}
        for j, out in enumerate(outputs):
            if not isinstance(out, sympy.Symbol):
                # A column the reduction normalised away: its value is the 1 recorded
                # here, so there is no symbol to report it against.
                continue
            required = [i for i in range(exponents.rows) if exponents[i, j] != 0]
            if all(ordered[i] is not None for i in required):
                result[out] = _eval_monomial(ordered, exponents, j)
        return result

    def _check(self, values, variables, description):
        values = {to_symbol(k): v for k, v in values.items()}
        unknown = set(values) - set(variables)
        if unknown:
            raise ValueError(
                'Not symbols of {}: {}.  Expected some of: {}.'.format(
                    description, ', '.join(sorted(map(str, unknown))),
                    ', '.join(map(str, variables))))
        return values

    def _check_consistent(self, coefficients, residuals, known_values, tolerance):
        '''
        With too few independent equations to solve, the known values can still contradict
        each other -- two that constrain the same scale but disagree about it.  Check in
        log-magnitude space, where the equations are linear.
        '''
        if coefficients.rows < 2:
            return
        magnitudes = np.log(np.abs(np.array(residuals, dtype=float)))
        matrix = np.array(coefficients.tolist(), dtype=float)
        fit = np.linalg.lstsq(matrix, magnitudes, rcond=None)[0]
        misfit = np.abs(matrix @ fit - magnitudes)
        if misfit.max() > tolerance:
            worst = int(misfit.argmax())
            variables = list(known_values)
            raise ConflictingKnownValues(
                'The known values {} cannot all hold at once given the reduced values: they '
                'constrain the same scale and disagree about it.  The disagreement is largest '
                'at {}.'.format(', '.join(map(str, variables)), variables[worst]))

    def _conflict(self, known_values, disagreements):
        lines = ['The known values disagree with each other given the reduced values.']
        for variable, given, implied in disagreements:
            lines.append('    {} was given as {:g}, but the others imply {:g}.'.format(
                variable, float(given), float(implied)))
        lines.append('Check the values, or supply fewer of them: {} independent value{} '
                     'determine the original system.'.format(self.r, '' if self.r == 1 else 's'))
        return '\n'.join(lines)

    def _shortfall(self, coefficients, known_values, invariants, allowed):
        '''
        Explain what is still free after the given known values, and what would fix it.

        The kernel of the coefficient matrix is the set of rescalings of the auxiliaries that
        leave every known value unchanged.  Mapped through W, each kernel direction is a
        rescaling of the original system; the symbols it moves are exactly the ones whose
        values would help -- provided they may be known here, and can be used, which a
        symbol whose reduced value is zero at this point cannot.
        '''
        W = self._inv_herm_mult
        kernel = coefficients.nullspace() if coefficients.rows else [
            sympy.eye(self.r).col(j) for j in range(self.r)]
        missing = len(kernel)

        candidates = []
        for i, variable in enumerate(self._acted):
            if variable in known_values or variable not in allowed:
                continue
            moved = any(sum(W[j, i] * direction[j] for j in range(self.r)) != 0
                        for direction in kernel)
            needed = [j for j in range(len(self._invariants)) if W[self.r + j, i] != 0]
            usable = all(invariants[j] is not None and invariants[j] != 0 for j in needed)
            if moved and usable:
                candidates.append(variable)

        given = ', '.join(map(str, known_values))
        if not known_values:
            opening = 'No known values were supplied, and {} {} needed.'.format(
                missing, 'is' if missing == 1 else 'are')
        else:
            opening = '{} {} not determine the original system: {} more value{} {} needed.'.format(
                given, 'does' if len(known_values) == 1 else 'do',
                missing, '' if missing == 1 else 's', 'is' if missing == 1 else 'are')

        lines = [opening]
        if missing == 1 and known_values:
            lines.append('The rescaling {} leaves {} unchanged.'.format(
                self._describe_rescaling(kernel[0]), given))
        # The family is as wide as what is still free, which is `missing` and not always
        # `r`: a reduction that keeps some of its auxiliaries has already pinned those
        # directions, and naming the full r would overstate what is undetermined.
        lines.append('The reduced system is shared by an entire {}-parameter family of '
                     'original systems, and this does not choose between them.'.format(
                         missing))
        if len(candidates) < missing:
            # Nothing that may be known here can pin what is left.  In a series that
            # means the remaining freedom moves only things that vary, and a parameter
            # cannot fix those; a list of candidates would be empty or too short, and
            # offering it would send the caller looking for a value that does not exist.
            restricted = set(allowed) != set(self._acted)
            lines.append(
                '{} that may be known here {} it.'.format(
                    'Nothing' if not candidates else 'Only {}'.format(
                        ', '.join(map(str, candidates))),
                    'fixes' if not candidates else 'can help fix'))
            if restricted:
                lines.append(
                    'A series accepts only parameters, and what is still free rescales '
                    'only quantities that vary.  Compute the auxiliaries at one point '
                    'with auxiliaries_from(), where a value of any symbol may be given, '
                    'and pass them as auxiliaries=.')
        elif missing == 1:
            lines.append('Supply the value of one of: {}.'.format(
                ', '.join(map(str, candidates))))
        else:
            lines.append('Supply values for {} of: {}.  Not every choice works; if yours '
                         'does not, this message will say what is still free.'.format(
                             missing, ', '.join(map(str, candidates))))
        return '\n'.join(lines)

    def _describe_rescaling(self, direction):
        '''Render one kernel direction as the rescaling of original symbols it induces.'''
        W = self._inv_herm_mult
        by_power = {}
        for i, variable in enumerate(self._acted):
            power = sum(W[j, i] * direction[j] for j in range(self.r))
            if power != 0:
                by_power.setdefault(power, []).append(str(variable))
        parts = []
        for power in sorted(by_power, key=lambda p: (-sympy.sign(p), abs(p))):
            factor = 'lambda' if abs(power) == 1 else 'lambda^{}'.format(abs(power))
            parts.append('{} by {}'.format(', '.join(by_power[power]),
                                           factor if power > 0 else '1/' + factor))
        return ' and '.join(parts)
