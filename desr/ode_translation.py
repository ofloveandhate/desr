
import collections
import copy
import enum

import sympy

from desr.matrix_normal_forms import normal_hnf_col, normal_hnf_row, is_hnf_col
from desr.ode_system import ODESystem
from desr.sympy_helper import (is_monomial, monomial_to_powers, sympify_expression,
                               to_symbol)
from desr.tex_tools import matrix_to_tex


class ReductionScheme(str, enum.Enum):
    '''
    Which of the three reductions a system was put through.

    The scheme decides how many symbols the reduced system has, whether it carries
    auxiliaries, and therefore what has to be known to translate values back.  It
    is recorded rather than inferred: inferring it is only correct when
    :meth:`~desr.ode_translation.ODETranslator.translate` did the choosing, and calling
    :meth:`~desr.ode_translation.ODETranslator.translate_general` on a system that
    `translate` would have handed to another scheme is perfectly legal.

    A member is a :class:`str`, so ``scheme == 'general'`` holds and a plain string may be
    passed wherever one of these is expected.

    >>> ReductionScheme.GENERAL
    ReductionScheme.GENERAL
    >>> ReductionScheme.GENERAL == 'general'
    True
    >>> print(ReductionScheme.GENERAL)
    general
    '''

    #: The parameter scheme: the reduced system has :math:`n - r` symbols and no
    #: auxiliaries.  Every initial condition carries over to it.
    PARAMETER = 'parameter'

    #: The dependent-variable scheme, where the scaling action ignores the independent
    #: variable.  The reduced system has :math:`n` variables.
    DEP_VAR = 'dep_var'

    #: The general scheme, which always applies.  :math:`n + 1` variables with the
    #: auxiliaries, :math:`n - r + 1` without.
    GENERAL = 'general'

    def __str__(self):
        # Spelled out so that the printed form is the same on every Python version: the
        # `str` mixin's __str__ and __format__ have changed between releases.
        return self.value

    def __repr__(self):
        # `<ReductionScheme.GENERAL: 'general'>` is the default and reads badly in docs and
        # in error messages, which is where this mostly appears.
        return '{}.{}'.format(type(self).__name__, self.name)

#: The names a reduction may be asked to give the symbols it creates.  A naming scheme is a
#: dict over these keys; every key is optional, and an absent one takes its value from
#: :data:`DEFAULT_NAMING_SCHEME`, the same for every reduction scheme.  The categories are
#: the kinds of column a multiplier has: an invariant that is a monomial in the parameters
#: alone (``parameters``), the one that becomes the clock (``independent``), the ones that
#: involve a variable (``dependents``), and the auxiliaries, split the same way between
#: those in the parameters alone (``parameter_auxiliaries``) and those that involve a
#: variable (``auxiliaries``).  A reduction may have none of some kinds -- there may be no
#: parameter invariants, and the clock may be entangled with a dependent variable, as in
#: Hubert & Labahn 6.6 where `t z1^3` is an invariant -- and the names for them go unused.
#:
#: ``definitions`` is a suffix rather than a name: an abbreviation of the original system is
#: stated again in the reduction's units under its own name with the suffix added, so
#: ``Cdk`` becomes ``Cdk_tilde``, typeset :math:`\widetilde{Cdk}`.
#:
#: The last key is not a name but a switch.  An invariant that is one of the original
#: symbols -- a dimensionless parameter, every symbol of a system with no scaling
#: symmetry -- keeps that symbol's name, because nothing happened to it.
#: ``rename_unchanged_symbols`` set to :const:`True` gives it a generated name like any
#: other.  The clock is not one of these: it keeps its name exactly while it still
#: denotes the original clock, under every scheme and whatever the switch says.
NAMING_SCHEME_KEYS = ('parameters', 'independent', 'dependents', 'parameter_auxiliaries',
                      'auxiliaries', 'definitions', 'rename_unchanged_symbols')

#: The keys whose value is a pattern, to which a reduction appends an index.  No two of
#: them may share a pattern, since two kinds counted from 1 under one pattern would both
#: make its first name.
_PATTERN_KEYS = ('parameters', 'dependents', 'parameter_auxiliaries', 'auxiliaries')

#: The names a reduction gives what it creates, the same under every reduction scheme, so
#: that a column operation which moves a system from one scheme to another renames only
#: the columns it changes and the count of their kind.  Greek, because every one of them is a quantity of the reduced
#: system and none of the original: :math:`\kappa_i` and :math:`\nu_i` for the invariants
#: in the parameters alone and those involving a variable, :math:`\mu_i` and :math:`\xi_i`
#: for the auxiliaries split the same way, and :math:`\tau` for a clock the reduction
#: rescales.  A clock it leaves alone keeps its own name; see
#: :meth:`ODETranslator._clock_name_for`.  Set ``independent`` explicitly and it names the
#: clock whatever the clock denotes.
DEFAULT_NAMING_SCHEME = {'parameters': 'kappa', 'independent': 'tau', 'dependents': 'nu',
                         'parameter_auxiliaries': 'mu', 'auxiliaries': 'xi',
                         'definitions': '_tilde', 'rename_unchanged_symbols': False}


RoundTripSymbols = collections.namedtuple('RoundTripSymbols', ['original', 'reduced'])
RoundTripSymbols.__doc__ = '''
What :meth:`ODETranslator.symbols_that_must_not_be_zero` gives for the round trip: the
symbols each side needs, ``original`` and ``reduced``, kept apart.  Two tuples, since the
two sides can spell a symbol alike and mean different quantities -- a name given in the
naming scheme is the caller's to choose -- so one list of both could not say which side
an entry belongs to.  A tuple, so ``original, reduced = ...`` unpacks it.
'''
RoundTripSymbols.original.__doc__ = 'The original symbols, in the system\'s order.'
RoundTripSymbols.reduced.__doc__ = 'The reduced symbols, in column order.'


def _normalise_naming_scheme(naming_scheme):
    '''
    Validate a naming scheme and return it as a dict, which may be partial.

    Args:
        naming_scheme (dict): A dict over some of :data:`NAMING_SCHEME_KEYS`.  :const:`None`
            means "no preferences", and gives an empty dict.

    Returns:
        dict: The scheme, copied, with only the keys the caller actually set.

    A tuple is refused.  Until 2.0 the scheme was a positional triple whose order followed
    the symbol order; the symbol order changed, which would have silently re-pointed
    every entry, so the positional form is gone rather than quietly re-read:

    >>> _normalise_naming_scheme(('tau', 'nu', 'kappa'))
    Traceback (most recent call last):
        ...
    ValueError: A naming scheme is a dict, not a tuple.  Write {'independent': 'tau', 'dependents': 'nu', 'parameters': 'kappa'} -- the keys are parameters, independent, dependents, parameter_auxiliaries, auxiliaries, definitions, rename_unchanged_symbols, and any you leave out take their default.

    >>> _normalise_naming_scheme({'independent': 'tau', 'dependents': ['u', 'v']}) == {
    ...     'independent': 'tau', 'dependents': ['u', 'v']}
    True

    >>> _normalise_naming_scheme(None)
    {}

    >>> _normalise_naming_scheme({'indep': 'tau'})
    Traceback (most recent call last):
        ...
    ValueError: Unknown naming scheme key 'indep'.  The keys are parameters, independent, dependents, parameter_auxiliaries, auxiliaries, definitions, rename_unchanged_symbols.

    The switch is a switch, and a name given in its place is refused:

    >>> _normalise_naming_scheme({'rename_unchanged_symbols': 'kappa'})
    Traceback (most recent call last):
        ...
    ValueError: The naming scheme's 'rename_unchanged_symbols' is True or False, not a name.  Got a str.

    Two kinds given one pattern would both be counted from 1 under it, so the pattern is
    refused rather than its names, which would only show up as a repeat later.  The
    defaults count, since a key left out takes its default:

    >>> _normalise_naming_scheme({'auxiliaries': 'kappa'})
    Traceback (most recent call last):
        ...
    ValueError: The naming scheme gives the pattern 'kappa' to both 'parameters' and 'auxiliaries', so both would be numbered kappa_1, kappa_2, ...  Give each its own pattern.
    '''
    if naming_scheme is None:
        return {}

    if isinstance(naming_scheme, (tuple, list)):
        raise ValueError(
            "A naming scheme is a dict, not a {}.  Write {{'independent': 'tau', "
            "'dependents': 'nu', 'parameters': 'kappa'}} -- the keys are {}, and any you "
            "leave out take their default.".format(type(naming_scheme).__name__,
                                                   ', '.join(NAMING_SCHEME_KEYS)))

    if not isinstance(naming_scheme, dict):
        raise ValueError('A naming scheme is a dict over the keys {}.  Got a {}.'.format(
            ', '.join(NAMING_SCHEME_KEYS), type(naming_scheme).__name__))

    for key in naming_scheme:
        if key not in NAMING_SCHEME_KEYS:
            raise ValueError("Unknown naming scheme key {!r}.  The keys are {}.".format(
                key, ', '.join(NAMING_SCHEME_KEYS)))

    for key in ('parameters', 'parameter_auxiliaries', 'auxiliaries', 'definitions'):
        value = naming_scheme.get(key)
        if value is not None and not isinstance(value, str):
            raise ValueError(
                "The naming scheme's {!r} must be a single string, used as a pattern: the "
                "number of them is not known until the reduction runs.  Got a {}.".format(
                    key, type(value).__name__))

    # Every name the scheme gives has to read back as that one symbol: `2*u` would be a
    # clock spelt like an expression.
    independent = naming_scheme.get('independent')
    if independent is not None and not _is_a_name(independent):
        raise ValueError(
            "The naming scheme's 'independent' names the reduced clock, and {!r} is not a "
            "name.".format(str(independent)))
    dependents = naming_scheme.get('dependents')
    if dependents is not None and not isinstance(dependents, str):
        not_names = [str(name) for name in dependents if not _is_a_name(name)]
        if not_names:
            raise ValueError(
                "The naming scheme's 'dependents' names the dependent variables, and {} "
                "{} not a name.".format(', '.join(map(repr, not_names)),
                                        'is' if len(not_names) == 1 else 'are'))
    for key in _PATTERN_KEYS:
        pattern = naming_scheme.get(key)
        if isinstance(pattern, str):
            stem = pattern if pattern.endswith('_') else pattern + '_'
            if not _is_a_name(stem + '1'):
                raise ValueError(
                    "The naming scheme's {!r} is a pattern for names, and {!r} gives {}, "
                    "which is not a name.".format(key, pattern, stem + '1'))
    suffix = naming_scheme.get('definitions')
    if suffix is not None and not _is_a_name('w' + suffix):
        raise ValueError(
            "The naming scheme's 'definitions' is a suffix for names, and {!r} gives w{}, "
            "which is not a name.".format(suffix, suffix))

    switch = naming_scheme.get('rename_unchanged_symbols')
    if switch is not None and not isinstance(switch, bool):
        raise ValueError(
            "The naming scheme's 'rename_unchanged_symbols' is True or False, not a name.  "
            "Got a {}.".format(type(switch).__name__))

    # By the stem a pattern is numbered under: `k` and `k_` both give `k_0`.
    resolved = dict(DEFAULT_NAMING_SCHEME, **naming_scheme)
    owners = {}
    for key in _PATTERN_KEYS:
        pattern = resolved[key]
        if not isinstance(pattern, str):
            continue
        stem = pattern if pattern.endswith('_') else pattern + '_'
        if stem in owners:
            raise ValueError(
                "The naming scheme gives the pattern {!r} to both {!r} and {!r}, so both "
                "would be numbered {}1, {}2, ...  Give each its own pattern.".format(
                    pattern, owners[stem], key, stem, stem))
        owners[stem] = key

    return dict(naming_scheme)


def _is_a_name(value):
    '''
    Whether `value` reads, by the library's own convention, as one symbol of that name.

    :rtype: bool
    '''
    if isinstance(value, sympy.Symbol):
        return True
    try:
        parsed = sympify_expression(str(value))
    except (sympy.SympifyError, SyntaxError, TypeError, ValueError):
        return False
    return isinstance(parsed, sympy.Symbol) and str(parsed) == str(value)


def _new_symbols(pattern, count, start_at):
    '''
    `count` symbols named `pattern` with consecutive indices appended, counting from `start_at`.

    The index is a subscript, written with its underscore, so that a generated name is
    typeset as one: the pattern ``kappa`` gives ``kappa_1, kappa_2, ...``.  A pattern that
    already ends in an underscore, such as ``c_``, gives ``c_1, ...``.
    '''
    stem = pattern if pattern.endswith('_') else pattern + '_'
    return [sympy.Symbol('{}{}'.format(stem, i + start_at)) for i in range(count)]


def _names_for(pattern, count, start_at, what):
    '''
    Turn one entry of a naming scheme into exactly `count` symbols.

    A string is a pattern and gets indices appended.  A list or tuple is taken literally, and
    must have exactly the right length -- that is the one thing a caller can get wrong here
    without the mistake showing up until much later.

    Args:
        pattern: A string pattern, or an explicit sequence of names.
        count (int): How many symbols are needed.
        start_at (int): Where appended indices begin.
        what (str): What is being named, for the error message.

    Returns:
        list of sympy.Symbol
    '''
    if isinstance(pattern, str):
        return _new_symbols(pattern, count, start_at)

    names = list(pattern)
    if len(names) != count:
        raise ValueError(
            'The naming scheme gives {} names for the {}, but this reduction has {} of '
            'them: {}.'.format(len(names), what, count, names))
    # sympy.Symbol rather than sympify: sympifying a name like 'S' or 'E' would resolve to a
    # sympy singleton instead of a symbol of that name.
    return [name if isinstance(name, sympy.Symbol) else sympy.Symbol(str(name))
            for name in names]


def _classify_reduced_derivatives(names, monomials, rates, dynamic):
    '''
    Replace the rate of every parameter-monomial with :const:`None`, so the reduced system
    records it as a parameter rather than as a dependent whose equation says zero.

    A column whose monomial involves none of the original system's *variables* -- its
    independent variable and its dependents -- is a monomial in the parameters alone.  It
    cannot vary under any trajectory, so it is a parameter of the reduced system, and
    storing it as `dy/dt = 0` would assert the different and false thing: that it happens
    to stay constant along the solution.

    This applies to both blocks of the Hermite multiplier.  An auxiliary that is a monomial
    in the parameters is a parameter too -- auxiliary-ness is about being free to choose a
    value, not about whether the value varies.

    Args:
        names (iter of sympy.Symbol): The reduced system's symbols, in order.
        monomials (iter of sympy.Expr): What each one denotes, in the same order.
        rates (iter of sympy.Expr): The computed rate of each, in the same order.
        dynamic (set of sympy.Symbol): The original system's variables.

    Returns:
        list: The rates, with :const:`None` wherever the symbol is a parameter.
    '''
    classified = []
    for name, monomial, rate in zip(names, monomials, rates):
        if monomial.free_symbols & dynamic:
            classified.append(rate)
            continue
        # Proved, and worth failing loudly on: a monomial in the parameters alone has no
        # time dependence, so its computed rate must already be zero.  A nonzero one here
        # would mean the monomial and the rate disagree about what this symbol is.
        if rate != 0:
            raise AssertionError(
                '{} = {} involves no variable of the original system, so it cannot change, '
                'but its computed rate is {}'.format(name, monomial, rate))
        classified.append(None)
    return classified


def _parameter_columns(block, moving_rows):
    '''
    The columns of `block` whose monomial is built from the parameters alone: zero on
    every row belonging to a variable that moves.

    Takes the matrix rather than a system, because the dependent-variable scheme asks the
    same question of a *deflated* multiplier whose rows are the symbols other than the
    independent variable, and one answer in two orientations is how pairing bugs start.

    Args:
        block (sympy.Matrix): A block of a Hermite multiplier, rows indexed by the symbols
            the block is written in.
        moving_rows (iter of int): The rows of the variables that move.

    Returns:
        list of int
    '''
    moving_rows = list(moving_rows)
    return [column for column in range(block.shape[1])
            if all(block[row, column] == 0 for row in moving_rows)]


def _pinned_by(inverse, symbols, normalised_columns):
    '''
    The symbols that setting `normalised_columns` to 1 determines, and the 1 they take.

    `inverse` writes every symbol as a monomial in the reduced ones -- row the reduced
    index, column the symbol -- so a symbol is pinned exactly when its exponent on every
    row that is *not* being set to 1 is zero.  What is left is a product of 1s, which is
    why the value is always 1 and never some other number.

    Args:
        inverse (sympy.Matrix): The inverse Hermite multiplier, ``[reduced, symbol]``.
        symbols (iter of sympy.Symbol): The symbols the columns stand for.
        normalised_columns (iter of int): The reduced indices being set to 1.

    Returns:
        dict: ``{symbol: 1}``
    '''
    normalised_columns = set(normalised_columns)
    kept = [row for row in range(inverse.shape[0]) if row not in normalised_columns]
    return {symbol: sympy.Integer(1)
            for column, symbol in enumerate(symbols)
            if all(inverse[row, column] == 0 for row in kept)}


def _rename_indep_var(system, new_name):
    '''
    Rename a reduced system's independent variable, or leave it alone if `new_name` is None.

    The name is chosen by :meth:`ODETranslator._clock_name_for`, which gives :const:`None`
    -- keep the clock as it is -- for every reduction whose clock still denotes the
    system's own independent variable, and `tau` for one that has
    identified an invariant with it and so integrates against a rescaled time.  A caller
    who sets `independent` overrides both.

    Args:
        system (ODESystem): The reduced system.
        new_name: The name to give the independent variable, or :const:`None` to keep it.

    :rtype: ODESystem
    '''
    new_clock = sympy.Symbol(str(new_name)) if new_name is not None else None
    if new_clock is None or new_clock == system.independent_variable:
        return system
    # The name comes from the naming scheme, so a clash is the naming scheme's, and is
    # refused as every other reduction refuses one name for two symbols.
    ODETranslator._refuse_repeated_names(
        [new_clock if symbol == system.independent_variable else symbol
         for symbol in system.symbols])
    return system.subs({system.independent_variable: new_clock})


def _rates_of_change(system):
    '''
    The rate of change of every symbol of a system, in symbol order, with a parameter's
    absent equation read as zero.

    The scaling formulas want one entry per column of the scaling matrix, and a parameter
    does not change.  :attr:`~desr.ode_system.ODESystem.derivatives` reports :const:`None`
    for a parameter, because a parameter has no equation -- a distinction that matters to
    anyone reading the system and not at all to the quadrature.  It is flattened here, and
    nowhere else, so that "has no equation" and "has the equation zero" stay distinct
    everywhere a human can see them.

    Args:
        system (ODESystem): The system being reduced.

    Returns:
        list: One expression per symbol of ``system``.
    '''
    return [sympy.sympify(0) if deriv is None else deriv for deriv in system.derivatives]


def _scaled_rates(variables, factors, divide_by=None):
    '''
    Multiply each new symbol by its rate factor, elementwise.

    Args:
        variables (list of sympy.Symbol): The new symbols, one per column of ``factors``.
        factors (sympy.Matrix): A row of rate factors.
        divide_by: Optional expression to divide the result through by.

    Returns:
        list: One derivative per symbol, empty when there are no symbols.

    A reduction can legitimately produce no invariants, or no auxiliaries.  ``dz/dt = z``
    is the smallest example: it reduces completely, leaving only the independent variable
    and one auxiliary.  sympy builds a 0x0 matrix from the empty list and then refuses to
    multiply it elementwise against the 1x0 row of factors, so the empty case is taken
    here rather than left to raise.
    '''
    if not variables:
        return []
    scaled = sympy.Matrix(variables).T.multiply_elementwise(factors)
    if divide_by is not None:
        scaled = scaled / divide_by
    return list(scaled)


def _int_inv(matrix_):
    ''' Given an integer matrix, return the inverse, ensuring we do it right in the integers

    >>> matrix_ = sympy.Matrix([[5, 2, -2],
    ...                         [-7, -3, 3],
    ...                         [17, 8, -7]])
    >>> _int_inv(matrix_)
    Matrix([
    [ 3, 2, 0],
    [-2, 1, 1],
    [ 5, 6, 1]])
    '''
    if abs(matrix_.det()) != 1:
        raise ValueError('Nonunimodular matrix with det {} cannot be inverted over the integers.'.format(matrix_.det()))
    sympy_inverse = sympy.Matrix(matrix_).inv()
    return sympy_inverse

def _with_independent_column(scaling_matrix, hermite_multiplier, index):
    '''
    A scaling written without the independent variable, with its column put back.

    A scaling that does not act on the independent variable has a zero column there, and
    Hubert & Labahn write such a one over the other symbols only.  The column is
    inserted, and the independent variable becomes an invariant in its own right: a unit
    column of the multiplier, placed first among the invariants.  The other columns keep
    their entries, with a zero in the new row, so the dependent-variable multiplier of
    the result is the short scaling's own multiplier, and the two choose the same
    auxiliaries and invariants.

    Returns:
        tuple: the full scaling matrix and the full multiplier.
    '''
    short = ODETranslator._from_matrix(scaling_matrix, hermite_multiplier=hermite_multiplier)
    rows, columns = scaling_matrix.shape
    full_matrix = scaling_matrix.col_insert(index, sympy.zeros(rows, 1))
    multiplier = short.herm_mult.row_insert(index, sympy.zeros(1, columns))
    unit_column = sympy.zeros(columns + 1, 1)
    unit_column[index] = 1
    return full_matrix, multiplier.col_insert(rows, unit_column)


class ODETranslator(object):
    '''
    The reduction of one system by its scaling symmetries.

    Built from the system it reduces, of which it keeps a copy: change the system
    afterwards and build a new translator.  The key data are
    :attr:`~desr.ode_translation.ODETranslator.scaling_matrix` and
    :attr:`~desr.ode_translation.ODETranslator.herm_mult`, which together with the
    system's symbol order contain everything the reduction needs.  No method takes a
    system: each one reports on, or reduces, the one this translator was built for.

    Args:
        system (ODESystem): The system to reduce.
        scaling_matrix (sympy.Matrix, optional): The scaling to reduce by, one row per
            scaling symmetry and one column per symbol of `system`, in its order.  Left
            out, it is :meth:`~desr.ode_system.ODESystem.maximal_scaling_matrix`.  A
            matrix one column short is taken to be written without the independent
            variable, as Hubert & Labahn write a scaling that leaves it alone, and the
            zero column is put back.
        hermite_multiplier (sympy.Matrix, optional): User-defined Hermite multiplier, that puts
            :attr:`~desr.ode_translation.ODETranslator.scaling_matrix` into
            column Hermite normal form.
            If not given, the normal Hermite multiplier will be calculated.
        naming_scheme (dict): What to call the symbols the reduction creates.  Every key is
            optional; one left out takes its value from :data:`DEFAULT_NAMING_SCHEME`, the
            same under every reduction scheme.

            - `'independent'`: the name of a clock the reduction rescales, `tau` by
              default.  A clock that still denotes the system's own keeps its name.
              Setting this names the clock whatever it denotes.
            - `'dependents'`: the invariants that involve a variable, `nu`.  Either a
              pattern, to which indices are appended, or an explicit list of names, which
              must have exactly one entry for each such invariant -- under the parameter
              scheme, one for each dependent variable.
            - `'parameters'`: the invariants in the parameters alone, `kappa`.  How many
              there will be is not known until the reduction runs, so this must be a single
              string rather than a list.
            - `'parameter_auxiliaries'`: the auxiliaries in the parameters alone, `mu`.  A
              reduction normalises them by default, and they are the units its values are
              measured in.  A single string.
            - `'auxiliaries'`: the other auxiliaries, those that involve a variable, `xi`.
              A single string.
            - `'definitions'`: the suffix on a reduced abbreviation, `_tilde`.
            - `'rename_unchanged_symbols'`: :const:`False` by default.  An invariant that is
              one of the original symbols -- a dimensionless parameter -- keeps that
              symbol's name, since the reduction did nothing to it.  :const:`True` gives it
              a generated name like any other invariant.  An auxiliary is given a new name
              either way, and so is anything an explicit list of names covers.  The clock
              is not affected: it keeps its name while it still denotes the original.

            Each pattern is numbered on its own, by what its columns are under the
            default reduction; see :meth:`_names_by_column`.  No two patterns may be the
            same.  A positional tuple is refused; see :func:`_normalise_naming_scheme`.
        new_indices_start_at (int): Where the indices for the new symbols start.  Default
            is 1, as a paper counts: :math:`\\kappa_1, \\kappa_2, \\ldots`.  Applies to every
            numbered name the reduction makes: the parameters, the auxiliaries, and the
            dependents unless the naming scheme gives them as a list.  An index is a count
            within a kind, not a column number; :meth:`column_of` gives the column.

    A user-defined Hermite multiplier must be unimodular.  Then every invariant is a product
    of integer powers of its invariant columns, and the reduction and its reverse are
    rational.  A multiplier that is not -- here with its third column doubled, so the
    determinant is doubled too -- is refused at once, rather than failing later when
    its inverse is first needed:

    >>> system = ODESystem(equations=['dn/dt = r*n*(1 - n/K) - h'])
    >>> multiplier = ODETranslator(system).herm_mult
    >>> multiplier[:, 2] = 2 * multiplier[:, 2]
    >>> ODETranslator(system, hermite_multiplier=multiplier)
    Traceback (most recent call last):
        ...
    ValueError: The Hermite multiplier has determinant 2, so it is not unimodular.  Some invariants are then not products of integer powers of its invariant columns, and reversing the reduction would need roots of degree 2.  Choose invariants from which every invariant can be built with integer powers; see extend_from_invariants.
    '''
    def __init__(self, system, scaling_matrix=None, hermite_multiplier=None,
                 naming_scheme=None, new_indices_start_at=1):
        if not isinstance(system, ODESystem):
            raise TypeError(
                'An ODETranslator is built from the system it reduces: '
                'ODETranslator(system), or ODETranslator(system, scaling_matrix=A) for a '
                'scaling of your own.  It was given {}.'.format(type(system).__name__))
        # The reduction works on the system with its abbreviations written out, each
        # defined parameter held by its definition.  The system as written is kept too, so
        # the reduced system can state the definitions again in its own symbols.
        as_written = system
        system = system._for_reduction()
        symbols = tuple(system.symbols)
        if scaling_matrix is None:
            scaling_matrix = system.maximal_scaling_matrix()
        else:
            scaling_matrix = sympy.Matrix(scaling_matrix)
        if scaling_matrix.cols == len(symbols) - 1 and hermite_multiplier is not None \
                and sympy.Matrix(hermite_multiplier).shape != (scaling_matrix.cols,) * 2:
            raise ValueError(
                'The scaling matrix is written without the independent variable, with {} '
                'columns, so its Hermite multiplier is {} by {} as well; this one is {} by '
                '{}.'.format(scaling_matrix.cols, scaling_matrix.cols, scaling_matrix.cols,
                             *sympy.Matrix(hermite_multiplier).shape))
        if scaling_matrix.cols == len(symbols) - 1:
            # A scaling written over the symbols other than the independent variable, as
            # Hubert & Labahn write one that leaves the clock alone.  It is the same
            # scaling as the one with a zero column there.
            scaling_matrix, hermite_multiplier = _with_independent_column(
                scaling_matrix, hermite_multiplier, system.independent_variable_index)
        elif scaling_matrix.cols != len(symbols):
            raise ValueError(
                'The scaling matrix has {} columns and the system has {} symbols.  It '
                'needs one column for each symbol, or one for each symbol other than the '
                'independent variable.'.format(scaling_matrix.cols, len(symbols)))
        self._setup(scaling_matrix, symbols, hermite_multiplier, naming_scheme,
                    new_indices_start_at, system)
        self._as_written = as_written.copy() if as_written.definitions else None

    @classmethod
    def _from_matrix(cls, scaling_matrix, symbols_domain=None, hermite_multiplier=None,
                     naming_scheme=None, new_indices_start_at=1):
        '''
        A translator of a bare scaling matrix, holding no system.

        For the library's own use: the dependent-variable scheme works with a deflated
        scaling that has no system of its own.  Everything public is built from a system.
        '''
        translator = cls.__new__(cls)
        translator._setup(scaling_matrix, symbols_domain, hermite_multiplier,
                          naming_scheme, new_indices_start_at, None)
        return translator

    def _setup(self, scaling_matrix, symbols_domain, hermite_multiplier, naming_scheme,
               new_indices_start_at, system):
        scaling_matrix = scaling_matrix.copy()

        self._scaling_matrix = scaling_matrix
        self._symbols_domain = symbols_domain
        # A copy, because the scaling matrix and the multiplier describe the system as it
        # was at this moment.  Editing a system after building its translator and expecting
        # the translator to follow is a way to get a confidently wrong answer -- reordering
        # alone re-points every column.  Build the translator last, or build a new one.
        self._system = None if system is None else system.copy()
        # The system as its author wrote it, when that differs: set by __init__ for a
        # system with definitions.
        self._as_written = None
        self._new_indices_start_at = new_indices_start_at
        self.set_naming_scheme(naming_scheme)

        if (symbols_domain is not None) and (self.n != len(self.symbols_domain)):
            raise ValueError('{} symbols given but we have {} symbols (columns) in the scaling matrix'.format(len(self.symbols_domain), self.n))

        # Hubert & Labahn assume a scaling matrix of full row rank from section 2.1 on:
        # it is what gives a unimodular multiplier with A*V = [H, 0] and H of full rank,
        # and so what makes the number of rows the number of scaling symmetries.  A zero
        # row, or a row that repeats or combines others, is a scaling parameter that adds
        # no scaling; counting it as a symmetry reduces by one that is not there, and the
        # reduced equations come out false.  A matrix with no rows passes -- its rank is
        # its row count -- and is what a system with no scaling symmetry has.
        rank = scaling_matrix.rank()
        if rank != scaling_matrix.rows:
            extra = scaling_matrix.rows - rank
            if rank == 0:
                remedy = ('It defines no scaling at all.  The scaling matrix of a system '
                          'with no scaling symmetry has no rows: sympy.zeros(0, {}).'
                          .format(scaling_matrix.cols))
            else:
                remedy = ('Supply {} independent row{} -- the nonzero rows of its row '
                          'Hermite normal form are such a set.'.format(
                              rank, '' if rank == 1 else 's'))
            raise ValueError(
                'The scaling matrix has {rows} row{s} but rank {rank}, and it must have '
                'full row rank: each row is taken as one scaling symmetry, and {extra} of '
                'these {adds} no scaling the others do not already give.  {remedy}  '
                'A translator built without a scaling matrix computes one of full row '
                'rank.'.format(
                    rows=scaling_matrix.rows, s='' if scaling_matrix.rows == 1 else 's',
                    rank=rank, extra=extra, adds='adds' if extra == 1 else 'add',
                    remedy=remedy))

        if hermite_multiplier is not None:
            determinant = hermite_multiplier.det()
            if abs(determinant) != 1:
                raise ValueError(
                    'The Hermite multiplier has determinant {d}, so it is not unimodular.  '
                    'Some invariants are then not products of integer powers of its invariant '
                    'columns, and reversing the reduction would need roots of degree {index}.  '
                    'Choose invariants from which every invariant can be built with integer '
                    'powers; see extend_from_invariants.'.format(
                        d=determinant, index=abs(determinant)))
            self._scaling_matrix_hnf = scaling_matrix * hermite_multiplier
            if not is_hnf_col(self._scaling_matrix_hnf):
                raise ValueError('{}.{}={} is not in HNF'.format(scaling_matrix,
                                 hermite_multiplier, self._scaling_matrix_hnf))
            self._herm_mult = hermite_multiplier
        else:
            self._scaling_matrix_hnf, self._herm_mult = normal_hnf_col(scaling_matrix)

        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def set_naming_scheme(self, naming_scheme):
        '''
        Set the naming scheme: what :meth:`translate` calls the symbols of the reduced system
        it makes.  The keys are those of the constructor's ``naming_scheme``.

        Only the keys given are stored, so :attr:`naming_scheme` shows what was set.  The
        rest take their values from :data:`DEFAULT_NAMING_SCHEME` when the reduction runs,
        the same under every reduction scheme.
        '''
        self._naming_scheme = _normalise_naming_scheme(naming_scheme)

    @property
    def naming_scheme(self):
        '''
        The naming scheme as set, holding only the keys that were given.

        :rtype: dict
        '''
        return dict(self._naming_scheme)

    def _resolved_naming_scheme(self):
        '''
        The naming scheme with unset keys filled in from :data:`DEFAULT_NAMING_SCHEME`.

        :rtype: dict
        '''
        resolved = dict(DEFAULT_NAMING_SCHEME)
        resolved.update(self._naming_scheme)
        return resolved

    def _keeps_unchanged_names(self):
        '''
        Whether an invariant that is one of the original symbols keeps that symbol's name.

        It does unless the naming scheme sets ``rename_unchanged_symbols``.  The default is
        the same under every reduction scheme, so no scheme's defaults need consulting.

        :rtype: bool
        '''
        return not self._naming_scheme.get('rename_unchanged_symbols', False)

    def _clock_monomial(self, system, identified, clock_auxiliaries=()):
        '''
        What the reduced system's independent variable denotes.

        The system's own clock, unless a column has been identified with it; then it is
        that column's monomial, which is the quantity the reduced system now integrates
        against.  Either block can hold such a column -- an invariant like
        :math:`k_{23} t` once :math:`k_{23}` is pinned, or an auxiliary that is the clock
        outright -- so both are asked, invariants first.

        The monomial is the one **before** the normalisation was substituted into it.
        That is the point: :math:`k_{23} t` is what the clock denotes, and reporting the
        :math:`t` it becomes under the chosen units would lose the only thing that
        distinguishes the two.

        Args:
            system (ODESystem): The system being reduced.
            identified (iter of int): Identified invariant columns.
            clock_auxiliaries (iter of int): Identified auxiliary columns.

        :rtype: sympy.Expr
        '''
        identified, clock_auxiliaries = set(identified), set(clock_auxiliaries)
        # Against `system.symbols`, the symbols the clock is written in.
        if identified:
            return list(scale_action(system.symbols, self.herm_mult_n))[min(identified)]
        if clock_auxiliaries:
            return list(scale_action(system.symbols,
                                     self.herm_mult_i))[min(clock_auxiliaries)]
        return system.independent_variable

    def _clock_name_for(self, system, identified, clock_auxiliaries=()):
        '''
        What a reduction calls its independent variable.

        The reduced system keeps the name `t` exactly when its clock still denotes `t`,
        so the test is on the denotation and not on whether an identification happened.
        Those differ.  The column identified with the clock may be `t` itself -- an
        auxiliary such as the one ``dz/dt = c*z**3`` has, or the invariant `t` when the
        general scheme reduces a system whose scaling leaves the clock alone -- and then
        identifying it changes no denotation.  Or it may be a rescaled time, an invariant
        :math:`k_{23} t` or an auxiliary :math:`t/p`, and then the clock is renamed.  One
        test covers both blocks and both cases.

        Otherwise the clock is a rescaled time and takes the default ``independent`` name,
        `tau`.  The dependent-variable scheme identifies nothing in either block, so it
        always keeps the clock.  The parameter scheme asks :meth:`_parameter_scheme_clock`,
        which applies the same test to its clock column.

        A caller who set `independent` gets what they set, including an explicit
        :const:`None` to keep the system's own clock whatever it comes to denote.

        Args:
            system (ODESystem): The system being reduced.
            identified (iter of int): Identified invariant columns, as
                :meth:`_dropped_columns` reports them.
            clock_auxiliaries (iter of int): Identified auxiliary columns, likewise.

        Returns:
            The name to give the reduced clock, or :const:`None` to leave it alone.
        '''
        if 'independent' in self._naming_scheme:
            return self._naming_scheme['independent']
        monomial = self._clock_monomial(system, identified, clock_auxiliaries)
        return (None if monomial == system.independent_variable
                else DEFAULT_NAMING_SCHEME['independent'])

    def _reduced_clock(self, system, identified, clock_auxiliaries=()):
        '''
        The symbol the reduced system's independent variable has, as
        :meth:`_clock_name_for` decides it.

        Args:
            system (ODESystem): The system being reduced.
            identified (iter of int): As for :meth:`_clock_name_for`.
            clock_auxiliaries (iter of int): Likewise.

        :rtype: sympy.Symbol
        '''
        name = self._clock_name_for(system, identified, clock_auxiliaries)
        return system.independent_variable if name is None else to_symbol(name)

    def _parameter_scheme_clock(self, system):
        '''
        The symbol the parameter scheme's reduced system has for its clock.

        The rule is :meth:`_clock_name_for`'s, the one every scheme uses, applied to the
        column the parameter scheme takes as its clock: a clock that comes through as `t`
        is not rescaled and keeps its name, whatever ``rename_unchanged_symbols`` says,
        since that switch is about the invariants a scheme names and not about the clock.

        :rtype: sympy.Symbol
        '''
        # The columns of V_n run (parameter invariants, the clock, the dependents).
        clock_column = system.num_parameters - self.r
        name = self._clock_name_for(system, {clock_column})
        return system.independent_variable if name is None else to_symbol(name)

    def _blocks(self, system, scheme):
        '''
        The auxiliary and invariant monomials of the multiplier `scheme` reduces with: the
        deflated one of :meth:`_dep_var_blocks` for the dependent-variable scheme, the
        translator's own otherwise.

        Returns:
            tuple: ``(auxiliary monomials, invariant monomials)``, both lists.
        '''
        if scheme == ReductionScheme.DEP_VAR:
            return self._dep_var_blocks(system)
        return (list(scale_action(system.symbols, self.herm_mult_i)),
                list(scale_action(system.symbols, self.herm_mult_n)))

    def _clock_columns(self, system, scheme):
        '''
        The columns the **default** reduction under `scheme` takes as its clock, and what
        it calls the clock.

        Returns:
            tuple: ``(invariant columns, auxiliary columns, clock symbol)``; the columns
                are sets, at most one of them not empty.
        '''
        if scheme == ReductionScheme.PARAMETER:
            # The columns of V_n run (parameter invariants, the clock, the dependents).
            return ({system.num_parameters - self.r}, set(),
                    self._parameter_scheme_clock(system))
        _, invariants, auxiliaries = self._dropped_columns(system, scheme)
        return invariants, auxiliaries, self._reduced_clock(system, invariants, auxiliaries)

    def _names_by_column(self, system, scheme, include_auxiliaries=True,
                         normalise_parameters=True, rescale_clock=True):
        '''
        A name for every column of the multiplier `scheme` reduces with: the one place
        a reduction's names are made, which every reduction and every report reads.

        **A column is named by what it is under the default reduction** -- parameters
        normalised, clock rescaled -- so that no name changes when an option does.  An
        auxiliary in the parameters alone is ``parameter_auxiliaries`` (:math:`\\mu_i`), any
        other auxiliary ``auxiliaries`` (:math:`\\xi_i`); an invariant in the parameters
        alone is ``parameters`` (:math:`\\kappa_i`), any other ``dependents``
        (:math:`\\nu_i`); and the column the default reduction takes as its clock takes the
        clock's name.  Each kind is counted on its own, from ``new_indices_start_at``, in
        column order.  The clock's column uses up no number, nor does an invariant that is
        one of the original symbols and so keeps that symbol's name.  So the numbers have
        no gaps: a reduced system with :math:`\\nu_4` has :math:`\\nu_1` to :math:`\\nu_3`.

        A generated name says a quantity is new.  An invariant whose monomial is a single
        original symbol is not: the scaling leaves that symbol alone, and calling it
        `kappa_1` would report a change where there was none.  A dimensionless parameter
        is the common case, and every symbol of a system with no scaling symmetry the
        limiting one -- which is what makes reducing a reduced system change nothing.
        ``rename_unchanged_symbols`` gives these generated names too.  An auxiliary is
        always given a new name, even when its monomial is a single symbol, because no
        symbol of the original system is an auxiliary.

        The options say which reduction the names are for, and matter in one case only.
        A column the default reduction takes as the clock but this one keeps would share
        the clock's name with this reduction's clock when the two are spelled alike, which
        happens when the naming scheme's ``independent`` names the clock what the system
        calls it and ``rescale_clock=False`` keeps a rescaled clock :math:`k t`; that
        column takes the next number of its kind instead.  A column that is `t` itself
        is never kept: it is the clock under every option.

        Args:
            system (ODESystem): The system being reduced.
            scheme (ReductionScheme): The reduction scheme.  The dependent-variable scheme
                reduces with the deflated multiplier, so its blocks are those of
                :meth:`_dep_var_blocks`.
            include_auxiliaries, normalise_parameters, rescale_clock: The reduction's options.

        Returns:
            tuple: ``(auxiliary names, invariant names)``, two lists of sympy.Symbol, each
                as long as its block.
        '''
        naming = self._resolved_naming_scheme()
        start = self._new_indices_start_at
        keeps = self._keeps_unchanged_names()
        auxiliary_monomials, invariant_monomials = self._blocks(system, scheme)
        clock_invariants, clock_auxiliaries, clock = self._clock_columns(system, scheme)
        parameters = set(system.parameters)

        def in_parameters(monomial):
            return bool(monomial.free_symbols) and monomial.free_symbols <= parameters

        counters = {key: start for key in _PATTERN_KEYS}

        def numbered(key):
            name = _new_symbols(naming[key], 1, counters[key])[0]
            counters[key] += 1
            return name

        auxiliary_names = []
        for column, monomial in enumerate(auxiliary_monomials):
            if column in clock_auxiliaries:
                auxiliary_names.append(clock)
            elif in_parameters(monomial):
                auxiliary_names.append(numbered('parameter_auxiliaries'))
            else:
                auxiliary_names.append(numbered('auxiliaries'))

        # A list of names for the dependents is the caller's statement, taken as given,
        # one name per invariant that involves a variable.
        originals = set(system.symbols) - {system.independent_variable}
        listed = None
        if not isinstance(naming['dependents'], str):
            count = sum(1 for column, monomial in enumerate(invariant_monomials)
                        if column not in clock_invariants and not in_parameters(monomial))
            listed = iter(_names_for(naming['dependents'], count, start, 'dependents'))

        invariant_names = []
        for column, monomial in enumerate(invariant_monomials):
            if column in clock_invariants:
                invariant_names.append(clock)
            elif listed is not None and not in_parameters(monomial):
                invariant_names.append(next(listed))
            elif keeps and monomial in originals:
                # Nothing happened to it, so it is not renamed.
                invariant_names.append(monomial)
            elif in_parameters(monomial):
                invariant_names.append(numbered('parameters'))
            else:
                invariant_names.append(numbered('dependents'))

        if scheme == ReductionScheme.GENERAL and (
                not normalise_parameters or not rescale_clock or not include_auxiliaries):
            _, identified, identified_auxiliaries = self._dropped_columns(
                system, scheme, include_auxiliaries, normalise_parameters, rescale_clock)
            this_clock = self._reduced_clock(system, identified, identified_auxiliaries)
            for column in clock_auxiliaries - identified_auxiliaries:
                if auxiliary_names[column] == this_clock:
                    auxiliary_names[column] = numbered('auxiliaries')
            for column in clock_invariants - identified:
                if invariant_names[column] != this_clock:
                    continue
                if listed is not None:
                    # The list names the invariants that involve a variable, and this
                    # column is not one of them in the default reduction.
                    raise ValueError(
                        'This reduction keeps {} as a variable beside its clock {}, and '
                        'would have to call both {}: the naming scheme names that column '
                        "after the clock, and its 'dependents' is a list, which names only "
                        "the invariants that involve a variable.  Give 'dependents' as a "
                        'pattern, and the column takes the next name of that kind, or let '
                        'the reduction take the column as its clock.'.format(
                            invariant_monomials[column], this_clock, this_clock))
                invariant_names[column] = numbered('dependents')

        return auxiliary_names, invariant_names

    def __repr__(self):
        return 'A=\n{}\nV=\n{}\nW=\n{}'.format(self.scaling_matrix.__repr__(),
                                               self.herm_mult.__repr__(),
                                               self.inv_herm_mult.__repr__())

    def to_tex(self):
        '''
        Returns:
            str: The scaling matrix :math:`A`, the Hermite multiplier :math:`V` and :math:`W = V^{-1}`, in beautiful LaTeX.

        Hubert & Labahn's example 6.4, in the symbols :math:`(t, z_1, z_2)`:

        >>> system = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
        ...                                    'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        >>> print(ODETranslator(system).to_tex())
        A=
        0 & -1 & 1 \\\\
        V=
        0 & 1 & 0 \\\\
        -1 & 0 & 1 \\\\
        0 & 0 & 1 \\\\
        W=
        0 & -1 & 1 \\\\
        1 & 0 & 0 \\\\
        0 & 0 & 1 \\\\

        '''
        to_print = (self.scaling_matrix, self.herm_mult, self.inv_herm_mult)
        to_print = map(matrix_to_tex, to_print)
        return 'A=\n{}\nV=\n{}\nW=\n{}'.format(*to_print)

    @property
    def scaling_matrix(self):
        """
        Returns:
            sympy.Matrix: The scaling matrix that this translator corresponds to, often denoted :math:`A`.
        """
        return self._scaling_matrix

    @property
    def r(self):
        '''
        Returns: int: The dimension of the scaling action: :math:`r`.  In particular it is the number of rows of :attr:`~scaling_matrix`.
        '''
        return self._scaling_matrix.shape[0]

    @property
    def num_scaling_symmetries(self):
        '''
        :attr:`r`, spelled for reading rather than for writing on a blackboard.

        The papers call it :math:`r` and so does :attr:`r`; this is the same number
        under a name that says what it counts.

        Returns:
            int: the number of scaling symmetries the translator reduces by.  It is the
            number of rows of :attr:`scaling_matrix` and the number of auxiliaries the
            reduction makes.  A reduced system records the matrix as
            :attr:`~desr.ode_system.ODESystem.reduction_scaling_matrix`.  Its own
            :attr:`~desr.ode_system.ODESystem.num_scaling_symmetries` counts the
            symmetries the reduced system has.
        '''
        return self.r

    @property
    def n(self):
        '''
        Returns:
            int: The number of original symbols that the scaling action is acting on: :math:`n`.  In particular, it is the number of columns of :attr:`~scaling_matrix`.
        '''
        return self._scaling_matrix.shape[1]

    @property
    def herm_mult(self):
        '''
        Returns:
            sympy.Matrix: A column Hermite multiplier :math:`V` that puts the :attr:`~scaling_matrix` in column Hermite normal form.  That is: :math:`AV = H` is in column Hermite normal form.
        '''
        return self._herm_mult.copy()

    @property
    def herm_form(self):
        '''
        Returns:
            sympy.Matrix: The Hermite normal form of the scaling matrix: :math:`H = AV`.
        '''
        return self._scaling_matrix_hnf.copy()

    @property
    def herm_mult_i(self):
        '''
        Returns:
            sympy.Matrix: :math:`V_{\\mathfrak{i}}`: the first :math:`r` columns of :math:`V`. The columns represent the auxiliaries of the reduction.
        '''
        return self.herm_mult[:, :self.r]

    @property
    def herm_mult_n(self):
        '''
        Returns:
            sympy.Matrix: :math:`V_{\\mathfrak{n}}`: the last :math:`n-r` columns of the Hermite multiplier :math:`V``.  The columns represent the invariants of the scaling action.
        '''
        return self.herm_mult[:, self.r:]


    @property
    def inv_herm_mult(self):
        '''
        Returns:
            sympy.Matrix: The inverse of the Hermite multiplier :math:`W=V^{-1}`.
        '''
        if self._inv_herm_mult is None:
            self._inv_herm_mult = _int_inv(self._herm_mult)
        return self._inv_herm_mult.copy()

    @property
    def inv_herm_mult_u(self):
        '''
        Returns:
            sympy.Matrix: :math:`W_{\\mathfrak{u}}`: the first :math:`r` rows of :math:`W`.
        '''
        return self.inv_herm_mult[:self.r, :]

    @property
    def inv_herm_mult_d(self):
        """
        Returns:
            sympy.Matrix: :math:`W_{\\mathfrak{d}}`: the last :math:`n-r` rows of :math:`W`.
        """
        return self.inv_herm_mult[self.r:, :]


    def _clock_column_of_its_own(self):
        '''
        The column of the multiplier that is the independent variable alone, when there
        is one and no other column involves the variable; otherwise :const:`None`.

        The dependent-variable scheme needs exactly that to set the variable aside: it
        deletes the variable's row and every column with an entry in it, which leaves a
        square multiplier only when one column has an entry there, and loses nothing only
        when that column is the unit vector for the variable.  A column operation can
        break either, by building the variable into a second column (:math:`b t` beside
        :math:`t`) or by building something into the variable's own (:math:`b t`, or
        :math:`1/t`, in place of :math:`t`).

        Returns:
            int or None: The column's index.
        '''
        indep_var_index = self._own_system().independent_variable_index
        carrying = [column for column, entry in enumerate(self.herm_mult[indep_var_index, :])
                    if entry != 0]
        if len(carrying) != 1:
            return None
        column = carrying[0]
        unit = sympy.zeros(self.herm_mult.rows, 1)
        unit[indep_var_index] = 1
        return column if self.herm_mult[:, column] == unit else None

    def dep_var_herm_mult(self):
        '''
        Returns:
            sympy.Matrix: The Hermite multiplier :math:`V`, ignoring the independent variable.

        One column of :math:`V` must be the independent variable alone, and no other column
        may involve it, as for the normal Hermite multiplier of a system whose scaling
        leaves the variable alone: deleting the variable's row and that column then leaves
        a square result that has lost nothing.  A column operation can build the variable
        into a second column, or something else into the variable's own, and then there is
        no such deflation; it is refused, and :meth:`scheme` gives such a multiplier to the
        general scheme.

        Hubert & Labahn's example 6.4, whose scaling leaves the independent variable
        alone.  The symbols are :math:`(t, z_1, z_2)`, and :math:`t`'s row and column go:

        >>> system = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
        ...                                    'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        >>> translator = ODETranslator(system)
        >>> translator.herm_mult
        Matrix([
        [ 0, 1, 0],
        [-1, 0, 1],
        [ 0, 0, 1]])
        >>> translator.dep_var_herm_mult()
        Matrix([
        [-1, 1],
        [ 0, 1]])
        '''
        indep_var_index = self._own_system().independent_variable_index
        if self._clock_column_of_its_own() is None:
            raise ValueError(
                'The dependent-variable scheme sets the independent variable aside, which '
                'needs one column of the Hermite multiplier to be that variable alone and '
                'no other column to involve it; here the columns involving it are {}.  '
                'translate_general reduces this multiplier, and translate() chooses that '
                'scheme for it.'.format(', '.join(
                    str(monomial) for column, monomial in enumerate(self.forward_monomials())
                    if self.herm_mult[indep_var_index, column] != 0)))
        new_herm_mult = self.herm_mult.copy()
        col_to_delete = new_herm_mult[indep_var_index, :]
        new_herm_mult.row_del(indep_var_index)
        cols_to_keep = [ind for ind, val in enumerate(col_to_delete) if val == 0]
        new_herm_mult = new_herm_mult.extract(range(new_herm_mult.rows), cols_to_keep)
        # new_herm_mult = new_herm_mult[:, ~col_to_delete.astype(bool)]
        return new_herm_mult

    def dep_var_inv_herm_mult(self):
        '''
        Returns:
            sympy.Matrix:
                The inverse Hermite multiplier :math:`W`, ignoring the independent variable.

        Hubert & Labahn's example 6.4 again:

        >>> system = ODESystem.from_equations(['dz_1/dt = z_1*(1+z_1*z_2)',
        ...                                    'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        >>> translator = ODETranslator(system)
        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, 1],
        [1,  0, 0],
        [0,  0, 1]])
        >>> translator.dep_var_inv_herm_mult()
        Matrix([
        [-1, 1],
        [ 0, 1]])
        '''
        indep_var_index = self._own_system().independent_variable_index
        if indep_var_index not in self._dep_var_inv_herm_mult_cache:
            self._dep_var_inv_herm_mult_cache[indep_var_index] = \
                _int_inv(self.dep_var_herm_mult())
        return self._dep_var_inv_herm_mult_cache[indep_var_index].copy()

    def _dep_var_translator(self, system):
        '''
        The reduction :meth:`translate_dep_var` works with internally: the same scaling
        action with the independent variable removed.

        One copy, because three places need it -- the translation itself, the reports that
        have to agree with the translation, and :mod:`desr.numerics` rebuilding the layout
        -- and two copies of a deflation differ eventually.
        '''
        index = system.independent_variable_index
        scaling_matrix = self.scaling_matrix.copy()
        scaling_matrix.col_del(index)
        hermite_multiplier = self.dep_var_herm_mult()

        symbols_domain = self.symbols_domain
        if symbols_domain is not None:
            symbols_domain = list(symbols_domain)
            symbols_domain.pop(index)

        return ODETranslator._from_matrix(scaling_matrix,
                                          symbols_domain=symbols_domain,
                                          hermite_multiplier=hermite_multiplier)

    def dimensions_of(self):
        '''
        The structural dimension of every symbol, in **this** reduction's scaling.

        :meth:`~desr.ode_system.ODESystem.dimensions_of` is where this lives and what it
        means; the dimensions belong to the system, not to a reduction of it.  This passes
        the scaling matrix the translator actually holds, which matters for a translator
        built from a scaling other than the maximal one -- the paper's, say -- where the
        directions are a different basis of the same group.

        Returns:
            dict: ``{symbol: dimension}``.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.dimensions_of()[sympy.Symbol('k_2')]
        1/[t]
        '''
        system = self._own_system()
        return self._own_system().dimensions_of(self.scaling_matrix)


    def _measured_in(self, invariant, system):
        """
        The symbol an invariant is the value of, and the unit it is measured in.

        An invariant is dimensionless, so it is some quantity divided by a unit.  When
        that quantity is a single one of the caller's symbols, the invariant reads as
        "`e`, measured in `mu_2`", which is shorter and clearer than its monomial.  Solved
        as ``V_i a = exponents(symbol / invariant)`` over the integers: a solution says
        the quotient is a monomial in the auxiliaries, which is what being a unit means,
        and ``a`` says which monomial.

        Returns:
            tuple: ``(symbol, unit)``, or ``(None, None)`` when no single symbol works.
            Hubert & Labahn 6.6 has one such invariant: with one auxiliary and two
            invariants there are not enough units to go round, and the second is a
            genuine combination.
        """
        symbols = list(system.symbols)
        block = self.herm_mult_i
        auxiliaries = self.column_names()[:self.r]
        for candidate in symbols:
            quotient = sympy.simplify(candidate / invariant)
            powers = quotient.as_powers_dict()
            exponents = sympy.Matrix([powers.get(s, 0) for s in symbols])
            try:
                solution, free = block.gauss_jordan_solve(exponents)
            except ValueError:
                continue
            solution = solution.subs({parameter: 0 for parameter in free})
            if not all(value.is_integer for value in solution):
                continue
            if block * solution == exponents:
                # `Mul`, not `prod`: with no auxiliaries the product is empty, and an
                # empty `prod` is the Python integer 1, which has none of an
                # expression's methods.  Measured in units of 1 is the right answer
                # there -- the invariant is the symbol itself.
                unit = sympy.Mul(*[name ** solution[index]
                                   for index, name in enumerate(auxiliaries)])
                return candidate, unit
        return None, None

    def dimension_table(self):
        """
        One row per column of the multiplier: its monomial, its dimension, and what it
        measures.

        The auxiliaries are the units the reduction chooses.  Each scale-invariant column
        measures one of the caller's quantities in those units.  The table gives each
        column's dimension.  For a scale-invariant column it also names the quantity
        measured and the unit it is measured in.

        Dimensions are measured against this translator's :attr:`scaling_matrix`.  They
        are in the names :meth:`~desr.ode_system.ODESystem.set_dimension` declared where
        the scaling is the system's whole one.  Under part of it they are in desr's
        structural names, since a declared name may name a direction the part does not
        have.

        Returns:
            list of dict: in column order, with keys

            ``symbol``
                the reduced system's name for this column.
            ``monomial``
                the column as a monomial in the original symbols.
            ``dimension``
                of that monomial.  1 for every scale-invariant column.
            ``is_auxiliary``
                whether the column is an auxiliary: one of the units.
            ``is_scale_invariant``
                whether the scaling leaves the column alone.  Exactly the columns that
                are not auxiliaries.
            ``measures``
                for a scale-invariant column, the original symbol it measures.
                :const:`None` when the column is a combination of several symbols, and
                for an auxiliary.
            ``measured_in``
                for a scale-invariant column, the unit it is measured in, as a monomial
                in the auxiliaries.  ``nu_1`` measures ``e``, measured in ``mu_2``:
                ``nu_1 == e / mu_2``.  :const:`None` wherever ``measures`` is.
            ``measured_in_monomial``
                the same unit as a monomial in the caller's own symbols.  A reader who
                has only the original system can see what it is.  :const:`None`
                wherever ``measured_in`` is.
            ``adopted``
                where ``monomial`` goes once the normalisation is applied.  Equal to
                ``monomial`` on a row the normalisation does not reach.  Those rows are
                the quadrature and the columns measured in it.

            Every row has the same keys in the same order.  ``pandas.DataFrame(table)``
            takes it as it is, with one column per key.

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> enzyme.set_dimensions({'t': 'time', 'e': 'concentration',
        ...                        'f': 'concentration', 'x': 'concentration'})
        >>> table = ODETranslator(enzyme).dimension_table()
        >>> for row in table[:2]:
        ...     print(row['symbol'], row['monomial'], row['dimension'], row['is_auxiliary'])
        mu_1 1/k_2_3 time True
        mu_2 k_2_3/k_0_1 concentration True

        The reduction makes three units of concentration.  The equations never force the
        three branches to share a scale:

        >>> sorted(str(row['dimension']) for row in table if row['is_auxiliary'])
        ['concentration', 'concentration', 'concentration', 'time']

        A scale-invariant column is the quantity it measures divided by its unit.  Here is
        the unit in the caller's own symbols, and where the monomial goes once that unit is
        adopted:

        >>> for row in table[4:6]:
        ...     print('{} = {} = {} * {}  |-> {}'.format(
        ...         row['symbol'], row['monomial'], row['measures'],
        ...         1 / row['measured_in_monomial'], row['adopted']))
        tau = k_2_3*t = t * k_2_3  |-> t
        nu_1 = e*k_0_1/k_2_3 = e * k_0_1/k_2_3  |-> e

        A row the normalisation never reaches keeps its monomial.  Those rows are the
        quadrature and the columns measured in it:

        >>> [str(row['symbol']) for row in table if row['adopted'] == row['monomial']]
        ['xi_1', 'nu_3', 'nu_4']

        >>> for row in table[4:6]:
        ...     print('{} = {} = {} / {}'.format(
        ...         row['symbol'], row['monomial'], row['measures'], row['measured_in']))
        tau = k_2_3*t = t / mu_1
        nu_1 = e*k_0_1/k_2_3 = e / mu_2
        """
        system = self._own_system()
        dimensions = system._dimensions_against(self.scaling_matrix)

        names = self.column_names()
        monomials = self.forward_monomials()
        normalisations = self.normalisations()
        in_originals = dict(zip(names, monomials))

        rows = []
        for index, name in enumerate(names):
            monomial = monomials[index]
            # Where this monomial goes once the units are adopted.  Equal to `monomial`
            # on a row the normalisation does not reach.  That is how a reader tells the
            # quadrature and what it measures from everything else.
            adopted = sympy.simplify(
                monomial.subs(normalisations, simultaneous=True))
            powers = monomial.as_powers_dict()
            carried = [(dimensions[s], powers[s]) for s in system.symbols
                       if powers.get(s, 0)]
            dimension = sympy.simplify(sympy.prod(
                [dimension ** power for dimension, power in carried]))
            if index < self.r:
                rows.append({'symbol': name, 'monomial': monomial,
                             'dimension': dimension,
                             'is_auxiliary': True, 'is_scale_invariant': False,
                             'measures': None, 'measured_in': None,
                             'measured_in_monomial': None, 'adopted': adopted})
            else:
                measures, unit = self._measured_in(monomial, system)
                # The same unit `measured_in` names, as a monomial in the caller's own
                # symbols.  A reader who has only the original system can see it.
                in_own_symbols = (None if unit is None else
                                  sympy.simplify(unit.subs(in_originals)))
                rows.append({'symbol': name, 'monomial': monomial,
                             'dimension': dimension,
                             'is_auxiliary': False, 'is_scale_invariant': True,
                             'measures': measures, 'measured_in': unit,
                             'measured_in_monomial': in_own_symbols, 'adopted': adopted})
        return rows

    def num_units_and_dimensions(self):
        """
        How many units this reduction coins, and how many dimensions they measure.

        A reduction coins one unit per scaling symmetry, so one per auxiliary.  Those
        units need not measure different things.  The enzyme chain coins four, and three
        of them are concentrations, because its equations never force the three branches
        to share a scale.  That gap is a fact about the model, and it is why a reduction
        reaches further than nondimensionalising by hand: by hand you pick one unit per
        dimension, and the equations will let you pick more.

        :meth:`dimension_table` has the units themselves, one row each; this counts them.

        Returns:
            dict: ``units``, the number of auxiliaries, and ``dimensions``, how many
            independent physical dimensions those units measure.  ``dimensions`` is
            :const:`None` until the declarations reach every direction, since a count
            drawn from a partial declaration would claim more than anyone said: two
            directions nobody named might be the same dimension.

        The translator holds the system as it was when it was built, so declare the
        dimensions first.  Undeclared, there is nothing to count:

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> ODETranslator(system).num_units_and_dimensions()
        {'units': 2, 'dimensions': None}

        Michaelis-Menten coins one unit per dimension, so every scaling it admits is a
        change of unit:

        >>> declared = ODESystem.from_equations(equations)
        >>> declared.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        >>> ODETranslator(declared).num_units_and_dimensions()
        {'units': 2, 'dimensions': 2}

        The enzyme chain coins two more units than it has dimensions:

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> enzyme.set_dimensions({'t': 'time', 'e': 'concentration',
        ...                        'f': 'concentration', 'x': 'concentration'})
        >>> ODETranslator(enzyme).num_units_and_dimensions()
        {'units': 4, 'dimensions': 2}
        """
        system = self._own_system()
        declared = system.physical_dimensions
        if not declared or system._declared_weights(self.scaling_matrix).rank() < self.r:
            return {'units': self.r, 'dimensions': None}
        physical = system.physical_dimensions_of(self.scaling_matrix)

        names = sorted({base for each in physical.values()
                        for base in each.free_symbols}, key=str)
        exponents = sympy.Matrix([
            [each.as_powers_dict().get(name, 0) for name in names]
            for each in physical.values()])
        return {'units': self.r, 'dimensions': exponents.rank()}

    def _dropped_columns(self, system, scheme, include_auxiliaries=True,
                         normalise_parameters=True, rescale_clock=True):
        '''
        Which multiplier columns a reduction does not keep as symbols of its own.

        Returns:
            tuple: ``(normalised auxiliary columns, identified invariant columns,
                identified auxiliary columns)``, all sets, each indexed into its own block
                of whichever multiplier the scheme uses.

        **Three categories, because a column can leave for three reasons.**  An auxiliary
        is normalised when it is constant, and set to 1.  An invariant is identified when
        it turns out to be the clock.  And an *auxiliary* can turn out to be the clock
        too: the scaling moves the independent variable under this scheme, so a column of
        :math:`V_i` may be :math:`t` itself.

        That third one is a bug if it is kept.  The auxiliary is not free -- choosing a
        value for it would mean measuring time in units of :math:`t` -- yet the library
        offers auxiliaries as the directions a caller may choose units along, and
        :mod:`desr.numerics` will solve for values that need not be 1.  Give it a value
        other than the clock's and the round trip returns a different original system,
        without error.  Keeping it also costs a quadrature, :math:`d\\xi_1/dt = \\xi_1/t`, whose
        solution is :math:`Ct` in closed form.

        The parameter scheme reports none of them.  It normalises every auxiliary and
        turns its clock invariant into the new independent variable, but it does that in
        :meth:`translate_parameter`, and its names
        already describe the result; saying it twice would double-count.

        The dependent-variable scheme never identifies anything, in either block, because
        its multiplier is written in the symbols other than the independent variable, so
        no column of it mentions the clock and none can turn out to be it.
        '''
        if scheme == ReductionScheme.PARAMETER:
            return set(), set(), set()

        if scheme == ReductionScheme.GENERAL and not include_auxiliaries:
            # No auxiliary is kept, so none is normalised and none is the clock.  The
            # change of clock is still made: it needs no auxiliary.
            identified = (set(self._rescaled_clock_columns(system, {}))
                          if rescale_clock else set(self._columns_that_are_the_clock(system)[0]))
            return set(), identified, set()

        if scheme == ReductionScheme.DEP_VAR:
            deflated = self._dep_var_translator(system)
            symbols = [v for v in system.symbols if v != system.independent_variable]
            moving = [i for i, variable in enumerate(symbols)
                      if variable in set(system.dependents)]
            normalised = (set(_parameter_columns(deflated.herm_mult_i, moving))
                          if normalise_parameters else set())
            return normalised, set(), set()

        normalised = (set(self._parameter_auxiliary_columns(system))
                      if normalise_parameters else set())
        applied = self._normalisations_made(normalise_parameters)
        if rescale_clock:
            identified = set(self._rescaled_clock_columns(system, applied))
            # Minus the normalised ones: a column cannot both be set to 1 and be the
            # clock, and if one ever matched both tests the normalisation is the error.
            # And none at all when an invariant is taken as the clock: the reduced
            # system then has no `t` for an auxiliary to be.
            clock_auxiliaries = set() if identified else set(
                self._clock_auxiliary_columns(system, applied)) - normalised
        else:
            # A column equal to the independent variable is taken as the clock whatever
            # `rescale_clock` says.
            invariants, auxiliaries = self._columns_that_are_the_clock(system)
            identified = set(invariants)
            clock_auxiliaries = set() if identified else set(auxiliaries) - normalised
        return normalised, identified, clock_auxiliaries

    def _columns_that_are_the_clock(self, system):
        '''
        The first invariant column, and failing that the first auxiliary column, whose
        monomial is the independent variable itself, with no parameter in it.

        A reduction that does not rescale its clock still takes such a column as the
        clock, since it is the same quantity.

        Returns:
            tuple: ``(invariant columns, auxiliary columns)``, lists of at most one.
        '''
        clock = system.independent_variable
        invariants = [column for column, monomial
                      in enumerate(scale_action(system.symbols, self.herm_mult_n))
                      if monomial == clock][:1]
        auxiliaries = [] if invariants else [
            column for column, monomial
            in enumerate(scale_action(system.symbols, self.herm_mult_i))
            if monomial == clock][:1]
        return invariants, auxiliaries

    @property
    def system(self):
        '''
        The system this translator was built for.

        A **copy**, taken when the translator was built, and that is the rule the whole
        class works by: a translator is for a system in the state it was in.  The
        scaling matrix and the multiplier were computed from that state, so a system
        that changed afterwards would not be the one they describe.

        What it means in practice is that anything the reporting methods read -- the
        declared physical dimensions above all -- has to be set before the translator
        is made.  Declare, then build; change the system, build again.  Reducing is
        cheap, and a translator that quietly answered about a system it had not
        measured would not be.

        No method takes a system: every one of them uses this.

        :rtype: ODESystem
        '''
        return self._system

    def _own_system(self):
        '''
        The system this translator was built for.

        Only the library's internal translators, from :meth:`_from_matrix`, have none,
        and nothing that needs a system is asked of them.
        '''
        if self._system is None:
            raise ValueError('This translator holds no system.')
        return self._system

    @property
    def symbols_domain(self):
        '''
        Returns:
            tuple: The system's symbols, which the scaling action acts on.
        '''
        return self._symbols_domain

    def forward_monomials(self):
        '''
        What every column of :attr:`~desr.ode_translation.ODETranslator.herm_mult` stands
        for, as a monomial in the original symbols.

        The auxiliaries come first -- the :math:`r` columns of :math:`V_i` -- then the
        :math:`n - r` invariants of :math:`V_n`, which is the column order of the multiplier
        itself.  So the index into this tuple *is* the column index the
        ``multiplier_*_column`` methods take.

        Returns:
            tuple of sympy.Expr: One monomial per column.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.forward_monomials()
        (1/(e_0*k_1), e_0, k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0)
        '''
        variables = self._validate_variables(None, self.n, 'y', True)
        return tuple(scale_action(variables, self.herm_mult))

    def reverse_monomials(self):
        '''
        What every column of :attr:`inv_herm_mult` stands for, as a monomial in the
        reduced symbols: each original symbol, recovered.

        The reverse of :meth:`forward_monomials`, which reads :math:`V` and gives each
        reduced symbol as a monomial in the original ones.  Both are read down their
        columns; what changes is which symbols index the columns and which the rows.

        Returns:
            tuple of sympy.Expr: One monomial per original symbol, in the order of
            that system's :attr:`~desr.ode_system.ODESystem.symbols`.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> system.symbols
        (e_0, k_1, k_2, k_m1, t, c, s)
        >>> translator.reverse_monomials()
        (mu_2, 1/(mu_1*mu_2), kappa_1/mu_1, kappa_2/mu_1, mu_1*tau, mu_2*nu_1, mu_2*nu_2)

        Substituting one into the other gives the symbols back, which is the whole of
        what it means for the two matrices to be inverse:

        >>> back = dict(zip(translator.column_names(),
        ...                 translator.forward_monomials()))
        >>> tuple(sympy.simplify(monomial.subs(back, simultaneous=True))
        ...       for monomial in translator.reverse_monomials())
        (e_0, k_1, k_2, k_m1, t, c, s)
        '''
        return tuple(scale_action(self.column_names(),
                                  self.inv_herm_mult))

    def substitutions(self):
        '''
        Each original symbol as a monomial in the reduced symbols, once the
        normalisation has been applied: what to write to get the original back.

        :meth:`reverse_monomials` is this before the reduction's two steps, so the two
        differ exactly on the columns those steps spend.  An auxiliary is normalised when
        it is constant -- a monomial in the parameters alone -- and one the scaling moves
        is not, so it stays in these images and has to be integrated.  A column identified
        with the clock becomes the clock, under whatever name the reduced system gives it.

        Every image is written in symbols the reduced system actually has, which is what
        makes these substitutions rather than a table of monomials: the column names are
        :meth:`column_names`, and a column the reduction did not keep names nothing
        there.

        It holds for every scheme.  Under the parameter scheme these are the substitutions
        :meth:`translate_parameter` makes.  They come back in the system's own symbol
        order -- parameters, then the independent variable, then the dependents -- so they
        can be read straight down against :attr:`~desr.ode_system.ODESystem.symbols`.

        Returns:
            dict: ``{original symbol: image}``, one entry per symbol.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.substitutions()
        {e_0: 1, k_1: 1, k_2: kappa_1, k_m1: kappa_2, t: tau, c: nu_1, s: nu_2}

        The naming scheme and the first index decide the names:

        >>> translator = ODETranslator(system, new_indices_start_at=0,
        ...     naming_scheme={'parameters': 'c', 'independent': 't', 'dependents': ['c', 's']})
        >>> translator.substitutions()
        {e_0: 1, k_1: 1, k_2: c_0, k_m1: c_1, t: t, c: c, s: s}

        A reduction that normalises nothing leaves every monomial standing:

        >>> hl = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...     'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> transl = ODETranslator(hl)
        >>> transl.substitutions()[sympy.Symbol('z_1')]
        nu_1/xi_1

        The enzyme chain keeps one auxiliary, and it stays wherever it stood:

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> ODETranslator(enzyme).substitutions()[
        ...     sympy.Symbol('y')]
        nu_3*xi_1

        Its clock invariant is identified with the clock, so `t`'s image is the reduced
        system's own independent variable and not the column that invariant occupies:

        >>> enzyme_translator = ODETranslator(enzyme)
        >>> enzyme_translator.substitutions()[sympy.Symbol('t')]
        tau
        >>> enzyme_translator.column_names()
        (mu_1, mu_2, mu_3, xi_1, tau, nu_1, nu_2, nu_3, nu_4)
        >>> enzyme_translator.translate().symbols
        (tau, xi_1, nu_1, nu_2, nu_3, nu_4)
        '''
        system = self._own_system()
        scheme = self.scheme()
        names = self.column_names()
        # The normalised auxiliaries are matched by monomial rather than by the column
        # indices this also reports: under the dependent-variable scheme those index a
        # deflated multiplier, and `names` is written against the full one.  Identified
        # columns are only ever the general scheme's, where the two agree.
        _, identified, clock_auxiliaries = self._dropped_columns(system, scheme)

        # Every way a column leaves, because each is the same move: replacing a column's
        # name with what the reduced system has in its place.  A normalised auxiliary is
        # replaced by the 1 it was set to, and a column identified with the clock -- in
        # either block -- by the clock, which is the reduced system's own, named by
        # `_clock_name_for`.  Leaving any of them out would give an image naming a column
        # the reduced system does not carry, and these are substitutions *into* that
        # system.
        applied = {name: sympy.Integer(1)
                   for name, monomial in zip(names, self.auxiliary_monomials())
                   if monomial in set(self.parameter_auxiliaries())}
        clock = self._reduced_clock(system, identified, clock_auxiliaries)
        applied.update({names[self.r + column]: clock for column in identified})
        applied.update({names[column]: clock for column in clock_auxiliaries})

        return {symbol: sympy.simplify(monomial.subs(applied, simultaneous=True))
                for symbol, monomial in zip(system.symbols,
                                            self.reverse_monomials())}

    def column_names(self):
        '''
        A name for every column of :attr:`~desr.ode_translation.ODETranslator.herm_mult`,
        in the same order as :meth:`forward_monomials`.

        **Every** column is named, whatever the reduction does with it, by what it is
        in the default reduction; see :meth:`_names_by_column`.  The auxiliaries are named
        even under the parameter scheme, which keeps none of them -- they are the units --
        and the invariant a reduction takes as its clock is named after the clock: the
        *columns* exist in the multiplier whether or not the reduction retains them, and
        naming them is what lets a column operation refer to one.

        :meth:`auxiliary_names` and :meth:`invariant_names` are the other question -- what
        the *reduced system* calls them -- and are shorter wherever a reduction keeps
        fewer symbols than the multiplier has columns.

        The names are for the scheme :meth:`scheme` chooses, worked out afresh, so a
        column operation that moves the translator to another scheme is reflected.

        Returns:
            tuple of sympy.Symbol

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.column_names()
        (mu_1, mu_2, kappa_1, kappa_2, tau, nu_1, nu_2)

        The dependent-variable scheme reduces with a multiplier that has had the clock's
        column taken out, since its scaling leaves the clock alone.  The column is still
        one of the multiplier's, and its name is the clock's:

        >>> dep_var = ODESystem.from_equations(
        ...     ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        >>> dep_var_translator = ODETranslator(dep_var)
        >>> dep_var_translator.scheme()
        ReductionScheme.DEP_VAR
        >>> dep_var_translator.forward_monomials()
        (1/z_1, t, z_1*z_2)
        >>> dep_var_translator.column_names()
        (xi_1, t, nu_1)
        '''
        system = self._own_system()
        scheme = self.scheme()
        auxiliaries, invariants = self._names_by_column(system, scheme)
        names = list(auxiliaries) + list(invariants)
        if scheme == ReductionScheme.DEP_VAR:
            names.insert(self._dep_var_clock_column(system),
                         self._reduced_clock(system, (), ()))
        return tuple(names)

    def _dep_var_clock_column(self, system):
        '''
        The column the dependent-variable scheme takes out of the multiplier it reduces
        with, which is the clock alone.  The scheme's names and kinds are for the
        multiplier without it, and this is where it goes back in.  Ask only once the
        deflation has succeeded, which is what says there is such a column.

        :rtype: int
        '''
        return self._clock_column_of_its_own()

    def _column_kinds(self):
        '''
        The kind of every column, in the same order as :meth:`forward_monomials`.

        Like :meth:`column_names` it covers **every** column whatever the reduction does
        with it -- a normalised auxiliary and an invariant identified with the independent
        variable are both still columns.  :meth:`symbol_kinds` is the public question,
        keyed by the symbols a reduction keeps.

        A column is ``'parameter'`` when its monomial is in the parameters alone and
        ``'dependent'`` otherwise, auxiliary or not.  The column the default reduction
        takes as its clock is ``'independent'``, from either block: an auxiliary that is
        `t` itself is the reduced system's clock, as an invariant like :math:`k t` is.

        Returns:
            tuple of str

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.column_names()
        (mu_1, mu_2, kappa_1, kappa_2, tau, nu_1, nu_2)
        >>> translator._column_kinds()
        ('parameter', 'parameter', 'parameter', 'parameter', 'independent', 'dependent', 'dependent')

        Under the dependent-variable scheme the clock's column is the clock itself:

        >>> dep_var = ODESystem.from_equations(
        ...     ['dz_1/dt = z_1*(1+z_1*z_2)', 'dz_2/dt = z_2*(1/t - z_1*z_2)'])
        >>> ODETranslator(dep_var)._column_kinds()
        ('dependent', 'independent', 'dependent')
        '''
        system = self._own_system()
        scheme = self.scheme()
        auxiliaries, invariants = self._kinds_by_block(system, scheme)
        kinds = list(auxiliaries) + list(invariants)
        if scheme == ReductionScheme.DEP_VAR:
            kinds.insert(self._dep_var_clock_column(system), 'independent')
        return tuple(kinds)

    def _kinds_by_block(self, system, scheme):
        '''
        The kind of every column of the multiplier `scheme` reduces with, as two lists:
        the auxiliary block and the invariant block, in the order :meth:`_names_by_column`
        names them.

        :rtype: tuple(list of str, list of str)
        '''
        auxiliary_monomials, invariant_monomials = self._blocks(system, scheme)
        clock_invariants, clock_auxiliaries, _ = self._clock_columns(system, scheme)
        parameters = set(system.parameters)

        def kind(monomial):
            if monomial.free_symbols and monomial.free_symbols <= parameters:
                return 'parameter'
            return 'dependent'

        return ([('independent' if column in clock_auxiliaries else kind(monomial))
                 for column, monomial in enumerate(auxiliary_monomials)],
                [('independent' if column in clock_invariants else kind(monomial))
                 for column, monomial in enumerate(invariant_monomials)])

    def column_of(self, monomial_or_name):
        '''
        The column index of an invariant or auxiliary, by its monomial or by its name.

        The point is to **demystify** the number, not to hide it.  The index is still an
        :class:`int`, still what the ``multiplier_*_column`` methods take, and still there
        to be quoted in a write-up -- but where it came from is now on the page::

            # before -- why 6 and 2?
            translator.multiplier_add_columns(6, 2)

            # after -- and `clock` and `epsilon` can be printed
            clock = translator.column_of('k_1*s_0*t')
            epsilon = translator.column_of('e_0/s_0')
            translator.multiplier_add_columns(clock, epsilon)

        The ``multiplier_*`` methods take a monomial directly, so this is rarely needed
        before calling one.  It remains the way to learn where a column sits.

        Args:
            monomial_or_name: A monomial in the original symbols -- `'e_0/s_0'`, or the
                expression itself -- or the name a column's invariant gets, such as `tau`.
                A string is parsed with the library's own convention.

        Returns:
            int: The column index, in the same numbering the multiplier operations use.

        Raises:
            ValueError: If nothing matches, listing what the columns are, or if what is
                given is neither a monomial nor a name: an index is what this returns.

        **Monomials are tried first**, then names.  A monomial is what the mathematics
        points at, and it needs neither a system nor a scheme to resolve.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.column_of('e_0*k_1*t')
        4
        >>> translator.column_of('c/e_0')
        5

        By name, which needs the system so that the scheme can be worked out:

        >>> translator.column_of('tau')
        4
        >>> translator.column_of('nu_1')
        5

        And an unknown one says what is on offer:

        >>> translator.column_of('nonsense')
        Traceback (most recent call last):
            ...
        ValueError: nonsense is not a column of this Hermite multiplier.  The monomials are 1/(e_0*k_1), e_0, k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0.

        Both companions are indexed *by column*, so the whole table -- which is what a
        write-up wants, column number beside what the column is -- is one zip:

        >>> for column, (name, monomial) in enumerate(zip(translator.column_names(),
        ...                                               translator.forward_monomials())):
        ...     print(column, name, '=', monomial)
        0 mu_1 = 1/(e_0*k_1)
        1 mu_2 = e_0
        2 kappa_1 = k_2/(e_0*k_1)
        3 kappa_2 = k_m1/(e_0*k_1)
        4 tau = e_0*k_1*t
        5 nu_1 = c/e_0
        6 nu_2 = s/e_0
        '''
        if isinstance(monomial_or_name, bool) or not isinstance(monomial_or_name,
                                                                (str, int, sympy.Basic)):
            raise ValueError(
                '{!r} is not a column: column_of takes a monomial or a name.'.format(
                    monomial_or_name))
        if isinstance(monomial_or_name, int):
            raise ValueError(
                '{} is an index, which is what column_of returns: it takes a monomial or a '
                'name.'.format(monomial_or_name))
        if isinstance(monomial_or_name, str):
            monomial_or_name = sympify_expression(monomial_or_name)

        monomials = self.forward_monomials()
        for column, monomial in enumerate(monomials):
            if monomial == monomial_or_name:
                return column

        if monomial_or_name.is_Symbol:
            for column, name in enumerate(self.column_names()):
                if name == monomial_or_name:
                    return column

        raise ValueError(
            '{} is not a column of this Hermite multiplier.  The monomials are {}.'.format(
                monomial_or_name, ', '.join(map(str, monomials))))

    def _column(self, which):
        '''
        The column an argument of a ``multiplier_*`` operation refers to.

        A column is its monomial -- the column is an exponent vector, and the exponent
        vector is a monomial in the system's own symbols -- so that is how to say which
        one is meant.  Its position is where it happens to sit, and may change as soon
        as an operation is applied.

        Args:
            which: A sympy expression, the column's monomial; or a string, parsed with
                the library's convention; or an integer, the column's index, negative
                ones counting from the end.

        Returns:
            int: The column index, never negative.

        Raises:
            ValueError: If no column has that monomial, listing the ones there are, or
                if an index is out of range.
        '''
        columns = self.herm_mult.cols
        if isinstance(which, bool):
            raise ValueError('{} is not a column: give its monomial, or its index.'.format(
                which))
        if isinstance(which, (int, sympy.Integer)):
            index = int(which)
            if not -columns <= index < columns:
                raise ValueError(
                    'Column {} is out of range: the Hermite multiplier has {} columns.'
                    .format(index, columns))
            return index + columns if index < 0 else index
        return self.column_of(which)

    def multiplier_swap_columns(self, i, j):
        '''
        Swap columns i and j of the Hermite multiplier, checking that we are only swapping 0 columns of the scaling
        matrix.

        Args:
            i: The first column: its monomial as a sympy expression or a string, or its
                index.  See :meth:`multiplier_add_columns`.
            j: The second column, likewise.

        >>> translator = ODETranslator(ODESystem(equations=['dn/dt = r*n*(1 - n/K) - h']))
        >>> translator.herm_form
        Matrix([
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 0]])
        >>> translator.herm_mult
        Matrix([
        [ 1, 1,  1, -1, -1],
        [-1, 0, -1,  1,  0],
        [ 0, 0,  1,  0,  0],
        [ 0, 0,  0,  1,  0],
        [ 0, 0,  0,  0,  1]])
        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1, 1, 0],
        [1,  1,  0, 0, 1],
        [0,  0,  1, 0, 0],
        [0,  0,  0, 1, 0],
        [0,  0,  0, 0, 1]])

        >>> translator.multiplier_swap_columns(2, 3)

        >>> translator.herm_mult
        Matrix([
        [ 1, 1, -1,  1, -1],
        [-1, 0,  1, -1,  0],
        [ 0, 0,  0,  1,  0],
        [ 0, 0,  1,  0,  0],
        [ 0, 0,  0,  0,  1]])

        Check we have recalculated the inverse after a column operation.

        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1, 1, 0],
        [1,  1,  0, 0, 1],
        [0,  0,  0, 1, 0],
        [0,  0,  1, 0, 0],
        [0,  0,  0, 0, 1]])

        >>> translator.multiplier_swap_columns(1, 3)
        Traceback (most recent call last):
            ...
        ValueError: Cannot swap non-zero column 1

        >>> translator.multiplier_swap_columns(2, 6)
        Traceback (most recent call last):
            ...
        ValueError: Column 6 is out of range: the Hermite multiplier has 5 columns.

        Sympy's natural column accessing is unhappy with negative indices, so make sure we don't pick up any bad habits

        >>> translator = ODETranslator(ODESystem(equations=['dx/dt = -k*x + c']))
        >>> translator.herm_mult
        Matrix([
        [ 0,  1, 0, -1],
        [-1, -1, 1,  1],
        [ 0,  0, 1,  0],
        [ 0,  0, 0,  1]])
        >>> translator.multiplier_swap_columns(2, -1)
        >>> translator.herm_mult
        Matrix([
        [ 0,  1, -1, 0],
        [-1, -1,  1, 1],
        [ 0,  0,  0, 1],
        [ 0,  0,  1, 0]])
        '''
        i, j = self._column(i), self._column(j)
        if i == j:
            return
        if not self.herm_form.col(i).is_zero_matrix:
            raise ValueError('Cannot swap non-zero column {}'.format(i))
        if not self.herm_form.col(j).is_zero_matrix:
            raise ValueError('Cannot swap non-zero column {}'.format(j))
        self._herm_mult.col_swap(i, j)
        # Blow the cache of the inverse
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def multiplier_add_columns(self, i, j, power=1):
        '''
        Add column j to column i of the Hermite multiplier, `power` times:
        :math:`C_i \\leftarrow C_i + \\textrm{power} \\cdot C_j`.

        **What `power` means.** The columns are exponent vectors, so adding them multiplies
        the monomials they stand for.  In terms of the invariants rather than the matrix,
        this does

        .. math::

            \\textrm{invariant}_i \\leftarrow \\textrm{invariant}_i
                \\cdot \\textrm{invariant}_j^{\\,\\textrm{power}}

        -- which is why it is a *power* and not a factor: the factor is
        :math:`\\textrm{invariant}_j^{\\textrm{power}}`.  So ``power=1`` multiplies by
        invariant *j*, ``power=-1`` divides by it, and ``power=2`` multiplies by its square.
        One is the default, that being the plain "add this column once".

        Column j must be an invariant column -- one that :attr:`~scaling_matrix` sends to
        zero -- since then :math:`AV` is unchanged by the operation and :math:`V` stays
        unimodular.  Column i may be anything: adding an invariant to another invariant
        changes the basis of invariants, and adding an invariant to an auxiliary column
        changes the choice of auxiliary, which is just as free.  Adding an *auxiliary*
        column anywhere would change :math:`AV`, and is refused.

        **Which columns.**  A column can be given by its monomial or by its index, and the
        two are good for different things.

        The monomial says which column is meant: a sympy expression in the system's own
        symbols, taken from :meth:`invariant_monomials` or :meth:`auxiliary_monomials` or
        written out, or a string to be parsed.  It needs no looking up.  It changes when
        the column does, so after an operation the column answers to its new monomial.

        The index stays put.  That makes it the handle to keep when several operations
        are applied to the same column in a row: :meth:`column_of` finds it once from the
        monomial, and the same integer goes on meaning the same column.

        Args:
            i: The column to change: its monomial as a sympy expression or a string, or
                its index.
            j: The invariant column to add, likewise.
            power (int): How many times to add it, which is the power of invariant *j*
                that invariant *i* is multiplied by.  Defaults to 1.

        >>> translator = ODETranslator(ODESystem(equations=['dn/dt = r*n*(1 - n/K) - h']))
        >>> translator.herm_form
        Matrix([
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 0]])
        >>> translator.herm_mult
        Matrix([
        [ 1, 1,  1, -1, -1],
        [-1, 0, -1,  1,  0],
        [ 0, 0,  1,  0,  0],
        [ 0, 0,  0,  1,  0],
        [ 0, 0,  0,  0,  1]])
        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1, 1, 0],
        [1,  1,  0, 0, 1],
        [0,  0,  1, 0, 0],
        [0,  0,  0, 1, 0],
        [0,  0,  0, 0, 1]])
        >>> translator.multiplier_add_columns(2, 3)

        >>> translator.herm_mult
        Matrix([
        [ 1, 1, 0, -1, -1],
        [-1, 0, 0,  1,  0],
        [ 0, 0, 1,  0,  0],
        [ 0, 0, 1,  1,  0],
        [ 0, 0, 0,  0,  1]])

        Check we have recalculated the inverse after a column operation.

        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1, 1, 0],
        [1,  1,  0, 0, 1],
        [0,  0,  1, 0, 0],
        [0,  0, -1, 1, 0],
        [0,  0,  0, 0, 1]])

        An invariant column may be added to an auxiliary column too; that changes which
        auxiliary is used, and leaves :math:`AV` alone.

        >>> translator.multiplier_add_columns(1, 3)
        >>> translator.herm_mult.col(1).T
        Matrix([[0, 1, 0, 1, 0]])
        >>> translator.scaling_matrix * translator.herm_mult == translator.herm_form
        True

        But an auxiliary column cannot be added to anything, since that would change
        :math:`AV`.

        >>> translator.multiplier_add_columns(3, 1)
        Traceback (most recent call last):
            ...
        ValueError: Cannot add column 1: it is an auxiliary column, not an invariant column, so adding it would change the Hermite form.

        >>> translator.multiplier_add_columns(3, 3)
        Traceback (most recent call last):
            ...
        ValueError: Cannot add column 3 to itself

        This is how a choice of invariants other than the normal one is reached.  The normal
        Hermite multiplier of example 6.6 of :cite:`Hubert2013c` gives the paper's own
        answer, so there is nothing to correct here any more -- these operations move *away*
        from it, to an equally valid choice differing by an invariant.

        >>> equations = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...              'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']
        >>> system = ODESystem.from_equations(equations)
        >>> system.reorder_symbols(['t', 'z_1', 'z_2'])
        >>> translator = ODETranslator(system)
        >>> translator.auxiliary_monomials(), translator.invariant_monomials()
        (Matrix([[t*z_1**2]]), Matrix([[t*z_1**3, z_1**2*z_2/t]]))
        >>> translator.multiplier_add_columns(2, 1, power=-1)
        >>> translator.multiplier_add_columns(0, 2, power=-1)
        >>> translator.auxiliary_monomials(), translator.invariant_monomials()
        (Matrix([[t**3*z_1**3/z_2]]), Matrix([[t*z_1**3, z_2/(t**2*z_1)]]))

        **By monomial.**  The same two steps, saying which columns are meant rather than
        where they sit.  Each column is named by the monomial it holds at that moment, so
        the second step refers to the result of the first:

        >>> translator = ODETranslator(system)
        >>> t, z_1, z_2 = system.symbols
        >>> translator.multiplier_add_columns(z_1**2*z_2/t, t*z_1**3, power=-1)
        >>> translator.multiplier_add_columns(t*z_1**2, z_2/(t**2*z_1), power=-1)
        >>> translator.auxiliary_monomials(), translator.invariant_monomials()
        (Matrix([[t**3*z_1**3/z_2]]), Matrix([[t*z_1**3, z_2/(t**2*z_1)]]))

        The monomials need not be typed.  They are what the translator reports:

        >>> translator = ODETranslator(system)
        >>> first, second = translator.invariant_monomials()
        >>> translator.multiplier_add_columns(second, first, power=-1)
        >>> translator.invariant_monomials()
        Matrix([[t*z_1**3, z_2/(t**2*z_1)]])

        **By index, when chaining.**  Looked up once, the position goes on meaning the
        same column however its monomial changes:

        >>> translator = ODETranslator(system)
        >>> column = translator.column_of(z_1**2*z_2/t)
        >>> translator.multiplier_add_columns(column, t*z_1**3, power=-1)
        >>> translator.multiplier_negate_column(column)
        >>> translator.forward_monomials()[column]
        t**2*z_1/z_2

        Sympy's natural column accessing is unhappy with negative indices, so make sure we don't pick up any bad habits

        >>> translator = ODETranslator(ODESystem(equations=['dx/dt = -k*x + c']))
        >>> translator.herm_mult
        Matrix([
        [ 0,  1, 0, -1],
        [-1, -1, 1,  1],
        [ 0,  0, 1,  0],
        [ 0,  0, 0,  1]])
        >>> translator.multiplier_add_columns(2, -1)
        >>> translator.herm_mult
        Matrix([
        [ 0,  1, -1, -1],
        [-1, -1,  2,  1],
        [ 0,  0,  1,  0],
        [ 0,  0,  1,  1]])
        '''
        i, j = self._column(i), self._column(j)
        if i == j:
            raise ValueError('Cannot add column {} to itself'.format(i))
        if not self.herm_form.col(j).is_zero_matrix:
            raise ValueError('Cannot add column {}: it is an auxiliary column, not an '
                             'invariant column, so adding it would change the Hermite '
                             'form.'.format(j))
        self._herm_mult.col_op(i, lambda v, index: v + power * self._herm_mult[index, j])
        # Blow the cache of the inverse
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def isolate_clock(self):
        '''
        Rearrange the invariants so that the independent variable is in only one of
        them.  Changes this translator, as the ``multiplier_*`` operations do.

        The invariants a multiplier lists are one basis among many: multiplying one
        invariant by a power of another gives an invariant, and the new set generates
        the same ones.  The normal Hermite multiplier's basis may spread the
        independent variable over several invariants, and then a reduced system that
        could have been autonomous is written with :math:`1/t` or :math:`1/\\tau` in
        it.  This chooses a basis in which it is not.

        **What it does.**  Each invariant has an integer power of :math:`t`.  The
        invariant with the smallest nonzero power -- one with no dependent variable in
        it, where there is a choice -- is used to divide that power out of the others,
        and the step repeats until one invariant has :math:`t` and the rest do not.
        This is Euclid's algorithm on the row of :math:`t`.  The same invariant then
        divides :math:`t` out of the auxiliaries as far as it goes, and is inverted if
        its power of :math:`t` is negative.

        Every step multiplies a column of the multiplier by an integer power of an
        invariant column, so :math:`A V = [H, 0]` still holds with the same :math:`H`,
        and :math:`V` is still unimodular.

        **What it gives.**  If the invariant left holding :math:`t` is :math:`k t`, with
        :math:`k` a monomial in the parameters, the reduction takes it as its clock and
        nothing else in the reduced system involves time: an autonomous system reduces
        to an autonomous one.  If it involves a dependent variable, as in Hubert &
        Labahn 6.6, the reduction keeps :math:`t`, with one invariant carrying it
        instead of several.

        It does not search for an invariant :math:`k t` that is a product of the listed
        ones without being one of them.

        It is a change to the multiplier, so everything the translator reports
        afterwards -- its invariants, its names, a reduction, a figure -- is in the new
        basis.  To keep the original as well, take a :meth:`copy` first.

        Hubert & Labahn's example 6.6.  They list the invariants :math:`t z_1^3` and
        :math:`z_1^2 z_2 / t`; the product of the two has no :math:`t`:

        >>> system = ODESystem.from_equations(
        ...     ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...      'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> translator = ODETranslator(system)
        >>> translator.invariant_monomials()
        Matrix([[t*z_1**3, z_1**2*z_2/t]])
        >>> translator.isolate_clock()
        >>> translator.invariant_monomials()
        Matrix([[t*z_1**3, z_1**5*z_2]])

        An autonomous system.  With its symbols in this order the normal multiplier
        puts :math:`t` in both invariants:

        >>> system = ODESystem.from_equations(['du/dt = 2*b**2*u + 1/a**2'])
        >>> system.reorder_symbols(['t', 'u', 'a', 'b'])
        >>> translator = ODETranslator(system)
        >>> translator.invariant_monomials()
        Matrix([[a**2*u/t, b**2*t]])
        >>> translator.translate()
        dtau/dtau = 1
        dnu_1/dtau = 2*nu_1 - nu_1/tau + 1/tau
        >>> translator.isolate_clock()
        >>> translator.invariant_monomials()
        Matrix([[a**2*b**2*u, b**2*t]])
        >>> translator.translate()
        dtau/dtau = 1
        dnu_1/dtau = 2*nu_1 + 1
        '''
        system = self._own_system()
        r = self.r
        clock = system.independent_variable_index
        dependent_rows = [index for index, symbol in enumerate(system.symbols)
                          if symbol in set(system.dependents)]
        multiplier = self.herm_mult.copy()
        invariant_columns = range(r, multiplier.cols)

        def carrying():
            return [column for column in invariant_columns if multiplier[clock, column] != 0]

        def preference(column):
            involves_dependent = any(multiplier[row, column] != 0 for row in dependent_rows)
            return (abs(multiplier[clock, column]), involves_dependent, column)

        while len(carrying()) > 1:
            pivot = min(carrying(), key=preference)
            for column in carrying():
                if column != pivot:
                    multiple = multiplier[clock, column] // multiplier[clock, pivot]
                    multiplier[:, column] = (multiplier[:, column]
                                             - multiple * multiplier[:, pivot])

        if carrying():
            pivot = carrying()[0]
            if multiplier[clock, pivot] < 0:
                multiplier[:, pivot] = -multiplier[:, pivot]
            for column in range(r):
                multiple = multiplier[clock, column] // multiplier[clock, pivot]
                if multiple:
                    multiplier[:, column] = (multiplier[:, column]
                                             - multiple * multiplier[:, pivot])

        self._herm_mult = multiplier
        # Blow the cache of the inverse
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def multiplier_negate_column(self, i):
        '''
        Negate column i:
        C_i <- -C_i
        Check that we are only operating with 0 columns of the scaling matrix.

        Negating an exponent vector inverts the monomial, so this replaces an invariant
        by its reciprocal.

        Args:
            i: The column: its monomial as a sympy expression or a string, or its index.
                See :meth:`multiplier_add_columns`.

        >>> translator = ODETranslator(ODESystem(equations=['dn/dt = r*n*(1 - n/K) - h']))
        >>> translator.herm_form
        Matrix([
        [1, 0, 0, 0, 0],
        [0, 1, 0, 0, 0]])
        >>> translator.herm_mult
        Matrix([
        [ 1, 1,  1, -1, -1],
        [-1, 0, -1,  1,  0],
        [ 0, 0,  1,  0,  0],
        [ 0, 0,  0,  1,  0],
        [ 0, 0,  0,  0,  1]])
        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1, 1, 0],
        [1,  1,  0, 0, 1],
        [0,  0,  1, 0, 0],
        [0,  0,  0, 1, 0],
        [0,  0,  0, 0, 1]])
        >>> translator.multiplier_negate_column(3)

        >>> translator.herm_mult
        Matrix([
        [ 1, 1,  1,  1, -1],
        [-1, 0, -1, -1,  0],
        [ 0, 0,  1,  0,  0],
        [ 0, 0,  0, -1,  0],
        [ 0, 0,  0,  0,  1]])

        Check we have recalculated the inverse after a column operation.

        >>> translator.inv_herm_mult
        Matrix([
        [0, -1, -1,  1, 0],
        [1,  1,  0,  0, 1],
        [0,  0,  1,  0, 0],
        [0,  0,  0, -1, 0],
        [0,  0,  0,  0, 1]])

        >>> translator.multiplier_negate_column(1)
        Traceback (most recent call last):
            ...
        ValueError: Cannot negate non-zero column 1

        Sympy's natural column accessing is unhappy with negative indices, so make sure we don't pick up any bad habits

        >>> translator = ODETranslator(ODESystem(equations=['dx/dt = -k*x']))
        >>> translator.herm_mult
        Matrix([
        [-1, 0, 1],
        [ 0, 0, 1],
        [ 0, 1, 0]])
        >>> translator.multiplier_negate_column(-1)
        >>> translator.herm_mult
        Matrix([
        [-1, 0, -1],
        [ 0, 0, -1],
        [ 0, 1,  0]])
        '''
        i = self._column(i)
        if not self.herm_form.col(i).is_zero_matrix:
            raise ValueError('Cannot negate non-zero column {}'.format(i))
        self._herm_mult.col_op(i, lambda v, index: -v)
        # Blow the cache of the inverse
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def translate(self, *, include_auxiliaries=True,
                  normalise_parameters=True, rescale_clock=True):
        '''
        The reduced system of the system this translator was built for.

        First, try the simplest parameter reduction method, then the dependent variable translation (where the scaling action ignores the independent variable) and finally the general reduction scheme.

        **The naming scheme is set before translating**, with
        :meth:`set_naming_scheme` or at construction, and is not an argument here.  It used
        to be one, and passing it wrote it onto the translator: a second call then used the
        first call's names, and every report about the first reduced system described the
        second one's.  A translator is a machine whose settings are chosen before it is
        run, not along with each run.

        The options are keyword-only.  The first of them was once the system to reduce,
        and a system passed in its place is then refused instead of read as a flag.

        **The options are honoured.**  :meth:`scheme` chooses the scheme for the default
        reduction, and an option that scheme cannot carry out sends the reduction to the
        general scheme, which can: ``normalise_parameters=False`` under the parameter
        scheme, which normalises every auxiliary, or ``rescale_clock=False`` where its
        clock is a rescaled one; ``include_auxiliaries=False`` under the dependent-variable
        scheme, where it would keep an auxiliary.  An option the chosen scheme already
        satisfies changes nothing -- the parameter scheme keeps no auxiliaries, so
        ``include_auxiliaries=False`` leaves it to that scheme.  The reduced system records
        the scheme that made it, and the names are the same under every scheme.

        Args:
            include_auxiliaries (bool): Whether to keep the auxiliaries.
            normalise_parameters (bool): Whether to set the parameter auxiliaries to 1.
            rescale_clock (bool): Whether to take an invariant that is the
                independent variable times parameters as the clock.

        :rtype: ODESystem

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> translator = ODETranslator(ODESystem.from_equations(equations))
        >>> translator.scheme()
        ReductionScheme.PARAMETER
        >>> translator.translate(normalise_parameters=False).scheme
        ReductionScheme.GENERAL
        >>> translator.translate(include_auxiliaries=False).scheme
        ReductionScheme.PARAMETER
        '''
        scheme = self._scheme_for(include_auxiliaries, normalise_parameters, rescale_clock)

        if scheme == ReductionScheme.PARAMETER:
            return self.translate_parameter()

        if scheme == ReductionScheme.DEP_VAR:
            return self.translate_dep_var(normalise_parameters=normalise_parameters)

        return self.translate_general(include_auxiliaries=include_auxiliaries,
                                      normalise_parameters=normalise_parameters,
                                      rescale_clock=rescale_clock)

    def _with_definitions(self, reduced):
        '''
        The reduced system with the original's definitions stated again in its symbols.

        The reduction works on the equations with every abbreviation written out.  Each
        definition is then stated in the reduced symbols, through :meth:`substitutions`:

        - an abbreviation, under its own name with the naming scheme's ``definitions``
          suffix -- ``Cdk := totalCdk - MPF - preMPF`` becomes ``Cdk_tilde := 1 - nu_2 -
          nu_3`` -- the value of the same quantity in the reduction's units;
        - a defined parameter, which the parameter scheme carries as a reduced relation,
          as a definition of the reduced symbol it became, where it became one.

        Under the parameter scheme every symbol is rescaled by a monomial in the
        parameters, so each reduced equation is the original equation as written, with
        each symbol and abbreviation replaced by its reduced form, times a monomial in the
        reduced parameters.  The reduced equations are written that way, with the
        abbreviations in them, when each agrees with the reduced equation computed from
        the expanded system; otherwise they stay as computed.

        Args:
            reduced (ODESystem): A reduced system this translator made.

        Returns:
            ODESystem: `reduced`, with its definitions; unchanged for a system without any.
        '''
        original = self._as_written
        if original is None or reduced.definitions:
            return reduced
        images = self.substitutions()

        suffix = self._resolved_naming_scheme()['definitions']
        reduced_names = {name: sympy.Symbol('{}{}'.format(name, suffix))
                         for name in original.abbreviations}
        # A symbol of either system: an original symbol of that name is another quantity,
        # whatever the reduction calls it, so the one spelling would mean two things.
        clashing = sorted(set(reduced_names.values())
                          & (set(reduced.symbols) | set(original.symbols)), key=str)
        if clashing:
            raise ValueError(
                'The reduced name{} {} for {} already {} a symbol of the original or the '
                "reduced system.  Choose another suffix with the naming scheme's "
                "'definitions'.".format(
                    '' if len(clashing) == 1 else 's', ', '.join(map(str, clashing)),
                    'an abbreviation' if len(clashing) == 1 else 'abbreviations',
                    'names' if len(clashing) == 1 else 'name'))
        to_reduced = dict(images)
        to_reduced.update(reduced_names)

        def in_reduced_symbols(expression):
            return expression.subs(to_reduced, simultaneous=True)

        for name, expression in original.definitions.items():
            if name in reduced_names:
                reduced.add_definition(reduced_names[name], in_reduced_symbols(expression))
                continue
            # A defined parameter: the parameter scheme carried it as `image == image of
            # its expression`.  Where its image is one reduced symbol, that is a definition.
            image, defined_as = in_reduced_symbols(name), in_reduced_symbols(expression)
            if not isinstance(image, sympy.Symbol) or image in defined_as.free_symbols:
                continue
            carried = [constraint for constraint in reduced.constraints
                       if constraint.lhs == image
                       and sympy.simplify(constraint.rhs - defined_as) == 0]
            if carried:
                reduced._constraints = [constraint for constraint in reduced.constraints
                                        if constraint not in carried]
                reduced.add_definition(image, defined_as)

        if self.scheme() == ReductionScheme.PARAMETER and original.abbreviations:
            self._write_with_abbreviations(reduced, original, to_reduced)
        return reduced

    def _write_with_abbreviations(self, reduced, original, to_reduced):
        '''
        Write the reduced equations with the reduced abbreviations, under the parameter
        scheme, where each agrees with the equation computed; see :meth:`_with_definitions`.

        A dependent's reduced symbol denotes it times a monomial in the parameters, and
        the clock denotes the original's times another, so the reduced rate is the original
        rate, as written, times the ratio of those two monomials, all in reduced symbols.
        '''
        denotes = reduced.named_symbols
        clock_factor = denotes[reduced.independent_variable] / original.independent_variable
        written_out = reduced._abbreviations_written_out()
        rewritten = {}
        for symbol in reduced.dependents:
            monomial = denotes.get(symbol)
            if monomial is None:
                return
            dependents = [z for z in original.dependents if monomial.has(z)]
            if len(dependents) != 1:
                return
            dependent = dependents[0]
            factor = (monomial / dependent) / clock_factor
            if factor.free_symbols & set(original.variables):
                return
            candidate = (factor * original.derivative_dict[dependent]).subs(
                to_reduced, simultaneous=True)
            computed = reduced.derivative_dict[symbol]
            if sympy.simplify(candidate.subs(written_out, simultaneous=True) - computed) != 0:
                return
            rewritten[symbol] = candidate
        reduced._derivatives = tuple(rewritten.get(symbol, rate)
                                     for symbol, rate in zip(reduced.symbols,
                                                             reduced._derivatives))

    def scheme(self):
        '''
        Which reduction :meth:`translate` uses for this translator's system.

        The three are tried in order of how much they leave intact: the parameter scheme
        first, then the dependent-variable scheme, then the general one, which always
        applies.  :meth:`translate` asks this and dispatches on the answer, so there is one
        copy of the decision rather than two that can disagree.

        Returns:
            ReductionScheme

        >>> equations = 'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.scheme()
        ReductionScheme.PARAMETER

        Hubert & Labahn 6.6 has no parameters at all, and its clock is entangled with a
        dependent variable, so only the general scheme applies:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> ODETranslator(hl66).scheme()
        ReductionScheme.GENERAL
        '''
        system = self._own_system()
        if self._is_translate_parameter_compatible(system=system):
            return ReductionScheme.PARAMETER
        # The constructor puts back a column a scaling was written without, so every
        # scaling matrix here has one column per symbol.  A scaling that leaves the clock
        # alone is the dependent-variable scheme's, provided one column of the multiplier
        # is the clock alone and no other involves it: a column operation can build the
        # clock into another column, or another column into the clock's, and then only
        # the general scheme can reduce with that multiplier.
        index = system.independent_variable_index
        if (self.scaling_matrix[:, index].is_zero_matrix
                and self._clock_column_of_its_own() is not None):
            return ReductionScheme.DEP_VAR
        return ReductionScheme.GENERAL

    def _scheme_for(self, include_auxiliaries=True, normalise_parameters=True,
                    rescale_clock=True):
        '''
        The scheme :meth:`translate` reduces with, given its options: :meth:`scheme`'s,
        unless an option would change the result and that scheme cannot carry it out, and
        then the general scheme.

        :rtype: ReductionScheme
        '''
        scheme = self.scheme()
        system = self._own_system()
        if scheme == ReductionScheme.PARAMETER:
            if not normalise_parameters:
                return ReductionScheme.GENERAL
            # The columns of V_n run (parameter invariants, the clock, the dependents).
            clock = self._clock_monomial(system, {system.num_parameters - self.r})
            if not rescale_clock and clock != system.independent_variable:
                return ReductionScheme.GENERAL
        elif scheme == ReductionScheme.DEP_VAR and not include_auxiliaries:
            normalised, _, _ = self._dropped_columns(
                system, scheme, normalise_parameters=normalise_parameters)
            if len(normalised) < self.r:
                return ReductionScheme.GENERAL
        return scheme

    def expected_symbol_count(self, scheme=None, include_auxiliaries=True,
                                normalise_parameters=True, rescale_clock=True):
        '''
        How many symbols the reduction of this translator's system will have, worked out
        without reducing it.

        A reduction rewrites every equation, which for a large system is most of the
        time it takes, while the count needs only the multiplier.  So this is the one
        report that answers for any options rather than only for :meth:`translate`'s: a
        sweep over many systems can count without reducing them.  It agrees with
        ``len(translate(...).symbols)`` for the same options.

        The count is scheme-dependent, with :math:`n` the number of symbols of the system
        -- the independent variable included -- and :math:`r` the number of scaling
        symmetries:

        =========================================  ===========================
        scheme                                     symbols
        =========================================  ===========================
        parameter                                  :math:`n - r`
        dependent-variable                         :math:`n - r'`
        general, with auxiliaries                  :math:`1 + (r - r') + (n - r - c)`
        general, neither step                      :math:`n + 1 - c`
        general, ``include_auxiliaries=False``        :math:`n - r + 1 - c`
        =========================================  ===========================

        where :math:`r'` is how many auxiliaries are monomials in the parameters alone and
        so are normalised away, and :math:`c` is 1 when a column is taken as the clock in
        place of the independent variable and 0 otherwise.  Rescaling the clock takes an
        invariant :math:`k t`, with :math:`k` a monomial in the parameters, and a column
        equal to :math:`t` is taken as the clock whether or not the clock is rescaled.

        **Where the general scheme's extra one comes from, and where it goes.**  It keeps
        the original independent variable, and that is the :math:`+1`.  The remaining
        :math:`n` are a full change of variables -- :math:`r` auxiliaries and :math:`n - r`
        invariants -- so with neither step the count is :math:`1 + r + (n - r)`.  Dropping
        the auxiliaries removes exactly :math:`r`, giving :math:`n - r + 1`.

        Identifying a clock invariant with the retained independent variable spends that
        :math:`+1`: the extra variable and one invariant turn out to be the same quantity,
        so :math:`c = 1` makes the general scheme's :math:`+1` a :math:`+0`.  Under the
        parameter scheme that always happens, which is the sense in which that scheme is
        the case where nothing is left over; under the general scheme it is a fact to be
        computed, and :meth:`_dropped_columns` computes it: the invariant :math:`k t`
        when the clock is rescaled, and under every option a column that is :math:`t`
        itself.

        The parameter scheme has no :math:`+1` because nothing is kept: its :math:`r`
        auxiliaries are normalised to 1 and discarded, and the invariant that is a rescaled
        clock *becomes* the new independent variable rather than joining one.  So
        :math:`(p - r)` parameters, one clock and :math:`q` dependents, which is
        :math:`n - r`.

        Under the general scheme a rescaled clock can therefore appear *alongside* the
        original one -- prey-predator keeps :math:`t` and also carries :math:`k t / h` as a
        variable with an equation.  It need not: in Hubert & Labahn 6.6 both invariants
        involve a dependent variable, so there is no second clock, and the :math:`+1` is
        the retained :math:`t` all the same.  :meth:`indep_var_invariants` is what tells the
        two situations apart.

        Args:
            scheme (desr.ode_translation.ReductionScheme, optional): The scheme that will be used.  **Pass this
                whenever you choose the scheme yourself.**  Left out, it is the one
                :meth:`translate` would use with these options, which is only the right
                answer when :meth:`translate` does the choosing: calling
                :meth:`translate_general` on a system that :meth:`translate` would have
                given to another scheme is legal, and gives a different count.  Inferring
                where the caller had already chosen is a mistake that produces a plausible
                wrong number rather than an error, and it has been made twice in this
                library's history.
            include_auxiliaries (bool): Whether the auxiliaries will be kept.  The parameter
                scheme keeps none, and an explicit dependent-variable scheme keeps its
                own.
            normalise_parameters (bool): Whether the auxiliaries that are monomials in
                the parameters alone will be set to 1; that is what makes :math:`r'`
                nonzero.
            rescale_clock (bool): Whether an invariant that is the independent
                variable times a monomial in the parameters will be taken as the clock;
                that is what makes :math:`c` nonzero.

        Returns:
            int

        >>> equations = 'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> len(system.symbols), translator.r
        (9, 3)
        >>> translator.expected_symbol_count()
        6
        >>> len(translator.translate().symbols)
        6

        The general scheme has to be said rather than inferred.  Here all three auxiliaries
        are monomials in the parameters alone and the clock invariant is then identified
        with `t`, so it arrives at the same count as the parameter scheme:

        >>> translator.expected_symbol_count(scheme=ReductionScheme.GENERAL)
        6
        >>> len(translator.translate_general().symbols)
        6

        Turning both steps off gives Hubert & Labahn's count:

        >>> translator.expected_symbol_count(scheme='general',
        ...                                    normalise_parameters=False,
        ...                                    rescale_clock=False)
        10
        >>> len(translator.translate_general(normalise_parameters=False,
        ...                                  rescale_clock=False).symbols)
        10
        >>> translator.expected_symbol_count(scheme='general', include_auxiliaries=False)
        6
        >>> len(translator.translate_general(include_auxiliaries=False).symbols)
        6
        '''
        system = self._own_system()
        if scheme is None:
            scheme = self._scheme_for(include_auxiliaries, normalise_parameters, rescale_clock)
        else:
            scheme = ReductionScheme(scheme)

        n = len(system.symbols)

        if scheme == ReductionScheme.PARAMETER:
            return n - self.r
        # Read off `_dropped_columns` rather than recomputed, so the count and the
        # reduction cannot disagree about how many columns were spent.  Three ways to
        # spend one: normalised to 1, an invariant taken as the clock, or an auxiliary
        # that is the clock.  The dependent-variable scheme can only spend one the
        # first way.
        normalised, identified, clock_auxiliaries = self._dropped_columns(
            system, scheme, include_auxiliaries or scheme != ReductionScheme.GENERAL,
            normalise_parameters, rescale_clock)
        spent = len(normalised) + len(identified) + len(clock_auxiliaries)
        if scheme == ReductionScheme.DEP_VAR:
            return n - spent
        if not include_auxiliaries:
            return n - self.r + 1 - spent
        return n + 1 - spent



    def _refuse_parameter_incompatible(self, system):
        '''
        Refuse a system the parameter scheme does not fit.

        Raises:
            ValueError: If the multiplier does not have the parameter scheme's block form
                for this system's symbol order.
        '''
        if self._is_translate_parameter_compatible(system):
            return
        p = system.num_parameters
        err_str = ['System is not compatible for parameter translation.']
        err_str.append('System may not be ordered properly. Must be parameters, independent, dependent. Order is: {}'.format(system.symbols))
        err_str.append('Transformation may not be appropriate. Should be 0, 0, I. Transformation is:')
        err_str.append(repr(self.herm_mult_i[p:, :]))
        err_str.append(repr(self.herm_mult_n[p:, :p - self.r]))
        err_str.append(repr(self.herm_mult_n[p:, p - self.r:]))
        raise ValueError('\n'.join(err_str))

    def translate_parameter(self):
        ''' Translate according to parameter scheme '''
        system = self._own_system()
        self._refuse_zero_scales(system, ReductionScheme.PARAMETER)

        self._refuse_parameter_incompatible(system)
        to_sub = self.substitutions()

        variable_map = self._parameter_scheme_variable_map()
        new_indep = variable_map[system.independent_variable]

        new_deriv_dict = {}
        # derivative_dict holds only the variables that have an equation, so the parameters
        # are already absent and need no skipping.
        for var, deriv in system.derivative_dict.items():
            Var = variable_map[var]
            # the chain rule makes substitution more complicated
            derivative_factor = (to_sub[var] / Var) * (new_indep / to_sub[system.independent_variable])

            new_deriv_dict[Var] = (deriv.subs(to_sub) / derivative_factor).expand()

        # Build the reduced system from the symbols the reduction is known to produce,
        # rather than from the symbols that happen to survive into the right-hand sides.
        # An invariant parameter that cancels out of every equation is still a symbol of
        # the reduced system -- it is one of the n - r coordinates, and the substitutions
        # returned by substitutions() refer to it -- but inferring the
        # symbols from the expressions, as ODESystem.from_dict does, would lose it.
        dependents = [variable_map[var] for var in system.dependents]
        new_constants = self._new_constants(system)
        new_variables = [new_indep] + dependents + new_constants
        new_derivatives = ([new_deriv_dict[new_indep]]
                           + [new_deriv_dict[var] for var in dependents]
                           + [None] * len(new_constants))

        # This scheme normalises every auxiliary, so it records the units it chose like
        # the others do.  The auxiliaries themselves are discarded, which is a separate
        # fact and the reason `auxiliary_names` is empty here; what `normalisations`
        # reports is which *original* symbols the choice pins, and those exist either way.
        forward_monomials = (list(scale_action(system.symbols, self.herm_mult_i))
                            + list(scale_action(system.symbols, self.herm_mult_n)))
        reduced_system = ODESystem._from_variables(new_variables, new_derivatives, indep_var=new_indep,
                                   is_reduced=True,
                                   scheme=ReductionScheme.PARAMETER,
                                   reduction_scaling_matrix=self.scaling_matrix,
                                   normalisations=self._normalisations_made(),
                                   named_symbols=self._named_symbols_for(
                                       system, ReductionScheme.PARAMETER),
                                   original_system=system.copy(),
                                   forward_monomials=forward_monomials)
        # Before the symbols are ordered, which assumes their names are distinct.
        self._refuse_repeated_names(reduced_system.symbols)
        reduced_system.default_order_symbols()

        # By the one rule every scheme uses: a reduced symbol starts where its monomial
        # does.  Here every reduced dependent is one dependent times parameters, so none
        # of that rule's refusals can arise.
        if system.initial_conditions:
            denotes = reduced_system.named_symbols
            named = [symbol for symbol in reduced_system.symbols if symbol != new_indep]
            new_initial_conditions = self._reduced_initial_conditions(
                system, named, [denotes[symbol] for symbol in named], [], to_sub)
            reduced_system.update_initial_conditions(new_initial_conditions)

        self._carry_constraints(system, reduced_system, to_sub)

        reduced_system = _rename_indep_var(reduced_system, new_indep)

        # Last, because a value is checked against the constraints just added, and because
        # it is derived from everything above rather than carried through it.
        reduced_system.update_parameter_values(
            self._propagated_parameter_values(system, reduced_system,
                                              ReductionScheme.PARAMETER))

        self._refuse_name_clashes(system, reduced_system)
        return self._with_definitions(reduced_system)

    @staticmethod
    def _carry_constraints(system, reduced, to_sub, clock=None):
        '''
        Write each of the system's constraints in the reduced symbols, and add it.

        Every scheme carries them, by the same rewrite.  A constraint relates parameters
        and its two sides scale alike -- it is one of the expressions the scaling is
        computed from -- so writing each original symbol as the monomial `to_sub` gives it
        turns the relation into the same relation among the reduced parameters.

        If the multiplier writes a parameter the constraint relates through an invariant
        that involves a variable, as a column operation that mixes a variable into a
        parameter group does, the rewritten relation involves variables of the reduced
        system.  A constraint relates parameters, so the reduction is refused.

        Args:
            system (ODESystem): The system being reduced.
            reduced (ODESystem): The reduced system, which gains the constraints.
            to_sub (dict): Each original symbol in the reduced symbols.
            clock (sympy.Symbol, optional): What the reduced clock will be called, to
                name it in a refusal where `to_sub` holds a placeholder for it.

        Raises:
            ValueError: If a constraint, rewritten, involves a variable.
        '''
        parameters = set(reduced.parameters)
        for constraint in system.constraints:
            sides = [side.subs(to_sub, simultaneous=True)
                     for side in (constraint.lhs, constraint.rhs)]
            moving = set().union(*(side.free_symbols for side in sides)) - parameters
            if moving:
                shown = {dummy: clock for side in sides
                         for dummy in side.atoms(sympy.Dummy)} if clock is not None else {}
                lhs, rhs = (side.subs(shown) for side in sides)
                variables = sorted({shown.get(symbol, symbol) for symbol in moving}, key=str)
                raise ValueError(
                    'The constraint {} = {} cannot be carried into the reduced system: in '
                    'its symbols it reads {} = {}, which involves the variable{} {}.  A '
                    'constraint relates parameters, and this Hermite multiplier writes a '
                    'parameter it relates through an invariant that involves a variable, '
                    'as a column operation that mixes a variable into a parameter group '
                    'does.  Undo that operation, or remove the constraint before '
                    'reducing.'.format(
                        constraint.lhs, constraint.rhs, lhs, rhs,
                        '' if len(variables) == 1 else 's',
                        ', '.join(map(str, variables))))
            reduced.add_constraint(*sides)

    def _propagated_parameter_values(self, system, reduced_system, scheme,
                                     include_auxiliaries=True):
        '''
        The values of the reduced system's parameters, worked out from the original's.

        Every symbol of a reduced system stands for a monomial in the original symbols, so
        its value is known exactly when that monomial's is -- which makes this a derived
        fact rather than one the caller restates.  It is how a value of zero reaches the
        reduced system: the parameter whose monomial holds the zero-valued symbol in its
        numerator is itself zero.

        Read off :meth:`named_symbols` rather than by pairing names with monomials here,
        because that pairing is the one thing which differs between the three schemes --
        the parameter scheme has only invariants, while the other two keep the clock and
        then the auxiliaries.  One place gets that right and everything else asks it.

        `scheme` is passed rather than inferred: a caller may reach for
        :meth:`translate_general` on a system that :meth:`scheme` would answer
        ``PARAMETER`` for, and then the names would be the wrong ones.

        Only reduced *parameters* are given values.  The clock and the dependents are
        variables, so a value for one would be a category error -- and a known zero can
        settle a monomial that names a dependent, so they have to be filtered rather than
        assumed to come out unknown.

        Nothing divides by zero here, because :meth:`_refuse_zero_scales` has already
        refused a zero value for any symbol a denominator names.

        Returns:
            dict: {reduced parameter: value}, for those that are known.
        '''
        values = system.parameter_values
        if not values:
            return {}

        # Read off the reduced system's own record rather than recomputing it here.
        # Recomputing means restating the options the reduction ran with, and a restatement
        # that drifts produces names for a reduction nobody performed -- which is how this
        # paired `x_1` with a monomial from a different reduction and then could not find it.
        recorded = reduced_system.named_symbols
        if recorded is None:
            recorded = self._named_symbols_for(system, scheme, include_auxiliaries)

        parameters = set(reduced_system.parameters)
        propagated = {}
        for name, monomial in recorded.items():
            if name not in parameters:
                continue
            value = monomial.subs(values)
            if value.is_number:
                propagated[name] = value
        return propagated



    def translate_dep_var(self, *, normalise_parameters=True):
        '''
        Given a system of ODEs, translate the system into a simplified version. Assume we are only working on
        symbols other than the independent variable.

        Args:
            normalise_parameters (bool): Whether to set the parameter auxiliaries to 1, as
                :meth:`translate_general` describes.  There is no ``rescale_clock``: under
                this scheme the scaling leaves the independent variable alone, so the
                clock is already invariant and there is nothing to rescale it to.

        :rtype: ODESystem

        >>> equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.translate_dep_var()
        dt/dt = 1
        dxi_1/dt = xi_1*(-nu_1 - 1)
        dnu_1/dt = nu_1*(1 + 1/t)

        The scaling matrix may be written over the symbols other than the independent
        variable, as Hubert & Labahn write this example's.  That is the same scaling
        as the one with a zero column for the independent variable.  The invariant is the
        same; the auxiliary here is :math:`z_1` where the one above is :math:`1/z_1`,
        because each translator's multiplier is the normal one for its own matrix:

        >>> ODETranslator(system, scaling_matrix=sympy.Matrix([[1, -1]])).translate_dep_var()
        dt/dt = 1
        dxi_1/dt = xi_1*(nu_1 + 1)
        dnu_1/dt = nu_1*(1 + 1/t)
        '''
        system = self._own_system()
        self._refuse_zero_scales(system, ReductionScheme.DEP_VAR,
                                 normalise_parameters=normalise_parameters)
        # This scheme is for a scaling that does not act on the independent variable.
        if not self.scaling_matrix[:, system.independent_variable_index].is_zero_matrix:
            raise ValueError('The independent variable of\n{}\nis acted on by\n{}.'.format(system, self))

        # The same scaling over the symbols other than the independent variable.
        reduced_scaling = self._dep_var_translator(system)

        # y = sympy.Matrix(scale_action(system.symbols, self.herm_mult_n))
        #print 'y = ', sympy.Matrix(scale_action(system.symbols, self.herm_mult_n))
        # Every column's name, from the one place that names them, so that what this
        # builds and what the reports say cannot differ.  This scheme identifies nothing,
        # so none is left out.
        auxiliary_names, invariant_names = self._names_by_column(
            system, ReductionScheme.DEP_VAR, normalise_parameters=normalise_parameters)
        # Before any equation is written in these names, in which a kept symbol and a
        # generated one of the same name could not be told apart.
        self._refuse_repeated_names(invariant_names + auxiliary_names)

        system_var_no_indep = list(system.symbols)
        system_var_no_indep.pop(system.independent_variable_index)
        to_sub = dict(zip(system_var_no_indep, scale_action(invariant_names, reduced_scaling.inv_herm_mult_d)))
        system_derivatives = _rates_of_change(system)
        # fywd = F(y^(W_d)) in Hubert Labahn
        fywd = sympy.Matrix([(f / v).subs(to_sub, simultaneous=True).expand() for v, f in
                            zip(system.symbols, system_derivatives)]).T
        fywd.col_del(system.independent_variable_index)
        dydt = _scaled_rates(invariant_names, fywd * reduced_scaling.herm_mult_n)
        dxdt = _scaled_rates(auxiliary_names, fywd * reduced_scaling.herm_mult_i)

        # The dependent-variable scheme's columns are indexed by the symbols other than the
        # independent variable, so that is what the monomials are built from -- and why none
        # of them can involve the clock.
        dynamic = set(system.dependents)
        moving_rows = [i for i, variable in enumerate(system_var_no_indep)
                       if variable in dynamic]
        aux_monomials = list(scale_action(system_var_no_indep, reduced_scaling.herm_mult_i))
        inv_monomials = list(scale_action(system_var_no_indep, reduced_scaling.herm_mult_n))

        normalised_columns, _, _ = self._dropped_columns(
            system, ReductionScheme.DEP_VAR,
            normalise_parameters=normalise_parameters)
        applied = self._normalisations_made(normalise_parameters)

        kept_auxiliaries = [name for column, name in enumerate(auxiliary_names)
                            if column not in normalised_columns]
        named = kept_auxiliaries + list(invariant_names)
        monomials = ([aux_monomials[column] for column in range(len(auxiliary_names))
                      if column not in normalised_columns] + inv_monomials)
        dxdt_kept = [rate for column, rate in enumerate(dxdt)
                     if column not in normalised_columns]

        # By the same rule as the general scheme, and with the same refusals.
        new_initial_conditions = self._reduced_initial_conditions(
            system, named, monomials, kept_auxiliaries, to_sub)

        new_variables = [system.independent_variable] + named
        rates = _classify_reduced_derivatives(
            named, monomials, list(dxdt_kept) + list(dydt), dynamic)
        new_derivatives = [sympy.sympify(1)] + rates

        reduced = ODESystem._from_variables(new_variables, new_derivatives,
                            indep_var=system.independent_variable, is_reduced=True,
                            scheme=ReductionScheme.DEP_VAR,
                            reduction_scaling_matrix=self.scaling_matrix,
                            auxiliary_names=kept_auxiliaries,
                            normalisations=applied,
                            named_symbols=self._named_symbols_for(
                                system, ReductionScheme.DEP_VAR,
                                normalise_parameters=normalise_parameters),
                            original_system=system.copy(),
                            forward_monomials=aux_monomials + inv_monomials)
        # This scheme identifies nothing with the clock -- its multiplier is written in the
        # symbols other than the independent variable, so none of its invariants can turn
        # out to be one -- and so it keeps the system's own clock unless told otherwise.
        # Renamed once the initial conditions mention the parameters they state, since a
        # renaming keeps only the symbols something mentions.
        if new_initial_conditions:
            reduced.update_initial_conditions(new_initial_conditions)
        self._carry_constraints(system, reduced, to_sub)
        reduced = _rename_indep_var(reduced, self._clock_name_for(system, (), ()))
        reduced.update_parameter_values(
            self._propagated_parameter_values(system, reduced,
                                              ReductionScheme.DEP_VAR))
        self._refuse_name_clashes(system, reduced)
        return self._with_definitions(reduced)

    def translate_general(self, *, include_auxiliaries=True,
                          normalise_parameters=True, rescale_clock=True):
        '''
        The most general reduction scheme.
        If there are :math:`n` symbols (the independent variable included), the reduced
        system has the :math:`n - r` invariants, the :math:`r` auxiliaries and the original
        independent variable: :math:`n + 1` symbols before either step below.

        Two further steps run by default, each of which can be turned off.  Both are
        departures from :cite:`Hubert2013c`, who treat normalisation as all-or-nothing.
        With both off the reduction is theirs, except where a column of the multiplier is
        the independent variable itself, which happens when the scaling leaves time alone.
        That column is taken as the clock under every option, so the count is :math:`n`
        and the result is the dependent-variable scheme's.

        **Normalising the parameter auxiliaries** (`normalise_parameters`).  An auxiliary
        that is a monomial in the original parameters alone is constant, so it can be set
        to 1 -- a choice of units, which :meth:`normalisations` records in the caller's own
        symbols.  It appears in no equation, :cite:`Hubert2013c` (16)-(17), so this cannot
        change the dynamics; what it changes is that those symbols stop being reported as
        parameters of a system whose equations never mention them.

        **Identifying a clock invariant with the independent variable**
        (`rescale_clock`).  Once the units are chosen an invariant such as
        :math:`k_{23} t` may *be* :math:`t`, and then it is a second name for a variable
        the reduced system already carries.  Its equation reads :math:`dt/dt = 1`, which
        the system already has.  The two names become one, which is what removes the
        general scheme's :math:`+1`.

        The surviving name is `tau`, not the system's own.  What the
        reduced system integrates against is now :math:`k_{23} t`, and calling that
        :math:`t` would make the clock the one symbol this reduction reports wrongly.  A
        reduction that identifies nothing -- normalising nothing, told not to identify, or
        a system such as Hubert & Labahn 6.6 whose clock invariants all involve a dependent
        variable -- keeps :math:`t`, because there :math:`t` still means :math:`t`.

        **Initial conditions.**  A reduced symbol denotes a monomial in the original
        symbols, and its initial value is that monomial at the start: the independent
        variable at 0 and each dependent variable at its initial value.  That is an
        invariant monomial in the parameters, so it is stated in the reduced parameters.
        An invariant that is the independent variable times parameters starts at 0.

        Some reduced symbols have no such value, and a system whose initial conditions
        would have to pass through one is refused with a :class:`ValueError` that names
        it: an invariant that involves the independent variable together with a dependent
        variable that has an initial condition; an auxiliary that changes in time, which
        is a dependent variable used as a unit; an invariant that involves one dependent
        variable with an initial condition and another without; and an invariant that
        divides by a dependent variable whose initial value is 0.  Which invariants a
        reduction has depends on the symbol order and on
        :meth:`multiplier_add_columns`, so another choice may carry over where one does
        not.

        Args:
            include_auxiliaries (bool): Whether to keep the auxiliaries.  With
                :const:`False` the reduction drops every auxiliary.  The parameter ones are
                still set to 1, and recorded in :attr:`normalisations`, and the clock is
                taken as it would be otherwise, so the count is :math:`n - r + 1 - c`, as
                :meth:`expected_symbol_count` sets out -- discussed in remark 3.2 of the
                second arXiv version of desr's own paper.
            normalise_parameters (bool): Whether to set the parameter auxiliaries to 1.
            rescale_clock (bool): Whether to take an invariant that is the
                independent variable times parameters as the clock.  Such an invariant
                :math:`\\tau = k t` has :math:`t\\,d/dt = \\tau\\,d/d\\tau`, so the reduced
                system can be written against it and then has no :math:`t`.  This does
                not depend on `normalise_parameters`.  Off, the reduced system keeps
                :math:`t`, with :math:`k t` beside it as an invariant; a column that is
                :math:`t` itself is the clock either way.

        :rtype: ODESystem

        >>> equations = 'dn/dt = n*( r*(1 - n/K) - k*p/(n+d) );dp/dt = s*p*(1 - h*p / n)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)

        All three auxiliaries are monomials in the original parameters, so all three are
        normalised.  The invariant `k*t/h` is the clock times parameters, so it is taken
        as the clock.
        What is left is autonomous, its equations use every parameter it reports, and it
        is integrated against `tau`, which is what `k*t/h` is now called:

        >>> translator.translate_general()
        dtau/dtau = 1
        dnu_1/dtau = -kappa_2*nu_1**2 + kappa_2*nu_1 - nu_1*nu_2/(kappa_1 + nu_1)
        dnu_2/dtau = kappa_3*nu_2 - kappa_3*nu_2**2/nu_1
        parameters: kappa_1, kappa_2, kappa_3

        The units that were chosen are recorded, in the caller's own symbols:

        >>> translator.translate_general().normalisations
        {K: 1, h: 1, k: 1}

        That is the parameter scheme's reduction wearing the general scheme's names, which
        is what it means for a system to be parameter-compatible.  The clock is the one
        name the two schemes share, because the two reductions rescale time the same way:

        >>> translator.translate_parameter()
        dtau/dtau = 1
        dnu_1/dtau = -kappa_2*nu_1**2 + kappa_2*nu_1 - nu_1*nu_2/(kappa_1 + nu_1)
        dnu_2/dtau = kappa_3*nu_2 - kappa_3*nu_2**2/nu_1
        parameters: kappa_1, kappa_2, kappa_3

        With both steps off it is Hubert & Labahn's reduction, where the auxiliaries are
        carried and reported among the reduced system's parameters:

        >>> translator.translate_general(normalise_parameters=False,
        ...                              rescale_clock=False)
        dt/dt = 1
        dtau/dt = tau/t
        dnu_1/dt = nu_1*(-kappa_2*nu_1*tau + kappa_2*tau - nu_2*tau/(kappa_1 + nu_1))/t
        dnu_2/dt = nu_2*(kappa_3*tau - kappa_3*nu_2*tau/nu_1)/t
        parameters: mu_1, mu_2, mu_3, kappa_1, kappa_2, kappa_3

        >>> translator.translate_general(include_auxiliaries=False)
        dtau/dtau = 1
        dnu_1/dtau = -kappa_2*nu_1**2 + kappa_2*nu_1 - nu_1*nu_2/(kappa_1 + nu_1)
        dnu_2/dtau = kappa_3*nu_2 - kappa_3*nu_2**2/nu_1
        parameters: kappa_1, kappa_2, kappa_3

        The auxiliaries a reduction keeps are recorded whatever kind they turn out to be:

        >>> reduced = translator.translate_general(normalise_parameters=False)
        >>> reduced.auxiliary_names
        (mu_1, mu_2, mu_3)
        >>> reduced.scheme, reduced.reduction_scaling_matrix.rows
        (ReductionScheme.GENERAL, 3)

        With initial conditions, each reduced dependent starts at the value of its
        monomial at the start.  Here ``nu_1`` is ``z/z_0``:

        >>> decay = ODESystem.from_equations(['dz/dt = -k*z'])
        >>> decay.update_initial_conditions({'z': 'z_0'})
        >>> ODETranslator(decay).translate_general()
        dtau/dtau = 1
        dnu_1/dtau = -nu_1
        nu_1(0) = 1
        '''
        system = self._own_system()
        self._refuse_zero_scales(system, ReductionScheme.GENERAL, include_auxiliaries,
                                 normalise_parameters, rescale_clock)
        # y = sympy.Matrix(scale_action(system.symbols, self.herm_mult_n))
        #print 'y = ', sympy.Matrix(scale_action(system.symbols, self.herm_mult_n))
        # Every column's name, from the one place that names them; the columns left out
        # are decided further down.
        auxiliary_names, invariant_names = self._names_by_column(
            system, ReductionScheme.GENERAL, include_auxiliaries, normalise_parameters,
            rescale_clock)
        # Before any equation is written in these names, in which a kept symbol and a
        # generated one of the same name could not be told apart.
        self._refuse_repeated_names(
            invariant_names + (auxiliary_names if include_auxiliaries else []))

        # `include_auxiliaries=False` drops every auxiliary, so no auxiliary column is spent
        # here; the clock is still taken, and the normalisations still recorded below.
        normalised_columns, identified_columns, clock_auxiliary_columns = (
            self._dropped_columns(
                system, ReductionScheme.GENERAL, include_auxiliaries,
                normalise_parameters, rescale_clock))
        # A column that becomes the clock is named after it, and the clock may be the very
        # `t` the rates below are written in.  Each is worked with under a placeholder,
        # which the change of clock removes.
        for column in identified_columns:
            invariant_names[column] = sympy.Dummy('clock')
        for column in clock_auxiliary_columns:
            auxiliary_names[column] = sympy.Dummy('clock')

        to_sub = dict(zip(system.symbols, scale_action(invariant_names, self.inv_herm_mult_d)))
        system_derivatives = _rates_of_change(system)

        # fywd = F(y^(W_d)) in Hubert Labahn
        fywd = sympy.Matrix([(system.independent_variable * f / v).subs(to_sub, simultaneous=True).expand() for v, f in
                            zip(system.symbols, system_derivatives)]).T
        dydt = _scaled_rates(invariant_names, fywd * self.herm_mult_n,
                             divide_by=system.independent_variable)

        if include_auxiliaries:
            dxdt = _scaled_rates(auxiliary_names, fywd * self.herm_mult_i,
                                 divide_by=system.independent_variable)

        dynamic = set(system.dependents) | {system.independent_variable}
        # Recorded as every scheme records them.  Without the auxiliaries the parameter
        # ones are dropped rather than kept, but they are still the units the reduction is
        # in: set to 1, not left unsaid.
        applied = self._normalisations_made(normalise_parameters)

        # An auxiliary that is the clock outright and the retained independent variable
        # are one quantity, so every mention of the one becomes a mention of the other.
        to_indep = {auxiliary_names[column]: system.independent_variable
                    for column in clock_auxiliary_columns}

        # An invariant taken as the clock is a change of independent variable.  With
        # tau = k t^e the rates above are d/dt = (e tau / t) d/dtau, so each is divided
        # by e tau / t.  They are y F(y) / t, so the t cancels and none is left.  From
        # there on the old clock's symbol stands for tau, until the system is renamed.
        new_clock = None
        if identified_columns:
            column = min(identified_columns)
            new_clock = invariant_names[column]
            exponent = self.herm_mult_n[system.independent_variable_index, column]
            clock_rate = exponent * new_clock / system.independent_variable
            if sympy.simplify(dydt[column] - clock_rate) != 0:
                raise AssertionError(
                    'the invariant {} taken as the clock has rate {}, not {}'.format(
                        new_clock, dydt[column], clock_rate))

        def substitute_identified_invariants(rate):
            '''Change the clock, or substitute the clock auxiliary, then expand: sympy
            will not cancel the 1/t the rates carry without distributing over the sum.
            Expanding is what makes the system visibly autonomous.'''
            if rate is None:
                return rate
            if new_clock is not None:
                rate = (rate / clock_rate).expand()
                if rate.has(system.independent_variable):
                    rate = sympy.simplify(rate)
                if rate.has(system.independent_variable):
                    raise AssertionError(
                        'the rate {} still involves {} after the change of clock'.format(
                            rate, system.independent_variable))
                return rate.subs(new_clock, system.independent_variable).expand()
            return rate.subs(to_indep).expand() if to_indep else rate

        # scale_action against system.symbols, the symbols the reduction is written in.
        aux_monomials = list(scale_action(system.symbols, self.herm_mult_i))
        inv_monomials = list(scale_action(system.symbols, self.herm_mult_n))

        named, monomials, rates, kept_auxiliaries = [], [], [], []
        if include_auxiliaries:
            for column, name in enumerate(auxiliary_names):
                if column in normalised_columns or column in clock_auxiliary_columns:
                    continue
                kept_auxiliaries.append(name)
                named.append(name)
                monomials.append(aux_monomials[column])
                rates.append(substitute_identified_invariants(dxdt[column]))
        for column, name in enumerate(invariant_names):
            if column in identified_columns:
                continue
            named.append(name)
            monomials.append(inv_monomials[column])
            rates.append(substitute_identified_invariants(dydt[column]))

        # Dropping a normalised auxiliary needs no substitution because nothing refers to
        # it: by Hubert & Labahn (16)-(17) no invariant's equation involves an auxiliary
        # and no auxiliary's involves another.  Checked rather than assumed, because the
        # whole step rests on it.
        normalised = {auxiliary_names[column] for column in normalised_columns}
        for name, rate in zip(named, rates):
            if rate is not None and rate.free_symbols & normalised:
                raise AssertionError(
                    'the equation for {} refers to the normalised auxiliary {}, so '
                    'normalising it is not the bookkeeping it is taken to be'.format(
                        name,
                        ', '.join(sorted(map(str, rate.free_symbols & normalised)))))

        new_initial_conditions = self._reduced_initial_conditions(
            system, named, monomials, kept_auxiliaries, to_sub)

        new_variables = [system.independent_variable] + named
        assert len(new_variables) == len(rates) + 1 == self.expected_symbol_count(
            ReductionScheme.GENERAL, include_auxiliaries,
            normalise_parameters=normalise_parameters,
            rescale_clock=rescale_clock)

        new_derivatives = ([sympy.sympify(1)]
                           + _classify_reduced_derivatives(named, monomials, rates, dynamic))

        reduced = ODESystem._from_variables(new_variables, new_derivatives,
                            indep_var=system.independent_variable, is_reduced=True,
                            scheme=ReductionScheme.GENERAL,
                            reduction_scaling_matrix=self.scaling_matrix,
                            auxiliary_names=kept_auxiliaries,
                            normalisations=applied,
                            named_symbols=self._named_symbols_for(
                                system, ReductionScheme.GENERAL, include_auxiliaries,
                                normalise_parameters, rescale_clock),
                            original_system=system.copy(),
                            forward_monomials=aux_monomials + inv_monomials)
        # Renamed once the initial conditions mention the parameters they state, since a
        # renaming keeps only the symbols something mentions.
        if new_initial_conditions:
            reduced.update_initial_conditions(new_initial_conditions)
        self._carry_constraints(system, reduced, to_sub, clock=self._reduced_clock(
            system, identified_columns, clock_auxiliary_columns))
        reduced = _rename_indep_var(reduced, self._clock_name_for(
            system, identified_columns, clock_auxiliary_columns))
        reduced.update_parameter_values(
            self._propagated_parameter_values(system, reduced,
                                              ReductionScheme.GENERAL,
                                              include_auxiliaries))
        self._refuse_name_clashes(system, reduced)
        return self._with_definitions(reduced)

    def _reduced_initial_conditions(self, system, named, monomials, kept_auxiliaries,
                                    to_sub):
        '''
        The initial conditions of a reduction, under whichever scheme.

        One rule, and one place for its refusals.  The three schemes differ in which
        monomials their reduced symbols denote and not in what an initial value is.

        A reduced symbol denotes a monomial in the original symbols.  Its initial value is
        that monomial at the start: the independent variable at 0 and each dependent
        variable at its initial value.  That is a monomial in the original parameters, and
        it is an invariant, so it can be written in the reduced parameters.

        Four kinds of reduced symbol have no initial value of that form, and a system
        whose initial conditions would have to pass through one is refused:

        * an invariant that involves the independent variable together with a dependent
          variable.  At the start it is 0 or undefined whatever the data, so the initial
          condition would be lost;
        * an auxiliary that changes, which is a dependent variable or the independent
          variable used as a unit;
        * an invariant that involves a dependent variable with an initial condition and
          another without;
        * an invariant that divides by a dependent variable whose initial value is 0.

        Args:
            system (ODESystem): The system being reduced.
            named (list): The reduced symbols, other than the clock.
            monomials (list): What each denotes, in the original symbols.
            kept_auxiliaries (list): Those of ``named`` that are auxiliaries.
            to_sub (dict): Each original symbol as a monomial in the invariants' names,
                which is how an invariant is rewritten.

        Returns:
            dict: ``{reduced symbol: its initial value}``, in the reduced parameters.

        Raises:
            ValueError: If an initial condition does not carry over.
        '''
        given = system.initial_conditions
        if not given:
            return {}
        clock = system.independent_variable
        dependents = set(system.dependents)
        parameter_names = {name for name, monomial in zip(named, monomials)
                           if not monomial.free_symbols & (dependents | {clock})}

        def listed(symbols):
            return ', '.join(sorted(map(str, symbols)))

        def initial_values_of(variables):
            return listed(given[variable] for variable in variables)

        new_initial_conditions = {}
        position = {dependent: index for index, dependent in enumerate(given)}
        given_at = {}
        for name, monomial in zip(named, monomials):
            involved = monomial.free_symbols
            moving = involved & dependents
            started = moving & set(given)
            if name in kept_auxiliaries:
                if started:
                    raise ValueError(
                        'The initial condition for {} does not carry over: the '
                        'auxiliary {} = {} uses {} as a unit.  Put {} ahead of it in '
                        'the symbol order (`reorder_symbols`), so that the initial '
                        'value is the unit.'.format(
                            listed(started), name, monomial, listed(started),
                            initial_values_of(started)))
                continue
            if clock in involved:
                if started:
                    raise ValueError(
                        'The initial condition for {} does not carry over: the '
                        'invariant {} = {} involves {} as well, so its value at {} = 0 '
                        'does not depend on the initial condition.  Call '
                        '`isolate_clock()`, or put {} ahead of {} in the symbol '
                        'order (`reorder_symbols`).'.format(
                            listed(started), name, monomial, clock, clock,
                            initial_values_of(started), clock))
                if not moving:
                    if monomial.as_powers_dict()[clock] < 0:
                        raise ValueError(
                            'The invariant {} = {} is not defined at {} = 0, where the '
                            'initial conditions are given.'.format(name, monomial, clock))
                    new_initial_conditions[name] = sympy.Integer(0)
                continue
            if not started:
                continue
            if started != moving:
                raise ValueError(
                    'The invariant {} = {} involves {}, which has an initial condition, '
                    'and {}, which does not.  Give all of them initial conditions, or '
                    'none.'.format(name, monomial, listed(started),
                                   listed(moving - started)))
            powers = monomial.as_powers_dict()
            at_zero = sorted((dependent for dependent in started
                              if powers[dependent] < 0
                              and system.parameter_values.get(given[dependent]) == 0),
                             key=str)
            if at_zero:
                raise ValueError(
                    'The invariant {} = {} divides by {}, whose initial value is 0, so '
                    'it has no initial value.  Choose invariants that do not, with '
                    '`multiplier_add_columns`.'.format(name, monomial, listed(at_zero)))
            value = monomial.subs(given, simultaneous=True).subs(to_sub, simultaneous=True)
            if value.free_symbols - parameter_names:
                raise ValueError(
                    'The initial value of {} = {} is {}, which this choice of invariants '
                    'does not express in the reduced parameters alone.'.format(
                        name, monomial, value))
            new_initial_conditions[name] = value
            given_at[name] = min(position[dependent] for dependent in started)

        # In the order the caller gave them, with any clock invariant's 0 after.
        return {name: new_initial_conditions[name]
                for name in sorted(new_initial_conditions,
                                   key=lambda name: given_at.get(name, len(position)))}

    def _is_translate_parameter_compatible(self, system):
        '''
        Check whether a system satisfies the conditions of the parameter scheme of translation.

        The scheme needs each of the independent variable and the dependent variables to
        contribute exactly one invariant of its own, and the surplus parameters to become
        the reduced parameters.  That is what the block form below says, reading
        :math:`V = [V_i, V_n]` with :math:`p` parameters and :math:`m = 1 + q` the rest::

                       r aux        p - r          m
                     +-----------+-----------+-----------+
            p rows   |     *     |     *     |     *     |
                     +-----------+-----------+-----------+
            m rows   |     0     |     0     |    I_m    |
                     +-----------+-----------+-----------+

        The zero block says the scaling acts only through the parameters, leaving the
        independent and dependent variables unrescaled; the identity says each of them
        appears in exactly one invariant, with exponent one and in no other.

        Those rows are the **last** :math:`m`, which is why the symbols must be ordered
        :math:`(c, t, z)` -- see
        :meth:`~desr.ode_system.ODESystem.default_order_symbols`.  The order is not a
        free choice beside the Hermite normal form convention but the other half of it:
        under the mirrored convention the same blocks sit at the top and the order is
        :math:`(t, z, c)`.  Ordering the parameters last *here* would satisfy every block
        condition while putting the identity on parameters, so each parameter would get its
        own invariant and the independent variable would be smeared across several.  The
        test therefore pins which symbols occupy those rows, not merely the shape.
        '''
        p = system.num_parameters
        m = len(system.symbols) - p

        # First check our system's symbols are in the required order:
        # parameters, then the independent variable, then the dependents.
        if system.independent_variable_index != p:
            return False
        # Ask which symbols are the parameters, rather than which derivatives are zero: a
        # conserved variable's derivative is also zero, so testing the derivative would call
        # a system eligible as soon as one was ordered among the parameters.
        if p and set(system.symbols[:p]) != set(system.parameters):
            return False

        # Now check our transformation is valid: that V and W have the required forms.
        if not self.herm_mult_i[p:, :].is_zero_matrix:
            return False
        if not self.herm_mult_n[p:, p - self.r:] == sympy.eye(m):
            return False
        if not self.herm_mult_n[p:, :p - self.r].is_zero_matrix:
            return False

        if not (self.inv_herm_mult[p:, :] ==
                sympy.Matrix.hstack(sympy.zeros(m, p), sympy.eye(m))):
            return False

        return True

    def _parameter_scheme_variable_map(self):
        """
        Each variable of the system, the independent one first, to the name the parameter
        scheme gives the variable that replaces it.  The scheme lays the columns of
        :math:`V_n` out as the parameter invariants, the clock, then one column for each
        dependent in order, and this reads them so; no other scheme does, which is why it
        is :meth:`translate_parameter`'s own.  :meth:`substitutions` is the same question
        answered under every scheme.

        :rtype: dict
        """
        system = self._own_system()
        # The columns of V_n run (parameter invariants, the clock, the dependents), and
        # the parameter scheme's dependents are one to a column, in order.
        _, names = self._names_by_column(system, ReductionScheme.PARAMETER)
        first = system.num_parameters - self.r
        the_map = {system.independent_variable: names[first]}
        for variable, name in zip(system.dependents, names[first + 1:]):
            the_map[variable] = name
        return the_map

    def _new_constants(self, system):
        '''
        The invariant parameters of the reduced system, named by the naming scheme.

        There are :math:`p - r` of them, where :math:`p` is the number of parameters of the
        original system: the reduction normalises :math:`r` of them away.  This is the one
        place the list is built, so that :meth:`translate_parameter` and
        :meth:`substitutions` cannot disagree about what exists.

        Args:
            system (ODESystem): The system being reduced.

        :rtype: list of sympy.Symbol
        '''
        _, names = self._names_by_column(system, ReductionScheme.PARAMETER)
        return names[:system.num_parameters - self.r]

    def reverse_translate(self, variables):
        """
        Given the solutions of a reduced system, reverse translate them into solutions of the original system.

        The reverse is that of the scheme :meth:`translate` reduces this translator's system
        by, :meth:`scheme`, as for every report: :meth:`reverse_translate_parameter`,
        :meth:`reverse_translate_dep_var` or :meth:`reverse_translate_general`.  Each takes
        its own values, and a number of values that scheme's reverse does not take is
        refused, naming the scheme and what it takes.  A reduction made with options that
        send it to another scheme is reversed by that scheme's method.

        Args:
            variables (iter of sympy.Expression): Values of the reduced symbols, as the
                scheme's reverse takes them:

                - parameter scheme: all :math:`n`, in the order of
                  :meth:`forward_monomials`, auxiliaries first;
                - dependent-variable scheme: the :math:`n - 1` other than the
                  independent variable, auxiliaries first, or all :math:`n`;
                - general scheme: :math:`n + 1`, the independent variable first, then
                  the :math:`n` in the order of :meth:`forward_monomials`.

        :rtype: tuple

        The dependent variable scheme, on example 6.4 of :cite:`Hubert2013c`:

        >>> equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> system.reorder_symbols(['t', 'z_1', 'z_2'])
        >>> translator = ODETranslator(system, scaling_matrix=sympy.Matrix([[0, 1, -1]]),
        ...                            hermite_multiplier=sympy.Matrix([[0, 1, 0],
        ...                                                             [1, 0, 1],
        ...                                                             [0, 0, 1]]))
        >>> x0, y0 = sympy.var('x_0 y_0')
        >>> translator.reverse_translate((x0, y0))
        (x_0, y_0/x_0)

        The general scheme, on example 6.6, dispatched on the independent variable coming
        first.  This branch needs genuine solutions rather than bare symbols, since it
        checks that the reconstructed independent variable is a constant multiple of the
        reduced one; the paper's exact solution serves.

        >>> hl_6_6 = ODESystem(equations=['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...     'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> hl_6_6.reorder_symbols(['t', 'z_1', 'z_2'])
        >>> translator = ODETranslator(hl_6_6, scaling_matrix=sympy.Matrix([[3, -1, 5]]),
        ...                            hermite_multiplier=sympy.Matrix([[1, 1, -1],
        ...                                                             [2, 3, 2],
        ...                                                             [0, 0, 1]]))
        >>> exact = (sympy.var('t'),
        ...          sympy.sympify('c3/(t**(1/3)*(ln(t-c1)-ln(t)+c2)**(2/3))'),
        ...          sympy.sympify('c1/(t*(ln(t-c1)-ln(t)+c2))'),
        ...          sympy.sympify('t/(c1 - t)'))
        >>> translator.reverse_translate(exact) == translator.reverse_translate_general(exact)
        True

        The parameter scheme, on Michaelis-Menten, takes a value for every column:

        >>> mm = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...                                'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> translator = ODETranslator(mm)
        >>> translator.reverse_translate(translator.column_names())
        (mu_2, 1/(mu_1*mu_2), kappa_1/mu_1, kappa_2/mu_1, mu_1*tau, mu_2*nu_1, mu_2*nu_2)
        """
        scheme = self.scheme()
        n = self.scaling_matrix.shape[1]
        variables = tuple(variables)
        if scheme == ReductionScheme.PARAMETER:
            name = 'parameter'
            takes = {n: 'all {} values, in the order of forward_monomials()'.format(n)}
            reverse = self.reverse_translate_parameter
        elif scheme == ReductionScheme.DEP_VAR:
            name = 'dependent-variable'
            takes = {n - 1: '{} values, those other than the independent variable'.format(n - 1),
                     n: 'all {}'.format(n)}
            reverse = self.reverse_translate_dep_var
        else:
            name = 'general'
            takes = {n + 1: '{} values, the independent variable first and then the {} '
                            'in the order of forward_monomials()'.format(n + 1, n)}
            reverse = self.reverse_translate_general
        if len(variables) not in takes:
            raise ValueError(
                'This translator reduces by the {} scheme, whose reverse takes {}; {} {} '
                'given.'.format(name, ' or '.join(takes.values()), len(variables),
                                'was' if len(variables) == 1 else 'were'))
        return tuple(reverse(variables))

    def reverse_translate_parameter(self, variables):
        '''
        Given the solutions of a reduced system, reverse translate them into solutions of the original system.

        Args:
            variables (iter of sympy.Expression):
                Values of the reduced symbols in the multiplier's column order: the
                :math:`r` auxiliaries, then the parameter invariants, the clock, and the
                dependents' invariants -- the order of :meth:`forward_monomials`.

        Section 7.5 (Predator-Prey Model) of :cite:`Hubert2013c`.  There is no numbered
        Example 7.5 in that paper; the model is the one its section 7.5 works through,
        and its scaling symmetry is determined in that paper's Example 5.2.

        .. math::
            \\frac{dn}{dt} = n  \\left( r \\left(1 - \\frac{n}{K} \\right) - \\frac{k p}{n + d} \\right)

            \\frac{dp}{dt} = s p \\left(1 - \\frac{h p}{n} \\right)

        The paper normalises :math:`K`, :math:`h` and :math:`r` away and keeps :math:`d`,
        :math:`k` and :math:`s` as the reduced parameters.  With :math:`K`, :math:`h` and
        :math:`r` first in the order, the Hermite form desr computes gives that choice.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> system.symbols
        (K, d, h, k, r, s, t, n, p)
        >>> system.reorder_symbols(['K', 'h', 'r', 'd', 'k', 's', 't', 'n', 'p'])
        >>> translator = ODETranslator(system,
        ...                                            naming_scheme={'parameters': 'c', 'independent': 't', 'dependents': ['n','p']})
        >>> translator.translate_parameter()
        dt/dt = 1
        dn/dt = -c_2*n*p/(c_1 + n) - n**2 + n
        dp/dt = c_3*p - c_3*p**2/n
        parameters: c_1, c_2, c_3
        >>> translator.substitutions()
        {K: 1, h: 1, r: 1, d: c_1, k: c_2, s: c_3, t: t, n: n, p: p}

        The reduced values go in the multiplier's column order -- auxiliaries, then the
        parameter invariants, then the clock and the dependents -- and with every auxiliary
        1 the result is :meth:`substitutions`:

        >>> soln_reduced = sympy.var('x1, x2, x3, c0, c1, c2, t, n, p')
        >>> translator.reverse_translate_parameter(soln_reduced)
        Matrix([[x2, x2/x3, 1/x1, c0*x2, c1*x2/(x1*x3), c2/x1, t*x1, n*x2, p*x3]])
        '''
        return scale_action(variables, self.inv_herm_mult)

    def reverse_translate_dep_var(self, variables):
        '''
        Given the solutions of a (dep_var) reduced system, reverse translate them into solutions of the original system.

        Args:
            variables (iter of sympy.Expression): The solution auxiliaries :math:`x(t)` and solution invariants
                :math:`y(t)` of the reduced system.
                Ordered as auxiliaries followed by invariants.

        :rtype: tuple

        Example 6.4 from :cite:`Hubert2013c`.
        We will just take the matrices from the paper, rather than use our own
        (which are constructed using different conventions).

        .. math::
            \\frac{dz_1}{dt} = z_1 \\left( 1+ z_1 z_2 \\right)

            \\frac{dz_2}{dt} = z_2 \\left(\\frac{1}{t} - z_1 z_2 \\right)

        >>> equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> var_order = ['t', 'z_1', 'z_2']
        >>> system.reorder_symbols(var_order)
        >>> scaling_matrix = sympy.Matrix([[0, 1, -1]])
        >>> hermite_multiplier = sympy.Matrix([[0, 1, 0],
        ...                                    [1, 0, 1],
        ...                                    [0, 0, 1]])
        >>> translator = ODETranslator(system, scaling_matrix=scaling_matrix,
        ...                            hermite_multiplier=hermite_multiplier)
        >>> reduced = translator.translate_dep_var()
        >>> # Check reduction
        >>> answer = ODESystem.from_equations('dxi_1/dt = xi_1*(nu_1 + 1);dnu_1/dt = nu_1*(1 + 1/t)'.split(';'))
        >>> answer.reorder_symbols(['t', 'xi_1', 'nu_1'])  # the reduction's order
        >>> reduced == answer
        True
        >>> reduced
        dt/dt = 1
        dxi_1/dt = xi_1*(nu_1 + 1)
        dnu_1/dt = nu_1*(1 + 1/t)
        >>> t_var, c1_var, c2_var = sympy.var('t c_1 c_2')
        >>> reduced_soln = (c2_var*sympy.exp(t_var+c1_var*(1-t_var)*sympy.exp(t_var)),
        ...                 c1_var * t_var * sympy.exp(t_var))
        >>> original_soln = translator.reverse_translate_dep_var(reduced_soln)
        >>> original_soln == (reduced_soln[0], reduced_soln[1] / reduced_soln[0])
        True
        >>> original_soln
        (c_2*exp(c_1*(1 - t)*exp(t) + t), c_1*t*exp(t)*exp(-c_1*(1 - t)*exp(t) - t)/c_2)

        Giving all three reduced variables -- the auxiliary, then the invariants, of which
        the first is :math:`t` itself -- rebuilds all three originals:

        >>> x0, y0 = sympy.var('x_0 y_0')
        >>> translator.reverse_translate_dep_var((x0, t_var, y0))
        (t, x_0, y_0/x_0)
        '''
        if len(variables) == self.scaling_matrix.shape[1]:
            # All n reduced symbols, the independent variable's invariant among them: the
            # full inverse multiplier rebuilds all n originals, independent variable included.
            return type(variables)(scale_action(variables, self.inv_herm_mult))
        elif len(variables) == self.scaling_matrix.shape[1] - 1:
            return type(variables)(scale_action(variables, self.dep_var_inv_herm_mult()))
        else:
            raise ValueError('Incorrect number of values for reverse translation')


    def reverse_translate_general(self, variables):
        '''
        Given an iterable of symbols, or exprs, reverse translate into the original symbols.
        Here we expect t as the first variable, since we need to divide by it and substitute


        Given the solutions of a (general) reduced system, reverse translate them into solutions of the original system.

        Args:
            variables (iter of sympy.Expression): The independent variable :math:`t`,
                the solution auxiliaries :math:`x(t)` and
                the solution invariants :math:`y(t)` of the reduced system.
                Ordered as: independent variable, auxiliaries, then invariants.

        :rtype: tuple

        Example 6.6 from :cite:`Hubert2013c`.
        We will just take the matrices from the paper, rather than use our own
        (which are constructed using different conventions).

        .. math::
            \\frac{dz_1}{dt} = \\frac{z_1 \\left(z_1^5 z_2 - 2 \\right)}{3t}

            \\frac{dz_2}{dt} = \\frac{z_2 \\left(10 - 2 z_1^5 z_2 + \\frac{3 z_1^2 z_2}{t} \\right)}{3t}

        >>> equations = ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...              'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)']
        >>> system = ODESystem.from_equations(equations)
        >>> var_order = ['t', 'z_1', 'z_2']
        >>> system.reorder_symbols(var_order)
        >>> scaling_matrix = sympy.Matrix([[3, -1, 5]])
        >>> hermite_multiplier = sympy.Matrix([[1, 1, -1],
        ...                                    [2, 3, 2],
        ...                                    [0, 0, 1]])
        >>> translator = ODETranslator(system, scaling_matrix=scaling_matrix,
        ...                            hermite_multiplier=hermite_multiplier)
        >>> reduced = translator.translate_general()
        >>> # Quickly check the reduction
        >>> answer = ODESystem.from_equations(['dxi_1/dt = xi_1*(2*nu_1*nu_2/3 - 1/3)/t',
        ...                                    'dnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t',
        ...                                    'dnu_2/dt = nu_2*(nu_2 + 1)/t'])
        >>> answer.reorder_symbols(['t', 'xi_1', 'nu_1', 'nu_2'])  # the reduction's order
        >>> reduced == answer
        True
        >>> reduced
        dt/dt = 1
        dxi_1/dt = xi_1*(2*nu_1*nu_2/3 - 1/3)/t
        dnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t
        dnu_2/dt = nu_2*(nu_2 + 1)/t

        Check reverse translation:

        >>> reduced_soln = (sympy.var('t'),
        ...                 sympy.sympify('c_3/(t**(1/3)*(ln(t-c_1)-ln(t)+c_2)**(2/3))'),  # x
        ...                 sympy.sympify('c_1/(t*(ln(t-c_1)-ln(t)+c_2))'),  # y1
        ...                 sympy.sympify('t/(c_1 - t)'))  # y2
        >>> original_soln = translator.reverse_translate_general(reduced_soln)
        >>> original_soln_answer = [#reduced_soln[1] ** 3 / (reduced_soln[2] ** 2)  # x^3 / y1^2
        ...                         reduced_soln[2] / reduced_soln[1],  # y1 / x
        ...                         reduced_soln[1] ** 5 * reduced_soln[3] / reduced_soln[2] ** 4]  # x^5 y2 / y1^4
        >>> original_soln_answer = tuple([soln.subs({sympy.var('t'): sympy.sympify('t / (c_3**3 / c_1**2)')})
        ...                               for soln in original_soln_answer])
        >>> original_soln == original_soln_answer
        True
        >>> original_soln[0]
        c_1/(c_3*(c_1**2*t/c_3**3)**(2/3)*(c_2 - log(c_1**2*t/c_3**3) + log(c_1**2*t/c_3**3 - c_1))**(1/3))
        >>> original_soln[1]
        c_3**5*(c_1**2*t/c_3**3)**(10/3)*(c_2 - log(c_1**2*t/c_3**3) + log(c_1**2*t/c_3**3 - c_1))**(2/3)/(c_1**4*(-c_1**2*t/c_3**3 + c_1))
        '''
        if len(variables) != self.scaling_matrix.shape[1] + 1:
            raise ValueError('Incorrect number of values for reverse translation')

        system_indep_var_index = self._own_system().independent_variable_index
        indep_var, variables = variables[0], variables[1:]  # Indep var is always first in reverse translation only
        raw_solutions = scale_action(variables, self.inv_herm_mult)
        indep_const = raw_solutions[system_indep_var_index] / indep_var  # Shift up by 1 as our first variable is the independent variable
        raw_solutions.col_del(system_indep_var_index)

        # Check indep_const is independent of t
        indep_const_atoms = indep_const.atoms(sympy.Symbol)
        if indep_var in indep_const_atoms:
            raise ValueError('{} is not independent of the independent variable'.format(indep_const))
        # And if we can, the original symbols
        if (self.symbols_domain is not None) and len(set(self.symbols_domain).intersection(indep_const_atoms)):
            raise ValueError('{} is not independent of {}'.format(indep_const,
                                                                  set(self.symbols_domain).intersection(indep_const_atoms)))


        to_sub = {indep_var: indep_var / indep_const}
        solns = [soln.subs(to_sub) for soln in raw_solutions]
        return tuple(solns)

    def _validate_variables(self, variables, num_var, stem, use_domain_var):
        '''
        Make sure we have the right number of symbols if given, else make them up.
        If use_domain_var is True, then use the domain symbols before making up new ones.
        '''
        if variables is None:
            if use_domain_var and (self.symbols_domain is not None):
                variables = self.symbols_domain
            else:
                variables = tuple(_new_symbols(stem, num_var, 0))

        if len(variables) != num_var:
            raise ValueError('Expecting {} symbols not {}'.format(num_var, variables))
        return variables

    #: The directions :meth:`symbols_that_must_not_be_zero` answers for.
    NONZERO_DIRECTIONS = ('forward', 'reverse', 'round trip')

    def symbols_that_must_not_be_zero(self, direction):
        '''
        The symbols that must not be zero for this reduction to hold, in one direction or
        in both.

        A report, not a request: it is read off the multiplier as it currently stands, so
        a :meth:`multiplier_add_columns` changes the answer.  The
        :meth:`~desr.ode_system.ODESystem.require_same_dimension` family is the other way
        round -- there the caller asserts something, here the reduction says what follows
        from the columns that were chosen.

        Args:
            direction (str): ``'forward'``, ``'reverse'`` or ``'round trip'``.

        Returns:
            Forward, a tuple of the original symbols, in the system's order; reverse, a
            tuple of the reduced ones, in column order, so the result reads against
            :meth:`column_names`; round trip, a :class:`RoundTripSymbols` pair of the two,
            ``(original, reduced)``.

        **Forward**, original to reduced: the original symbols without which the reduction
        means nothing.  The scaling group is a torus acting where every coordinate is
        nonzero, so the change of variables lives there, and which symbols it needs is a
        sign condition on one **row** of the multiplier, with three cases, not two:

        - a nonzero entry in :math:`V_i` -- the symbol appears in an auxiliary, which the
          reduction sets to 1.  A monomial containing a zero-valued symbol is 0 or
          undefined, never 1, so either sign is fatal;
        - a negative entry in :math:`V_n` -- the symbol is in the denominator of an
          invariant, which is then undefined;
        - a *positive* entry in :math:`V_n` and nothing in :math:`V_i` -- the symbol only
          ever appears in a numerator, so the invariant is simply **0**.  That is a
          reduced parameter whose value happens to be zero, which is fine, and is how a
          zero initial condition survives a reduction.

        So a symbol is listed when it meets either of the first two -- and when the
        reduced clock needs it in order to move: every symbol of the clock's monomial
        other than the independent variable, whatever the sign of its exponent.  A clock
        :math:`a c t/b` stands still at :math:`c = 0`, and the reduced equations,
        derivatives with respect to it, then say nothing; with :math:`c = 0` the clock
        would still be :math:`t`, not the one the reduction adopted.

        Which symbols meet the first two cases is decided by the symbol order, which is
        the caller's to set: the front of the order is the end that gets scaled by.
        Michaelis-Menten with the two initial-condition parameters at the front of the
        parameter block -- they are what the reduction scales by, so they are exactly what
        it cannot do without:

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.auxiliary_monomials()
        Matrix([[1/(e_0*k_1), e_0]])
        >>> translator.symbols_that_must_not_be_zero('forward')
        (e_0, k_1)

        Move them towards the back and the reduction scales by something else.  ``e_0``
        comes free and now appears only in a numerator, where a value of zero would be
        harmless -- but ``k_1`` does not, because the reduction still needs a second
        auxiliary and ``k_2/k_1`` is it.  Which is the point of asking rather than
        assuming: one move is not guaranteed to be enough, and the report says so.

        >>> system.reorder_parameters(['k_2', 'k_m1', 'k_1', 'e_0'])
        >>> moved = ODETranslator(system)
        >>> moved.auxiliary_monomials()
        Matrix([[1/k_2, k_2/k_1]])
        >>> moved.symbols_that_must_not_be_zero('forward')
        (k_2, k_1)
        >>> moved.invariant_monomials()
        Matrix([[k_m1/k_2, e_0*k_1/k_2, k_2*t, c*k_1/k_2, k_1*s/k_2]])

        **Reverse**, reduced to original: the reduced symbols that recovering the originals
        divides by.  Going forward, a reduced symbol is a monomial in the originals, so
        only an original can sit in a denominator; coming back, an original is a monomial
        in the reduced ones, read off a **row** of :math:`V^{-1}`, so only a reduced
        symbol can.  :math:`V` is indexed ``[original, reduced]`` and :math:`V^{-1}` the
        other way round: inverting a matrix exchanges its row and column index sets.

        These are :meth:`column_names`, not the reduced system's symbols: every column has
        a name, including the columns a reduction spends -- a normalised auxiliary, or an
        invariant identified with the clock.  Those are absent from the reduced system and
        still belong here, because :mod:`desr.numerics` solves for auxiliary values that
        need not be 1, and a zero one is fatal to the recovery whether or not the reduced
        system carries the symbol.  There is one fatal case, not three: nothing on the
        original side is set to anything, so coming back only a denominator can hurt.

        The recovery expressions show the answer directly -- what is listed is exactly
        what appears below a line:

        >>> translator.reverse_translate_parameter(translator.column_names())
        Matrix([[mu_2, 1/(mu_1*mu_2), kappa_1/mu_1, kappa_2/mu_1, mu_1*tau, mu_2*nu_1, mu_2*nu_2]])
        >>> translator.symbols_that_must_not_be_zero('reverse')
        (mu_1, mu_2)

        Both auxiliaries, which the parameter scheme sets to 1, so nothing is in danger.
        An *invariant* can sit in a denominator too, and then a reduction is sound forward
        and unrecoverable backward.  Multiply one invariant by another and :math:`k_2`
        comes back as :math:`\\kappa_1 / (\\kappa_2 \\mu_1)`:

        >>> translator.multiplier_add_columns(translator.column_of('k_2/(e_0*k_1)'),
        ...                                   translator.column_of('k_m1/(e_0*k_1)'))
        >>> translator.reverse_translate_parameter(translator.column_names())
        Matrix([[mu_2, 1/(mu_1*mu_2), kappa_1/(kappa_2*mu_1), kappa_2/mu_1, mu_1*tau, mu_2*nu_1, mu_2*nu_2]])
        >>> translator.symbols_that_must_not_be_zero('reverse')
        (mu_1, mu_2, kappa_2)

        ``k_m1`` is not something the forward reduction divides by, so a zero ``k_m1``
        reduces perfectly well -- it just makes :math:`\\kappa_1` zero, and then :math:`k_2`
        cannot be recovered:

        >>> translator.symbols_that_must_not_be_zero('forward')
        (e_0, k_1)

        **Round trip**, both ways: original to reduced and back, which needs original
        symbols nonzero, and reduced to original and back, which needs reduced ones.  Each
        side's are both directions' symbols written in that side's symbols, since a
        monomial is nonzero exactly when each of its symbols is: a forward symbol brings
        every reduced symbol of its recovery, and a reverse one every original symbol of
        its monomial.  The two sides are given apart, as ``(original, reduced)``: a name
        the caller gives in the naming scheme may spell an original symbol and stand for
        something else.  The round trip above needs :math:`k_{m1}`, which only coming back
        divides by, and :math:`\\kappa_2`, which :math:`k_{m1}` is in:

        >>> translator.symbols_that_must_not_be_zero('round trip')
        RoundTripSymbols(original=(e_0, k_1, k_m1), reduced=(mu_1, mu_2, kappa_2))

        It can include the independent variable, where a reduced variable is built from
        it.  Multiplying a parameter group into the clock the other way round makes the
        old clock a dependent, :math:`\\nu_1 = b t`, and the clock :math:`a c t / b`:

        >>> translator = ODETranslator(ODESystem.from_equations(['dx/dt = a - b*x - c*x**2']))
        >>> translator.multiplier_add_columns(translator.column_of('a*c/b**2'),
        ...                                   translator.column_of('b*t'))
        >>> translator.translate().named_symbols
        {tau: a*c*t/b, nu_1: b*t, nu_2: b*x/a}
        >>> translator.symbols_that_must_not_be_zero('forward')
        (a, b, c)
        >>> translator.symbols_that_must_not_be_zero('reverse')
        (mu_1, mu_2, nu_1)
        >>> translator.symbols_that_must_not_be_zero('round trip')
        RoundTripSymbols(original=(a, b, c, t), reduced=(mu_1, mu_2, tau, nu_1))

        `c` is forward because the clock needs it, and so the reduced side needs
        :math:`\\tau`, since :math:`c` comes back as :math:`\\tau/(\\mu_1 \\mu_2 \\nu_1)`.
        `t` is on the original side because the reverse direction needs
        :math:`\\nu_1 = b t`: the round trip holds away from :math:`t = 0`.
        '''
        if direction == 'forward':
            return self._symbols_that_must_not_be_zero_forward()
        if direction == 'reverse':
            return self._symbols_that_must_not_be_zero_reverse()
        if direction == 'round trip':
            return self._symbols_that_must_not_be_zero_round_trip()
        raise ValueError('{!r} is not a direction: use {}.'.format(
            direction, ', '.join(repr(name) for name in self.NONZERO_DIRECTIONS)))

    def _symbols_that_must_not_be_zero_forward(self, scheme=None, include_auxiliaries=True,
                                               normalise_parameters=True, rescale_clock=True):
        '''
        :meth:`symbols_that_must_not_be_zero`, forward: a symbol in an auxiliary, in a
        denominator of an invariant, or in the reduced clock's monomial.

        The public report is about the default reduction under :meth:`scheme`.  A
        reduction being made says which it is, so that the clock is the one it takes: a
        run that keeps the original clock does not need what a rescaled one would.

        :rtype: tuple of sympy.Symbol, in the system's order
        '''
        system = self._own_system()
        divided_by = self._symbols_divided_by_forward()
        moves_the_clock = self._symbols_the_clock_needs(
            self.scheme() if scheme is None else scheme, include_auxiliaries,
            normalise_parameters, rescale_clock)
        return tuple(symbol for symbol in system.symbols
                     if symbol in divided_by or symbol in moves_the_clock)

    def _symbols_divided_by_forward(self):
        '''
        The original symbols in an auxiliary or in the denominator of an invariant.

        :rtype: set of sympy.Symbol
        '''
        herm_mult_i, herm_mult_n = self.herm_mult_i, self.herm_mult_n
        return {symbol for row, symbol in enumerate(self._own_system().symbols)
                if any(entry != 0 for entry in herm_mult_i[row, :])
                or any(entry < 0 for entry in herm_mult_n[row, :])}

    def _symbols_the_clock_needs(self, scheme, include_auxiliaries=True,
                                 normalise_parameters=True, rescale_clock=True):
        '''
        The original symbols, other than the independent variable, in the monomial of the
        clock a reduction under `scheme` with these options takes.

        :rtype: set of sympy.Symbol
        '''
        system = self._own_system()
        if scheme == ReductionScheme.PARAMETER:
            invariants, auxiliaries, _ = self._clock_columns(system, scheme)
        else:
            _, invariants, auxiliaries = self._dropped_columns(
                system, scheme, include_auxiliaries, normalise_parameters, rescale_clock)
        clock = self._clock_monomial(system, invariants, auxiliaries)
        return clock.free_symbols - {system.independent_variable}

    def _symbols_that_must_not_be_zero_reverse(self):
        '''
        :meth:`symbols_that_must_not_be_zero`, reverse: a reduced symbol with a negative
        entry in its row of :math:`V^{-1}`.

        :rtype: tuple of sympy.Symbol, in column order
        '''
        names = self.column_names()
        inverse = self.inv_herm_mult
        return tuple(name for row, name in enumerate(names)
                     if any(entry < 0 for entry in inverse[row, :]))

    def _symbols_that_must_not_be_zero_round_trip(self):
        '''
        :meth:`symbols_that_must_not_be_zero`, round trip: both directions' symbols, each
        also written in the other side's symbols, the two sides apart.

        :rtype: RoundTripSymbols: the original symbols in the system's order, and the
            reduced ones in column order
        '''
        system = self._own_system()
        names = self.column_names()
        forward = self._symbols_that_must_not_be_zero_forward()
        reverse = self._symbols_that_must_not_be_zero_reverse()

        # A monomial is nonzero exactly when each of its symbols is, so a condition on a
        # symbol is the same condition on every symbol of what it equals on the other
        # side: a reduced symbol is a monomial in the originals, and an original one a
        # monomial in the reduced symbols, units and all.
        denotes = dict(zip(names, self.forward_monomials()))
        recovered = dict(zip(system.symbols, self.reverse_monomials()))
        originals = set(forward).union(*(denotes[name].free_symbols for name in reverse))
        reduced = set(reverse).union(*(recovered[symbol].free_symbols
                                       for symbol in forward))

        return RoundTripSymbols(
            original=tuple(symbol for symbol in system.symbols if symbol in originals),
            reduced=tuple(name for name in names if name in reduced))

    def symbol_graph(self, direction='forward'):
        '''
        This reduction as a bipartite graph, original symbols to reduced ones.

        The multiplier already **is** the weighted biadjacency matrix, so this names the
        object rather than computing anything new.  See :mod:`desr.symbol_graph` for how to
        read it, and :func:`desr.symbol_graph.draw_symbol_graph` for drawing it.

        Read from the multiplier as it currently stands, so a :meth:`multiplier_add_columns`
        changes the graph.  That is what makes it useful before translating: the graph is
        what a column operation is chosen by looking at.

        Args:
            direction (str): ``'forward'`` for the multiplier, original to reduced, or
                ``'reverse'`` for its inverse.

        Returns:
            networkx.DiGraph: Nodes are ``(layer, symbol)`` pairs.

        Needs :mod:`networkx`, which the rest of :mod:`desr` does not.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> graph = translator.symbol_graph()
        >>> graph.nodes[('reduced', sympy.Symbol('kappa_1'))]['monomial']
        k_2/(e_0*k_1)
        '''
        from desr.symbol_graph import symbol_graph
        return symbol_graph(self, direction=direction)

    def draw_symbol_graph(self, direction='forward', **kwargs):
        '''
        Draw :meth:`symbol_graph`, for when the graph itself is not what is wanted.

        A forwarder and nothing else, so that there is one place where the drawing's
        defaults live.  Everything is documented on
        :func:`desr.symbol_graph.draw_symbol_graph`, and `kwargs` goes straight to it.

        Args:
            direction (str): As for :meth:`symbol_graph`.
            **kwargs: Passed to :func:`desr.symbol_graph.draw_symbol_graph`.

        Returns:
            matplotlib.axes.Axes

        Needs :mod:`networkx` and :mod:`matplotlib`, which the rest of :mod:`desr` does
        not.
        '''
        from desr.symbol_graph import draw_symbol_graph
        return draw_symbol_graph(self.symbol_graph(direction=direction), **kwargs)

    def _names_given_explicitly(self):
        '''
        The names the caller wrote out in the naming scheme, as opposed to patterns.

        A block entry that is a string is a pattern -- `'kappa'` becomes `kappa_1, kappa_2,
        ...` -- and what it produces is not a name anyone chose.  A list or tuple is taken
        literally, so every entry of it is.  ``independent`` is a single name either way,
        since there is one independent variable and nothing to index.

        Returns:
            set of sympy.Symbol
        '''
        explicit = set()
        for key, value in self._naming_scheme.items():
            if key == 'rename_unchanged_symbols':
                continue  # a switch, not a name
            if key == 'independent':
                if value is not None:
                    explicit.add(to_symbol(value))
            elif not isinstance(value, str) and value is not None:
                explicit.update(to_symbol(name) if isinstance(name, str) else name
                                for name in value)
        return explicit

    @staticmethod
    def _refuse_repeated_names(symbols):
        '''
        Refuse a reduced system in which two symbols share a name.

        An invariant that is one of the original symbols keeps that symbol's name, so a
        model whose own dimensionless parameter is called ``kappa_1`` meets the generated
        ``kappa_1``.  A list of names in the naming scheme, or an ``independent`` name, can
        meet a generated one the same way.  Two patterns cannot, since
        :func:`_normalise_naming_scheme` refuses a pattern given to two kinds.

        Raises:
            ValueError: naming the repeated names and the way out.
        '''
        seen, repeated = set(), set()
        for symbol in symbols:
            (repeated if symbol in seen else seen).add(symbol)
        if repeated:
            named = ', '.join(map(str, sorted(repeated, key=str)))
            raise ValueError(
                'The reduced system would use the name{} {} for two of its symbols.  A '
                'symbol the reduction leaves unchanged keeps its name, and the naming '
                'scheme gives the others theirs; pass a naming_scheme that avoids {}.'.format(
                    '' if len(repeated) == 1 else 's', named, named))

    def _refuse_name_clashes(self, system, reduced_system):
        '''
        Refuse a reduced system that reuses one of the original's names for something else.

        The two systems are different namespaces, and :mod:`desr.numerics` maps between
        them, so one spelling meaning two quantities is not a cosmetic problem: a
        ``known_values`` entry would not say which was meant.  It happens whenever a
        generated name lands on a symbol the original already had -- a model whose own
        parameter is called ``kappa_1``, or a naming scheme of ``'c_'`` meeting the ``c_0``
        that an initial condition minted.

        Only a name the reduction **generated** can clash by accident.  A name the caller
        wrote out is their decision, and reusing the original letters is a real thing to
        want: Hubert & Labahn write their reduced predator-prey system in the same letters
        as the original, `n` and `p`, set in fraktur to mark them as different quantities.
        Plain text has no second typeface, and ``naming_scheme={'dependents': ['n', 'p']}``
        is the nearest way to write that.  So an explicit entry of the naming scheme is
        exempt.

        **A shared name that denotes the same quantity is not a clash.**  What is refused
        is one spelling for two quantities, so a reduced symbol whose monomial is the
        original symbol of that name passes: both systems mean one thing by it.  That is
        the clock whenever it comes through the reduction as itself, which
        :meth:`_clock_name_for` arranges by leaving the name alone exactly then.  It is
        also every symbol of a system that has no scaling symmetry, whose reduction is the
        identity -- which is what lets a reduced system be reduced again and come back
        unchanged rather than be refused for agreeing with itself.

        A caller who set `independent`, including to :const:`None`, has chosen the
        clock's name and is not second-guessed here.

        **Two symbols of the reduced system may not share a name either**; see
        :meth:`_refuse_repeated_names`.

        Raises:
            ValueError: naming the clashing symbols and the way out.
        '''
        self._refuse_repeated_names(reduced_system.symbols)

        # A column the reduction does not keep is still named -- a normalised auxiliary is
        # a unit in `dimension_table`, and `substitutions` sets it to 1 by that name -- so a
        # name given to two columns is one spelling for two quantities even when only one
        # of them reaches the reduced system.
        columns = list(self.column_names())
        twice = sorted({name for name in columns if columns.count(name) > 1}, key=str)
        if twice:
            named = ', '.join(map(str, twice))
            raise ValueError(
                'The reduction would give the name{} {} to two columns of the '
                'multiplier.  Every column is named, kept or not -- a normalised auxiliary '
                'is a unit in dimension_table -- so pass a naming_scheme that avoids {}.'.format(
                    '' if len(twice) == 1 else 's', named, named))

        denotes = reduced_system.named_symbols or {}
        shared = {symbol
                  for symbol in set(system.symbols) & set(reduced_system.symbols)
                  if denotes.get(symbol) != symbol}
        # The same for every name the translator's reports give a column, which include
        # columns the reduction does not keep -- the auxiliaries it normalises, above
        # all, which name the units in dimension_table.
        originals = set(system.symbols)
        shared |= {name for name, monomial in zip(self.column_names(),
                                                   self.forward_monomials())
                   if name in originals and name != monomial}
        shared -= self._names_given_explicitly()
        if 'independent' in self._naming_scheme:
            shared.discard(reduced_system.independent_variable)
        if not shared:
            return

        named = ', '.join(map(str, sorted(shared, key=str)))
        plural = '' if len(shared) == 1 else 's'
        raise ValueError(
            'The reduced system would also use the name{} {}, which this system already '
            'has, so one spelling would mean two different quantities.  Pass a '
            'naming_scheme that avoids {}, or rename the original symbol{}.'.format(
                plural, named, named, plural))

    def _refuse_zero_scales(self, system, scheme, include_auxiliaries=True,
                            normalise_parameters=True, rescale_clock=True):
        '''
        Refuse to reduce when a symbol the reduction divides by, or that its clock needs
        in order to move, is known to be zero.

        Checked here, as the reduced system is built, because this is the first moment both
        halves of the question are in one place: the translator does not hold the system,
        so it has no access to its values, and :meth:`multiplier_add_columns` goes on
        changing which columns -- and so which symbols -- the reduction depends on.  A
        check at construction would be complaining about a choice the caller is about to
        make differently.

        The clock is the one this reduction takes, with its options, and not the default
        reduction's: a run that keeps the original clock does not need a rescaled one to
        move.

        Raises:
            ValueError: naming the symbols, why each is needed, and the way out.
        '''
        values = system.parameter_values
        if not values:
            return

        def zero(symbols):
            return [symbol for symbol in system.symbols
                    if symbol in symbols and symbol in values and values[symbol] == 0]

        divided_by = zero(self._symbols_divided_by_forward())
        stop_the_clock = [symbol for symbol in zero(self._symbols_the_clock_needs(
            scheme, include_auxiliaries, normalise_parameters, rescale_clock))
            if symbol not in divided_by]
        if not divided_by and not stop_the_clock:
            return

        def listed(symbols):
            return '{} {}'.format(', '.join(map(str, symbols)),
                                  'is' if len(symbols) == 1 else 'are')

        reasons = []
        if divided_by:
            reasons.append(
                'the reduction divides by {} known to be zero.  The symbol order decides '
                'what gets scaled by, and the front of the order is that end: moving {} '
                'towards the back with reorder_parameters can put {} in numerators '
                'instead, where a value of zero is harmless'.format(
                    listed(divided_by), ', '.join(map(str, divided_by)),
                    'it' if len(divided_by) == 1 else 'them'))
        if stop_the_clock:
            reasons.append(
                'its clock is a monomial in {} known to be zero, so it would not move.  '
                'The clock is the column the reduction takes for it: a column operation '
                'can choose another, and translate(rescale_clock=False) keeps the '
                'original clock'.format(listed(stop_the_clock)))
        raise ValueError(
            'This reduction cannot be made: {}.  '
            "symbols_that_must_not_be_zero('forward') reports what the default reduction "
            'needs.'.format(';  and '.join(reasons)))

    def invariant_monomials(self):
        '''
        The scaling invariants, as monomials in the original symbols, read off
        :attr:`~desr.ode_translation.ODETranslator.herm_mult_n`.

        **Monomials, and the name says so**, because that is what a scaling reduction
        produces and the distinction matters when reading a reduced system.  Each column of
        :math:`V_n` is an exponent vector, so each invariant is a Laurent monomial --
        :math:`d/K`, :math:`k t / h` -- never a sum.  That is not a limitation of this
        implementation but what makes the reduction work: Hubert & Labahn's result is that
        these monomials *generate*, so every rational invariant of the scaling action is a
        rational function of them.  A quantity like :math:`E + C` may well be invariant, but
        it is expressed **through** these generators rather than appearing among them.

        The companion is :meth:`invariant_names`, the names the reduction gives these
        monomials -- :math:`\\kappa_1`, :math:`\\tau`, :math:`\\nu_1`.  Monomial and name are
        the two faces of one invariant, and :meth:`named_symbols` pairs them up.

        Returns:
            sympy.Matrix: A :math:`1 \\times (n - r)` row of monomials, in the column order
                of :math:`V_n` -- so it reads directly against the scaling matrix.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.invariant_monomials()
        Matrix([[d/K, h*r/k, h*s/k, k*t/h, n/K, h*p/K]])
        '''
        variables = self._validate_variables(None, self.n, 'y', True)
        return scale_action(variables, self.herm_mult_n)

    def invariant_names(self):
        '''
        The names the reduction gives the invariants it keeps.

        Describes the reduction :meth:`translate` performs; see :meth:`auxiliary_names` on
        why it takes no options.  One name for each invariant the reduction keeps as a
        symbol, so it need not pair with :meth:`invariant_monomials` column by column: the
        general scheme makes the invariant it takes as its clock the clock rather than one
        of these, and the dependent-variable scheme sets the clock's column aside.  To
        read names beside monomials column by column, use :meth:`column_names` with
        :meth:`forward_monomials`.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.invariant_names()
        (kappa_1, kappa_2, kappa_3, tau, nu_1, nu_2)

        Another reduction is asked by running it.  The general scheme makes `k*t/h` its
        clock, `tau`, which is then the reduced system's independent variable:

        >>> reduced = translator.translate_general()
        >>> reduced.independent_variable, reduced.named_symbols[reduced.independent_variable]
        (tau, k*t/h)
        '''
        return self._invariant_names_for(self._own_system())

    def _invariant_names_for(self, system=None, scheme=None, normalise_parameters=True,
                             rescale_clock=True, include_auxiliaries=True):
        '''
        The names the reduction gives the invariants **it keeps**, in the column order of
        :meth:`invariant_monomials`.

        An invariant that is identified with the independent variable is not named, because
        the reduced system already has a name for that quantity -- its own clock.  Pass
        ``rescale_clock=False`` to name every column but one that is the independent
        variable itself, which is the clock either way.

        Args:
            system (ODESystem): The system being reduced.
            scheme (desr.ode_translation.ReductionScheme, optional): The scheme of the
                reduction being described; :meth:`scheme` when left out.
            normalise_parameters (bool): Whether the reduction being described normalises
                its parameter auxiliaries.  It bears on the invariants because which ones
                become the independent variable depends on which parameters were
                normalised.
            rescale_clock (bool): Whether the reduction being described takes an
                invariant :math:`k t` as its clock.

        Returns:
            tuple of sympy.Symbol: Names -- :math:`\\kappa_1`, :math:`\\tau`,
                :math:`\\nu_1` -- as sympy symbols, not strings.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator._invariant_names_for(system)
        (kappa_1, kappa_2, kappa_3, tau, nu_1, nu_2)
        >>> translator.invariant_monomials()
        Matrix([[d/K, h*r/k, h*s/k, k*t/h, n/K, h*p/K]])

        Under the general scheme `k*t/h` becomes `t`, so the fourth column is not given a
        name of its own:

        >>> translator._invariant_names_for(system, scheme='general')
        (kappa_1, kappa_2, kappa_3, nu_1, nu_2)
        >>> translator._invariant_names_for(system, scheme='general',
        ...                                 rescale_clock=False)
        (kappa_1, kappa_2, kappa_3, tau, nu_1, nu_2)
        '''
        if scheme is None:
            scheme = self.scheme()
        else:
            scheme = ReductionScheme(scheme)

        _, names = self._names_by_column(system, scheme, include_auxiliaries,
                                         normalise_parameters, rescale_clock)
        _, identified, _ = self._dropped_columns(
            system, scheme, include_auxiliaries,
            normalise_parameters=normalise_parameters,
            rescale_clock=rescale_clock)
        return tuple(name for column, name in enumerate(names)
                     if column not in identified)

    def auxiliary_monomials(self):
        '''
        The auxiliaries, as monomials in the original symbols, read off
        :attr:`~desr.ode_translation.ODETranslator.herm_mult_i`.

        Monomials for the same reason as :meth:`invariant_monomials`: each column of
        :math:`V_i` is an exponent vector.  These are the :math:`r` normalised directions --
        the reduction is free to set each to any value.

        All :math:`r` of them, whatever a reduction does with them: they are a property of
        the multiplier rather than of a reduction that was run.  Which ones a reduction can
        set to 1 is :meth:`parameter_auxiliaries`, and the parameter scheme is the case
        where that is all of them.

        The companion is :meth:`auxiliary_names`.

        Returns:
            sympy.Matrix: A :math:`1 \\times r` row of monomials, in the column order of
                :math:`V_i`.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.auxiliary_monomials()
        Matrix([[h/k, K, K/h]])
        '''
        variables = self._validate_variables(None, self.n, 'x', True)
        return scale_action(variables, self.herm_mult_i)

    def auxiliary_names(self):
        '''
        The names the reduction gives the auxiliaries it keeps.

        Describes the reduction :meth:`translate` performs.  To describe one run with
        other options, run it and ask the result -- see
        :attr:`~desr.ode_system.ODESystem.auxiliary_names`.  Options belong to a reduction,
        and a report that takes them is a second place for them to be stated and so a
        second place for them to be stated differently.

        Args: as :meth:`_auxiliary_names_for`, without the options.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.auxiliary_names()
        ()
        >>> translator.translate_general(
        ... normalise_parameters=False).auxiliary_names
        (mu_1, mu_2, mu_3)
        '''
        return self._auxiliary_names_for(self._own_system())

    def _auxiliary_names_for(self, system=None, scheme=None, normalise_parameters=True,
                             rescale_clock=True):
        '''
        The names the reduction gives the auxiliaries **it keeps**, in the column order of
        :meth:`auxiliary_monomials`.

        Empty under the parameter scheme, which normalises its auxiliaries to 1 and keeps
        none of them, so there is nothing to name.  Under the other two schemes the
        auxiliaries that are monomials in the parameters alone are normalised to 1 as well
        and so are not named -- pass ``normalise_parameters=False`` to name every column,
        which is what :meth:`translate_general` produces when told not to normalise.

        Args:
            system (ODESystem): The system being reduced.
            scheme (desr.ode_translation.ReductionScheme, optional): The scheme of the
                reduction being described; :meth:`scheme` when left out.
            normalise_parameters (bool): Whether the reduction being described normalises
                its parameter auxiliaries.

        Returns:
            tuple of sympy.Symbol

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)

        All three of prey-predator's auxiliaries are monomials in the parameters, so a
        general reduction of it keeps none:

        >>> translator._auxiliary_names_for(system, scheme='general')
        ()
        >>> translator._auxiliary_names_for(system, scheme='general',
        ...                                 normalise_parameters=False)
        (mu_1, mu_2, mu_3)
        >>> translator._auxiliary_names_for(system, scheme='parameter')
        ()

        The enzyme chain keeps the one that moves, and the name says which column it was:

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> ODETranslator(enzyme)._auxiliary_names_for(enzyme)
        (xi_1,)
        '''
        if scheme is None:
            scheme = self.scheme()
        else:
            scheme = ReductionScheme(scheme)

        if scheme == ReductionScheme.PARAMETER:
            return ()

        names, _ = self._names_by_column(system, scheme,
                                         normalise_parameters=normalise_parameters,
                                         rescale_clock=rescale_clock)
        # Both ways an auxiliary column leaves: set to 1, or identified with the clock.
        normalised, _, clock_auxiliaries = self._dropped_columns(
            system, scheme, normalise_parameters=normalise_parameters,
            rescale_clock=rescale_clock)
        dropped = normalised | clock_auxiliaries
        return tuple(name for column, name in enumerate(names)
                     if column not in dropped)

    def _dynamic_rows(self, system):
        '''
        The row indices of the scaling matrix that belong to variables which move: the
        independent variable and the dependent variables.

        The rest are parameter rows.  Every classification below is a question about which
        of these rows an invariant's exponents touch.
        '''
        dynamic = set(system.dependents) | {system.independent_variable}
        return [i for i, variable in enumerate(system.symbols) if variable in dynamic]

    def _kind_by_column(self, system):
        '''
        The kind of each invariant, by column index of :attr:`herm_mult_n`.

        A three-way partition on which rows the column's exponents touch:

        - ``'parameter'``   -- no dynamic row at all, so a monomial in the original
          parameters alone.
        - ``'independent'`` -- the independent variable's row but no dependent's, so it is
          a rescaled clock and nothing else.
        - ``'dependent'``   -- at least one dependent variable's row, whether or not it
          also involves the independent variable.

        The kind is structural and so does not depend on which reduction scheme runs; only
        the *name* an invariant ends up with does.  Kept separate for that reason.
        '''
        indep_row = system.independent_variable_index
        dependent_rows = [i for i, variable in enumerate(system.symbols)
                          if variable in set(system.dependents)]

        kinds = []
        for column in range(self.herm_mult_n.shape[1]):
            if any(self.herm_mult_n[row, column] != 0 for row in dependent_rows):
                kinds.append('dependent')
            elif self.herm_mult_n[indep_row, column] != 0:
                kinds.append('independent')
            else:
                kinds.append('parameter')
        return kinds

    def _parameter_auxiliary_columns(self, system):
        '''
        The columns of :attr:`herm_mult_i` whose auxiliary is a monomial in the original
        parameters alone.

        Structural, read off the exponents and never off a rate, for the reason
        :meth:`_invariants_by_kind` gives at length: a conserved dependent has rate zero
        too, and only the exponents tell the two apart.
        '''
        return _parameter_columns(self.herm_mult_i, self._dynamic_rows(system))

    def propagated_parameter_values(self):
        '''
        The values the system's known parameter values force on the reduced symbols.

        Parameter values are the only values a system carries as numbers, so they are
        the only thing there is to propagate, and the name says so.

        One substitution is enough, and is **complete** rather than best-effort: no
        reduced symbol is a monomial in the other reduced symbols, because the columns
        of the multiplier are multiplicatively independent -- the multiplier is
        invertible -- so there is no redundancy on the reduced side to iterate over.

        A monomial need not have all of its symbols known to have a known value.  A
        zero in a numerator settles it whatever the rest are, which is the case that
        matters: :math:`c_0 / s_0` is zero for every :math:`s_0` once :math:`c_0` is.
        A zero in a *denominator* settles nothing, and is excluded by its value being
        non-finite rather than by inspecting the exponents -- though a reduction that
        divides by a known zero is refused before it gets here.

        Returns:
            dict: ``{reduced symbol: value}``, holding only those it settles.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> system.update_parameter_values({'k_2': 0})
        >>> translator = ODETranslator(system)
        >>> translator.propagated_parameter_values()
        {kappa_1: 0}

        Nothing known forces nothing:

        >>> plain = ODESystem.from_equations(equations)
        >>> ODETranslator(plain).propagated_parameter_values()
        {}
        '''
        values = dict(self._own_system().parameter_values)
        if not values:
            return {}

        settled = {}
        for name, monomial in zip(self.column_names(),
                                  self.forward_monomials()):
            substituted = monomial.subs(values)
            if substituted.is_number and substituted.is_finite:
                settled[name] = substituted
        return settled

    def auxiliary_kinds(self):
        '''
        The kind of each auxiliary column, keyed by its name: whether it sits still or has
        to be integrated.

        Hubert & Labahn's auxiliary system is :math:`dx/dt = x \\star F(y^{W_d})
        \\cdot V_i`, and they call it a quadrature: given the reduced system's solution,
        each auxiliary follows by one integration.  Its integrand is
        :math:`(z^{-1} \\star dz/dt) \\cdot V_i` -- the logarithmic derivatives of the
        original symbols, combined by a column of :math:`V_i` -- and a **parameter
        contributes zero to it**, having no derivative.

        So an auxiliary that is a monomial in the parameters alone has
        :math:`d(\\log x)/dt = 0`: it is constant, and recovering the original system
        needs a *constant of integration* rather than an integral.  That is the whole of
        why the parameter scheme can normalise its auxiliaries to 1 and drop them: its
        block form puts every column of :math:`V_i` on parameter rows, so every one of
        them is such a monomial.  The paper states the conclusion -- constants there,
        quadratures in general -- without walking this step.

        Read per auxiliary rather than per scheme, which is finer than the paper needs
        to be and is what a reduction like the enzyme chain's calls for: three of its
        auxiliaries are monomials in rate constants and sit still, while the fourth is
        a species and moves.

        **Every auxiliary column is here**, keyed by the name :meth:`column_names` gives
        it, including one the reduction normalises away and so never becomes a symbol of
        the reduced system.  :meth:`auxiliary_names` is the shorter list of the ones a
        reduction keeps.  Keyed by name, a kind cannot be paired with the wrong one.

        Returns:
            dict: ``{column name: kind}``, in column order: ``'parameter'`` where the
            quadrature is trivial, ``'dependent'`` where it is not, and ``'independent'``
            for an auxiliary the reduction takes as its clock.

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> translator = ODETranslator(enzyme)
        >>> translator.auxiliary_monomials()
        Matrix([[1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5, x]])
        >>> translator.auxiliary_kinds()
        {mu_1: 'parameter', mu_2: 'parameter', mu_3: 'parameter', xi_1: 'dependent'}
        >>> translator.auxiliary_names()
        (xi_1,)
        '''
        system = self._own_system()
        scheme = self.scheme()
        names, _ = self._names_by_column(system, scheme)
        kinds, _ = self._kinds_by_block(system, scheme)
        return dict(zip(names, kinds))

    def parameter_auxiliaries(self):
        '''
        The auxiliaries that are monomials in the original parameters alone.

        Every auxiliary is a direction the scaling moves, and so is free to be given any
        value.  One built from the parameters alone is additionally **constant**: a
        parameter contributes nothing to the auxiliary system's integrand, so such an
        auxiliary has :math:`d(\\log x)/dt = 0`.  It supplies a constant of integration
        rather than a quadrature, which is why it, and only it, can be normalised to 1 --
        a constant can be set once, where a moving quantity would have to be set at every
        instant, which is integration rather than a choice.

        Say "parameter auxiliary" and not "constant auxiliary": a conserved dependent has
        rate zero as well, and the point of the distinction is to keep those apart.

        Returns:
            tuple of sympy.Expr: in column order, empty when there is none.

        The enzyme-catalysed chain has three, one per rate constant, and a fourth auxiliary
        that moves:

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> translator = ODETranslator(enzyme)
        >>> translator.auxiliary_monomials()
        Matrix([[1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5, x]])
        >>> translator.parameter_auxiliaries()
        (1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5)

        Hubert & Labahn 6.6 has no parameters at all, so there is nothing to normalise:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> ODETranslator(hl66).parameter_auxiliaries()
        ()
        '''
        auxiliaries = self.auxiliary_monomials()
        return tuple(auxiliaries[column] for column in
                     self._parameter_auxiliary_columns(self._own_system()))

    def normalisations(self):
        '''
        The original symbols that setting the parameter auxiliaries to 1 pins, and to what.

        Normalisation is a **choice of units**, not an assumption: an auxiliary *is* a
        unit, and a unit measured in itself is 1.  Spending the parameter auxiliaries that
        way pins that many of the original parameters, and this says which ones.

        **There is nothing to solve.**  :attr:`inv_herm_mult` already writes every original
        symbol as a monomial in the reduced ones, so setting the parameter auxiliaries to 1
        there, and keeping whatever is left with no reduced symbol in it, *is* the answer.
        A symbol survives that only when every exponent outside the normalised rows is
        zero, and an empty monomial is 1, so every value here is 1.

        Returns:
            dict: ``{original symbol: 1}``, for the symbols the choice pins.

        The enzyme chain's three parameter auxiliaries pin every rate constant it has:

        >>> from desr.chemical_reaction_network import ChemicalReactionNetwork
        >>> enzyme = ChemicalReactionNetwork.from_diagram(
        ...     'x + e -> y + e\\ny -> z\\nz + f -> x + f').to_ode_system()
        >>> ODETranslator(enzyme).normalisations()
        {k_0_1: 1, k_2_3: 1, k_4_5: 1}

        Michaelis-Menten gives the substitution the textbooks make, rather than
        coinciding with it -- measure enzyme in units of :math:`e_0`, and time in units of
        :math:`1/(k_1 e_0)`:

        >>> mm = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> ODETranslator(mm).normalisations()
        {e_0: 1, k_1: 1}

        Nothing is pinned when there is no parameter auxiliary to spend:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> ODETranslator(hl66).normalisations()
        {}
        '''
        system = self._own_system()
        normalised = self._parameter_auxiliary_columns(system)
        if not normalised:
            return {}
        symbols = self._validate_variables(tuple(system.symbols), self.n, 'y', True)
        return _pinned_by(self.inv_herm_mult, symbols, normalised)

    def _normalisations_made(self, normalise_parameters=True):
        '''
        What a reduction records as its normalisations: :meth:`normalisations` when it
        sets its parameter auxiliaries to 1, and nothing when told not to.

        The one place every scheme takes the record from.  The schemes normalise the same
        columns -- the parameter scheme's auxiliaries are all parameter auxiliaries, and
        the dependent-variable scheme's multiplier is this one without the clock's row
        and column, which lies outside the auxiliary block -- so the symbols pinned are
        the same under each, whether or not the auxiliaries are kept.

        :rtype: dict
        '''
        return self.normalisations() if normalise_parameters else {}

    def symbol_kinds(self):
        '''
        The kind of each symbol of the reduction :meth:`translate` performs:
        ``'parameter'``, ``'independent'`` or ``'dependent'``.

        Takes no options, for the reason :meth:`named_symbols` gives.  A reduction run
        another way is asked directly: :attr:`~desr.ode_system.ODESystem.symbol_kinds`.
        An auxiliary has a kind like any other symbol; which symbols are auxiliaries is
        :meth:`auxiliary_names`.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.symbol_kinds()
        {kappa_1: 'parameter', kappa_2: 'parameter', kappa_3: 'parameter', tau: 'independent', nu_1: 'dependent', nu_2: 'dependent'}

        Kept, the three auxiliaries are parameters, being monomials in the parameters:

        >>> reduced = translator.translate_general(normalise_parameters=False)
        >>> reduced.symbol_kinds
        {tau: 'independent', mu_1: 'parameter', mu_2: 'parameter', mu_3: 'parameter', kappa_1: 'parameter', kappa_2: 'parameter', kappa_3: 'parameter', nu_1: 'dependent', nu_2: 'dependent'}
        >>> reduced.auxiliary_names
        (mu_1, mu_2, mu_3)
        '''
        return self._symbol_kinds_for(self._own_system())

    def _symbol_kinds_for(self, system, scheme=None, include_auxiliaries=True,
                          normalise_parameters=True, rescale_clock=True):
        '''
        The kind of each symbol of the reduced system.

        A dict over **every** symbol the reduction produces, mapping it to one of three
        kinds.  The keys are the same as :meth:`named_symbols`', so the two join: one
        says what a symbol *means*, the other says what it *is*.

        - ``'independent'`` -- the variable to integrate against.  There is always exactly
          one.  Under the parameter scheme it is the rescaled clock, :math:`\\tau`; under
          the general and dependent-variable schemes the reduction keeps the original
          independent variable, so it is :math:`t` itself -- unless the general scheme
          identified an invariant with it, when it is a rescaled clock too and is named
          :math:`\\tau` for the same reason.
        - ``'dependent'``   -- a variable of the reduced system with an equation.
        - ``'parameter'``   -- an invariant or auxiliary that is a monomial in the original
          parameters alone, so it does not change.

        An auxiliary is a parameter or a dependent by the same rule as an invariant; being
        an auxiliary is not a kind.  A parameter and a dependent whose rate is zero both
        have rate zero, and only the monomial tells them apart.

        A kind is the symbol's **kind in the reduced system**, which is not quite the same
        as the structure of its monomial.  Under the general scheme an invariant can be a
        rescaled clock -- :math:`k t / h` -- and still be a ``'dependent'`` here, because
        it has an equation and evolves while :math:`t` is what the system is integrated
        against.  :meth:`indep_var_invariants` answers the other question, whether any
        invariant is a rescaled clock and nothing else, and returns :const:`None` when none
        is.

        Args:
            system (ODESystem): The system being reduced.
            scheme (desr.ode_translation.ReductionScheme, optional): The scheme that will be
                used, since the names depend on it.  The kinds of the invariants do not --
                those are structural.
            include_auxiliaries (bool): Whether the auxiliaries will be kept.

        Returns:
            dict: Reduced symbol to its kind, in the reduced system's symbol order.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator._symbol_kinds_for(system)
        {kappa_1: 'parameter', kappa_2: 'parameter', kappa_3: 'parameter', tau: 'independent', nu_1: 'dependent', nu_2: 'dependent'}

        Under the general scheme, told to normalise nothing and to keep `t` as the clock,
        the auxiliaries appear too, and so does the rescaled clock `tau`, as a variable
        with an equation of its own:

        >>> translator._symbol_kinds_for(system, scheme='general',
        ...                              normalise_parameters=False,
        ...                              rescale_clock=False)
        {t: 'independent', mu_1: 'parameter', mu_2: 'parameter', mu_3: 'parameter', kappa_1: 'parameter', kappa_2: 'parameter', kappa_3: 'parameter', tau: 'dependent', nu_1: 'dependent', nu_2: 'dependent'}

        By default all three are normalised, and `tau` is identified with the clock, so
        `t` is not a symbol of the reduced system any more.  It integrates against `tau`:

        >>> translator._symbol_kinds_for(system, scheme='general')
        {tau: 'independent', kappa_1: 'parameter', kappa_2: 'parameter', kappa_3: 'parameter', nu_1: 'dependent', nu_2: 'dependent'}

        Which is what the reduced system turns out to have:

        >>> translator.translate_general().symbols
        (tau, kappa_1, kappa_2, kappa_3, nu_1, nu_2)

        Hubert & Labahn 6.6 has no invariant that is a rescaled clock alone -- both involve
        a dependent variable -- but the reduction still integrates against `t`:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> hl = ODETranslator(hl66)
        >>> hl.symbol_kinds()
        {t: 'independent', xi_1: 'dependent', nu_1: 'dependent', nu_2: 'dependent'}
        >>> hl.indep_var_invariants()
        ()
        '''
        names = list(self._named_symbols_for(system, scheme, include_auxiliaries,
                                             normalise_parameters, rescale_clock))
        return dict(zip(names, self._kind_by_variable(
            system, scheme, include_auxiliaries, normalise_parameters, rescale_clock)))

    def _kind_by_variable(self, system, scheme=None, include_auxiliaries=True,
                          normalise_parameters=True, rescale_clock=True):
        '''
        The kind of each symbol of the reduced system, in its symbol order.
        '''
        if scheme is None:
            scheme = self.scheme()
        else:
            scheme = ReductionScheme(scheme)

        invariant_kinds = self._kind_by_column(system)

        if scheme == ReductionScheme.PARAMETER:
            # The clock invariant *becomes* the reduced system's independent variable, so
            # the kinds read off the monomials are already the reduced system's.
            return invariant_kinds

        normalised, identified, clock_auxiliaries = self._dropped_columns(
            system, scheme, include_auxiliaries, normalise_parameters, rescale_clock)

        # The general and dependent-variable schemes keep the original independent variable
        # and prepend it, then the auxiliaries, then the invariants.  So an invariant that
        # is structurally a rescaled clock -- `k*t/h`, say -- is nonetheless a *dependent*
        # variable of this reduced system: it has an equation and it evolves, while `t`
        # remains what everything is integrated against.  Hence exactly one 'independent'
        # either way, and it is the reduced system's own independent variable.
        #
        # Unless that clock invariant has been identified *with* the independent variable,
        # in which case it is not a separate variable to give a kind to at all; the one
        # 'independent' below covers it.  An auxiliary identified with the clock goes the
        # same way, and for the same reason.
        #
        # Read off the monomials of the block the scheme reduces with.  The
        # dependent-variable scheme's is the deflated multiplier, one column shorter than
        # `herm_mult_n` and in its own order, so kinds read off the full multiplier pair
        # with the wrong symbols there.
        auxiliary_monomials, invariant_monomials = self._blocks(system, scheme)
        parameters = set(system.parameters)

        def kind(monomial):
            # A monomial in the parameters alone does not vary: its reduced symbol is a
            # parameter.  Anything touching a variable is a dependent.
            return ('parameter' if monomial.free_symbols
                    and monomial.free_symbols <= parameters else 'dependent')

        dropped_auxiliaries = normalised | clock_auxiliaries
        auxiliaries = ([kind(monomial) for column, monomial in enumerate(auxiliary_monomials)
                        if column not in dropped_auxiliaries]
                       if include_auxiliaries else [])
        invariants = [kind(monomial) for column, monomial in enumerate(invariant_monomials)
                      if column not in identified]
        return ['independent'] + auxiliaries + invariants

    def _invariants_by_kind(self, system):
        '''
        The invariants grouped by what kind of symbol each is.

        The rule is **structural**, read off the exponents in
        :attr:`~desr.ode_translation.ODETranslator.herm_mult_n`, and never off the rate of
        change:

        - :attr:`ReductionScheme.PARAMETER`'s value, ``'parameter'``, if the invariant's
          exponents are zero on every *dynamic* row -- the independent variable's and the
          dependent variables' -- so it is a monomial in the original parameters alone.
        - ``'dependent'`` otherwise: it has at least one nonzero exponent on a dynamic row.

        **Why not look at the rate.** A reduced parameter always has rate zero, and a
        reduced dependent *may* have rate zero because it is conserved, so the rate cannot
        tell them apart while the exponents always can.  The case is not hypothetical: a
        catalyst in a reaction network gives an invariant like ``k_0_1*w/k_2_3``, which is
        conserved because the catalyst is, and which must stay a dependent variable --
        calling it a parameter would assert that it is a constant of the model rather than
        a quantity conserved along the trajectory.

        Args:
            system (ODESystem): The system being reduced.

        Returns:
            dict: ``{'parameter': (...), 'dependent': (...)}``, each in invariant order.
                Both keys are always present, so an empty group is an empty tuple rather
                than a :exc:`KeyError`.

        Private: :meth:`parameter_invariants` and :meth:`dependent_invariants` are the two
        groups, and :meth:`symbol_kinds` is the per-symbol answer, so a third public way
        to ask the same question would be sprawl.
        '''
        invariants = self.invariant_monomials()
        grouped = {'parameter': [], 'independent': [], 'dependent': []}
        for column, kind in enumerate(self._kind_by_column(system)):
            grouped[kind].append(invariants[column])
        return {kind: tuple(found) for kind, found in grouped.items()}

    def parameter_invariants(self):
        '''
        The invariants that are monomials in the original parameters alone.

        These become the reduced system's parameters.  There are :math:`p - r` of them when
        the parameter scheme applies, and there may be none at all -- Hubert & Labahn 6.6
        has no parameters to begin with.

        Returns:
            tuple of sympy.Expr

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.parameter_invariants()
        (d/K, h*r/k, h*s/k)
        '''
        return self._invariants_classified_as('parameter', self._own_system())

    def dependent_invariants(self):
        '''
        The invariants that involve the independent variable or a dependent variable.

        These become the reduced system's dependent variables.  There are :math:`q` of
        them, one per dependent variable of the original system -- the clock is reported
        separately by :meth:`indep_var_invariants`, and the parameters by
        :meth:`parameter_invariants`.

        Returns:
            tuple of sympy.Expr

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.dependent_invariants()
        (n/K, h*p/K)

        There are exactly as many as the original system has dependent variables, which is
        the precise sense in which a reduction loses symbols only among the parameters:

        >>> len(translator.dependent_invariants()) == system.num_dependents
        True
        '''
        return self._invariants_classified_as('dependent', self._own_system())

    def _indep_var_invariant_columns(self, system):
        '''
        The columns of :attr:`herm_mult_n` whose invariant carries the clock and nothing
        else: nonzero on the independent variable's row, zero on every dependent's.
        '''
        indep_row = system.independent_variable_index
        dependent_rows = [i for i, variable in enumerate(system.symbols)
                          if variable in set(system.dependents)]
        return [column for column in range(self.herm_mult_n.shape[1])
                if self.herm_mult_n[indep_row, column] != 0
                and all(self.herm_mult_n[row, column] == 0 for row in dependent_rows)]

    def indep_var_invariants(self):
        '''
        The invariants that carry the clock and nothing else.

        An invariant qualifies when its exponents are nonzero on the independent variable's
        row and zero on every dependent variable's row, so that it is a rescaled clock and
        no more.

        **There may be none**, because the clock can be entangled with a dependent
        variable: in Hubert & Labahn 6.6 the invariant is :math:`t z_1^3`, and no invariant
        is a function of :math:`t` and the parameters alone.  An empty result states that
        rather than papering over it.

        **There may be more than one**, which is why this is plural.  Multiplying a clock
        invariant by an invariant that is a monomial in the parameters alone gives another
        clock invariant, so a single column operation reaches two, and reporting only the
        first in column order is not merely incomplete -- it can report the one that is
        *not* the system's clock while hiding the one that is.

        Returns:
            tuple of sympy.Expr: in column order, empty when there is none.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.indep_var_invariants()
        (k*t/h,)

        One column operation reaches two.  `d/K` is a monomial in the parameters alone, so
        folding the clock into it makes a second clock invariant without disturbing the
        first:

        >>> translator.multiplier_add_columns(translator.r + 0, translator.r + 3, 1)
        >>> translator.indep_var_invariants()
        (d*k*t/(K*h), k*t/h)

        Hubert & Labahn 6.6 has no separate clock:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> translator = ODETranslator(hl66)
        >>> translator.invariant_monomials()
        Matrix([[t*z_1**3, z_1**2*z_2/t]])
        >>> translator.indep_var_invariants()
        ()
        '''
        invariants = self.invariant_monomials()
        return tuple(invariants[column]
                     for column in self._indep_var_invariant_columns(self._own_system()))

    def _rescaled_clock_columns(self, system, normalisations):
        '''
        The column of :attr:`herm_mult_n` that the reduced system takes as its clock: the
        first invariant that is the independent variable, to the first power, times
        parameters and nothing else.  A list with that one column, or empty when there
        is none.

        Such an invariant :math:`\\tau = k t` satisfies :math:`t\\,d\\tau/dt = \\tau`,
        so :math:`t\\,d/dt = \\tau\\,d/d\\tau`.  Hubert & Labahn's reduced system (21)
        involves :math:`t` only through :math:`t\\,d/dt`, so it can be written against
        :math:`\\tau` instead, and then it has no :math:`t` in it at all.  That is a
        change of independent variable, and it needs nothing of the normalisation:
        whether :math:`k` happens to become 1 under the chosen units does not matter.

        Only the first power, because that is a rescaled time.  :math:`k t^2` or
        :math:`k / t` is invariant and could serve as an independent variable, but it
        is not time in other units, and a reduction that used it would turn an
        autonomous system into one that is not.  With such a column and no other the
        original clock is kept; :meth:`multiplier_negate_column` turns :math:`k/t`
        into :math:`t/k` for a caller who wants it as the clock.

        One column, because a system has one independent variable.  A multiplier
        adjusted by hand may hold a second such invariant; it stays a variable of the
        reduced system, with its own equation.

        `normalisations` is not used.  It is accepted because the auxiliary block's
        version of this question does depend on it.
        '''
        clock = system.independent_variable_index
        return [column for column in self._indep_var_invariant_columns(system)
                if self.herm_mult_n[clock, column] == 1][:1]

    def _clock_auxiliary_columns(self, system, normalisations):
        '''
        The columns of :attr:`herm_mult_i` whose auxiliary *is* the independent variable
        once `normalisations` is substituted into it.

        The same question as :meth:`_rescaled_clock_columns`, asked of the other
        block.  It needs asking because the general scheme applies when the scaling moves
        the clock, and a basis for the directions it moves may simply contain :math:`t`.
        ``dz/dt = c*z**3`` is the smallest case: :math:`V_i`'s columns are :math:`t` and
        :math:`z`.

        Args:
            system (ODESystem): The system being reduced.
            normalisations (dict): The substitution the reduction actually applied, as for
                :meth:`_rescaled_clock_columns`.

        Returns:
            list of int: columns of :math:`V_i`.

        Often the auxiliary is :math:`t` outright, and identifying it changes no
        denotation, so the clock keeps the name `t`.  It can also be a rescaled time that
        becomes :math:`t` only under the chosen units -- :math:`t/p` with :math:`p`
        normalised -- and then the clock is renamed, by the rule in :meth:`_clock_name_for`
        and without a case of its own.
        '''
        auxiliaries = list(scale_action(system.symbols, self.herm_mult_i))
        return [column for column, monomial in enumerate(auxiliaries)
                if monomial.subs(normalisations) == system.independent_variable]

    def _invariants_classified_as(self, kind, system):
        '''
        The `kind` group of :meth:`_invariants_by_kind`.
        '''
        return self._invariants_by_kind(system)[kind]

    def _dep_var_blocks(self, system):
        '''
        The auxiliary and invariant monomials of the **dependent-variable** reduction.

        That scheme does not reduce this system: it deletes the independent variable's row
        and column from the multiplier and reduces what is left, which is what
        :meth:`dep_var_herm_mult` returns.  So its monomials are written in the other
        symbols, and there is one invariant fewer than :attr:`herm_mult_n` has columns --
        the clock invariant is not among them, because the scheme keeps the system's own
        independent variable instead.

        Reading those monomials off the full multiplier gives one invariant too many, and
        where the missing column is not the last it pairs every later name with the wrong
        monomial.  Hubert & Labahn 6.4 is such a case: its invariants off the full
        multiplier are :math:`t` and :math:`z_1 z_2`, and the reduction's single invariant
        is the second, so naming them in order calls :math:`z_1 z_2` by the name belonging
        to :math:`t`.

        Returns:
            tuple: ``(auxiliary monomials, invariant monomials)``, both lists.
        '''
        index = system.independent_variable_index
        deflated = self.dep_var_herm_mult()
        symbols = list(self._validate_variables(
            tuple(system.symbols), self.n, 'y', True))
        symbols.pop(index)
        return (list(scale_action(symbols, deflated[:, :self.r])),
                list(scale_action(symbols, deflated[:, self.r:])))

    def named_symbols(self):
        '''
        What each symbol of the reduction :meth:`translate` performs stands for.

        Takes no options -- not the scheme, and not the reduction's options: those belong
        to a reduction, and a report that restates them is a second place for them to be
        said and so a second place for them to be said differently.  To ask about a
        reduction run another way, run it and ask the result --
        :attr:`~desr.ode_system.ODESystem.named_symbols`.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.named_symbols()
        {kappa_1: d/K, kappa_2: h*r/k, kappa_3: h*s/k, tau: k*t/h, nu_1: n/K, nu_2: h*p/K}
        >>> translator.translate().named_symbols
        {kappa_1: d/K, kappa_2: h*r/k, kappa_3: h*s/k, tau: k*t/h, nu_1: n/K, nu_2: h*p/K}
        '''
        return self._named_symbols_for(self._own_system())

    def _named_symbols_for(self, system, scheme=None, include_auxiliaries=True,
                           normalise_parameters=True, rescale_clock=True):
        '''
        What each symbol of the reduced system stands for.

        A dict from the reduced system's symbol to the monomial in the original symbols
        that it denotes -- ``{kappa_1: d/K, ..., tau: k*t/h, nu_1: n/K, ...}``.  The keys are
        plain symbols, so this is the map to reach for when you have a reduced system in
        hand and want to know what one of its symbols means: an invariant is both a new
        name and the monomial that name stands for, and this is the two of them together.

        :meth:`symbol_kinds` is keyed the same way and says what each symbol *is*.

        Args:
            system (ODESystem): The system being reduced.
            scheme (desr.ode_translation.ReductionScheme, optional): The scheme that will be
                used, since which columns are kept depends on it.  Inferred by :meth:`scheme`
                when left out, with the caveat in :meth:`expected_symbol_count`.
            include_auxiliaries (bool): Whether the auxiliaries will be kept.

        Returns:
            dict: Reduced symbol to the monomial it denotes, in the reduced system's
                symbol order.  Under the general and dependent-variable schemes the
                original independent variable is kept, and maps to itself, unless an
                invariant has been identified with it -- then the clock is
                `tau` and maps to that invariant.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator._named_symbols_for(system)
        {kappa_1: d/K, kappa_2: h*r/k, kappa_3: h*s/k, tau: k*t/h, nu_1: n/K, nu_2: h*p/K}

        So reading a reduced system needs no reconstruction of monomials:

        >>> reduced = translator.translate()
        >>> reduced.parameters
        (kappa_1, kappa_2, kappa_3)
        >>> translator._named_symbols_for(system)[reduced.parameters[0]]
        d/K

        Under the general scheme, told to normalise nothing, the auxiliaries are included
        and `t` maps to itself:

        >>> translator._named_symbols_for(system, scheme='general',
        ...                               normalise_parameters=False,
        ...                               rescale_clock=False)
        {t: t, mu_1: h/k, mu_2: K, mu_3: K/h, kappa_1: d/K, kappa_2: h*r/k, kappa_3: h*s/k, tau: k*t/h, nu_1: n/K, nu_2: h*p/K}

        By default there is no `t` at all.  The clock invariant `k*t/h` has been identified
        with the clock, so the reduced system's clock *is* that rescaled clock, exactly as
        the parameter scheme's `tau` is -- and it carries that name, since `t: k*t/h` would
        make the one symbol whose meaning changed the one this map spells wrongly:

        >>> translator._named_symbols_for(system, scheme='general')
        {tau: k*t/h, kappa_1: d/K, kappa_2: h*r/k, kappa_3: h*s/k, nu_1: n/K, nu_2: h*p/K}
        '''
        if scheme is None:
            scheme = self.scheme()
        else:
            scheme = ReductionScheme(scheme)

        normalised, identified, clock_auxiliaries = self._dropped_columns(
            system, scheme, include_auxiliaries, normalise_parameters, rescale_clock)
        dropped_auxiliaries = normalised | clock_auxiliaries

        # Built from the per-block accessors rather than repeating their naming logic, so
        # that the pairing here cannot disagree with what invariant_names and
        # auxiliary_names say on their own.
        invariant_names = list(self._invariant_names_for(
            system, scheme, normalise_parameters, rescale_clock, include_auxiliaries))
        if scheme == ReductionScheme.DEP_VAR:
            # Written in the symbols other than the independent variable, and one shorter.
            dep_var_auxiliaries, all_invariant_monomials = self._dep_var_blocks(system)
        else:
            dep_var_auxiliaries = None
            all_invariant_monomials = list(self.invariant_monomials())
        invariant_monomials = [monomial
                               for column, monomial in enumerate(all_invariant_monomials)
                               if column not in identified]

        if scheme == ReductionScheme.PARAMETER:
            names, monomials = invariant_names, invariant_monomials
        else:
            # These two schemes keep the original independent variable, then the
            # auxiliaries, then the invariants.
            if include_auxiliaries:
                auxiliary_names = list(self._auxiliary_names_for(
                    system, scheme, normalise_parameters, rescale_clock))
                all_auxiliary_monomials = (dep_var_auxiliaries
                                           if dep_var_auxiliaries is not None
                                           else list(self.auxiliary_monomials()))
                auxiliary_monomials = [
                    monomial for column, monomial in enumerate(all_auxiliary_monomials)
                    if column not in dropped_auxiliaries]
            else:
                auxiliary_names, auxiliary_monomials = [], []

            # Normally the retained independent variable denotes itself.  Where a column
            # has been identified with it the two are one quantity, and that column's
            # monomial is the more informative name for it: the reduced system's clock is
            # that quantity, exactly as the parameter scheme's `tau` is.  Saying `t` here
            # instead would make the reduced system's own clock the one symbol whose
            # meaning this map got wrong.  Either block can hold such a column, and
            # `_clock_monomial` asks both in the same order the naming does.
            indep_monomial = self._clock_monomial(system, identified, clock_auxiliaries)

            names = ([self._reduced_clock(system, identified, clock_auxiliaries)]
                     + auxiliary_names + invariant_names)
            monomials = ([indep_monomial] + auxiliary_monomials + invariant_monomials)

        if len(names) != len(monomials):
            raise ValueError(
                'the {} scheme names {} symbols but there are {}'.format(
                    scheme, len(names), len(monomials)))

        return dict(zip(names, monomials))

    def rewrite_rules(self):
        '''
        The rewrite rules: each of the system's symbols in terms of the generating
        invariants, :meth:`invariant_monomials`, so that substituting them writes any
        rational invariant in those.

        Returns:
            dict:
                ``{symbol: what to substitute for it}``, over the system's symbols.

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.rewrite_rules()
        {K: 1, d: d/K, h: 1, k: 1, r: h*r/k, s: h*s/k, t: k*t/h, n: n/K, p: h*p/K}

        For example, :math:`r t` is an invariant.
        Substituting in the above mapping gives us a way to write it in terms of our generating set of invariants:

        .. math::
            r t \\mapsto \\left( \\frac{r}{s} \\right) \\left( s t \\right) = r t
        '''
        variables = self._validate_variables(None, self.n, 'z', True)

        rules = scale_action(variables, self.herm_mult_n * self.inv_herm_mult_d).T
        assert len(rules) == len(variables)

        # Create a dict of rules
        rules = dict(zip(variables, rules))

        return rules

    def moving_frame(self):
        '''
        Given a finite-dimensional Lie group :math:`G` acting on a manifold :math:`M`,
        a moving frame is defined as a :math:`G`-equivariant map :math:`\\rho : M \\rightarrow G`.

        We can construct a moving frame given a rational section,
        by sending a point :math:`x \\in M` to the Lie group element
        :math:`\\rho ( x )` such that :math:`\\rho ( x ) \\cdot x` lies on :math:`K`.


        >>> equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> moving_frame = translator.moving_frame()
        >>> moving_frame
        (z_1,)

        Now we can check that the moving frame moves a point to the cross-section.

        >>> translator.rational_section()
        Matrix([[1 - 1/z_1]])
        >>> scale_action(moving_frame, translator.scaling_matrix)  # \\rho(x)
        Matrix([[1, 1/z_1, z_1]])
        >>> # :math:`\\rho(x).x` should satisfy the equations of the rational section.
        >>> scale_action(moving_frame, translator.scaling_matrix).multiply_elementwise(sympy.Matrix(system.symbols).T)
        Matrix([[t, 1, z_1*z_2]])


        Another example:

        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> moving_frame = translator.moving_frame()
        >>> moving_frame
        (k/h, 1/K, h/K)

        Now we can check that the moving frame moves a point to the cross-section.

        >>> translator.rational_section()
        Matrix([[h - 1/k, K - 1, K - 1/h]])
        >>> scale_action(moving_frame, translator.scaling_matrix)  # \\rho(x)
        Matrix([[1/K, 1/K, 1/h, 1/k, h/k, h/k, k/h, 1/K, h/K]])
        >>> # :math:`\\rho(x).x` should satisfy the equations of the rational section.
        >>> scale_action(moving_frame, translator.scaling_matrix).multiply_elementwise(sympy.Matrix(system.symbols).T)
        Matrix([[1, d/K, 1, 1, h*r/k, h*s/k, k*t/h, n/K, h*p/K]])

        See :cite:`Fels1999` for more details.
        '''
        variables = self._validate_variables(None, self.n, 'z', True)

        rules = scale_action(variables, - self.herm_mult_i)
        assert len(rules) == self.r
        return tuple(rules)

    def rational_section(self):
        '''
        Given a finite-dimensional Lie group :math:`G` acting on a manifold :math:`M`,
        a cross-section :math:`K \\subset M` is a subset
        that intersects each orbit of :math:`M` in exactly one place.

        Returns:
            sympy.Matrix:
                A set of equations defining a variety that is a cross-section.

        >>> equations = 'dz_1/dt = z_1*(1+z_1*z_2);dz_2/dt = z_2*(1/t - z_1*z_2)'.split(';')
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.rational_section()
        Matrix([[1 - 1/z_1]])


        >>> equations = ['dn/dt = n*( r*(1 - n/K) - k*p/(n+d) )','dp/dt = s*p*(1 - h*p / n)']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)
        >>> translator.rational_section()
        Matrix([[h - 1/k, K - 1, K - 1/h]])


        See :cite:`Fels1999` for more details.
        '''
        variables = self._validate_variables(None, self.n, 'z', True)

        # Positive values of Vi
        vip = self.herm_mult_i
        vip = vip.applyfunc(lambda x: x if x > 0 else 0)
        # vip[vip < 0] = 0

        # Negative values of Vi
        vin = self.herm_mult_i
        vin = vin.applyfunc(lambda x: x if x < 0 else 0)

        return scale_action(variables, vip) - scale_action(variables, vin)

    ## Choosing invariants
    def extend_from_invariants(self, invariant_choice):
        '''
        Make the invariants you name part of this translator's invariants, completing them
        to a full set.  Changes this translator, as the ``multiplier_*`` operations do;
        take a :meth:`copy` first to keep the original.

        Say which invariants you want by **writing them down**.  The exponent matrix is
        still accepted, but it is the wrong thing to type: its rows are positions in the
        symbol order, so reordering the symbols silently changes what the same matrix
        means, and nothing in the matrix says which invariant it was meant to be.

        **What it does.**  Let :math:`P` be the :math:`n \\times k` matrix of exponents of
        the chosen monomials, one column each.

        1. Each must be invariant: :math:`A P = 0`.  One that is not is refused, by name.
        2. Written in the current invariants, they are :math:`W_d P`, an
           :math:`(n - r) \\times k` integer matrix: column :math:`j` says which product of
           powers of the current invariants the :math:`j`-th chosen one is.
        3. :math:`W_d P` is completed to a unimodular :math:`(n - r) \\times (n - r)`
           matrix :math:`U` whose first :math:`k` columns are :math:`W_d P`, and the
           invariant block of the multiplier becomes :math:`V_n U`.  The auxiliary block
           :math:`V_i` is not touched, so the auxiliaries are the same, :math:`A V` is
           still :math:`[H, 0]`, and :math:`V` is still unimodular.
        4. The invariant columns are put in the order the reduction schemes read them, by
           :meth:`order_invariant_columns`.

        So every chosen monomial is one of the invariants afterwards, and
        :meth:`column_of` finds it.  The other :math:`n - r - k` are a completion, and
        **which completion is not a choice anybody made**: it is the one an elimination on
        :math:`W_d P` produces, the last columns of the inverse of the normal row Hermite
        multiplier of :math:`W_d P`.  Any other completion differs from it by products of
        powers of the chosen invariants and of each other.  To choose those too, name them,
        or move them afterwards with :meth:`multiplier_add_columns`.

        **When there is none.**  :math:`U` exists exactly when the chosen invariants can
        be part of an integer basis of the invariants: when no monomial that is not a
        product of integer powers of them has a power that is.  The square of an
        invariant cannot be part of a basis, since the invariant itself is not a product
        of integer powers of its square; nor can a set in which one is a product of powers
        of the others.  Either is refused.

        Args:
            invariant_choice (iterable, str, sympy.Expr or sympy.Matrix): The invariants
                to keep.  Each is a monomial in the original symbols, written as an
                expression or a string -- ``'r*t'``, ``h*p/d`` -- and one on its own need
                not be wrapped in a list.  Alternatively the :math:`n \\times k` matrix of
                exponents, one invariant per column, in the symbol order.

        >>> translator = ODETranslator(ODESystem(equations=[
        ...     'ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']))
        >>> translator.invariant_monomials()
        Matrix([[k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0]])

        Two new invariants we think are more interesting -- the quotient of the first two
        above, and of the last two -- said by writing them:

        >>> extended = translator.copy()
        >>> extended.extend_from_invariants(['k_m1/k_2', 'c/s'])
        >>> extended.invariant_monomials()
        Matrix([[k_m1/k_2, k_m1/(e_0*k_1), e_0*k_1*t, c/s, s/e_0]])

        The columns are in the schemes' order -- parameter invariants, the clock, the
        dependents.  The order is necessary for the parameter scheme and not sufficient:
        it also needs every dependent invariant to be one dependent variable times
        parameters, and :math:`c/s` is two dependents, so the general scheme applies:

        >>> extended.scheme()
        ReductionScheme.GENERAL

        Choosing only the parameter invariant leaves the dependent invariants alone, and
        with the columns in order the parameter scheme still applies:

        >>> ratio = translator.copy()
        >>> ratio.extend_from_invariants('k_m1/k_2')
        >>> ratio.invariant_monomials()
        Matrix([[k_m1/k_2, k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0]])
        >>> ratio.scheme()
        ReductionScheme.PARAMETER

        The copy kept the original as it was:

        >>> translator.invariant_monomials()
        Matrix([[k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0]])

        The exponent matrix says the same thing, and is what the monomials are turned into.
        It has one column per invariant and one row per symbol, in the order e_0, k_1, k_2,
        k_m1, t, c, s:

        >>> by_matrix = translator.copy()
        >>> by_matrix.extend_from_invariants(sympy.Matrix([[0, 0, -1, 1, 0, 0, 0],
        ...                                                [0, 0, 0, 0, 0, 1, -1]]).T)
        >>> by_matrix.invariant_monomials() == extended.invariant_monomials()
        True

        Something that is not invariant is refused, and named:

        >>> translator.extend_from_invariants('c*s')
        Traceback (most recent call last):
            ...
        ValueError: c*s is not an invariant of the scaling action, so the system cannot be rewritten in terms of it.

        And so is a choice no basis can contain:

        >>> translator.extend_from_invariants('c**2/e_0**2')
        Traceback (most recent call last):
            ...
        ValueError: c**2/e_0**2 cannot be part of an integer basis of the invariants: some invariant that is not a product of integer powers of it has a power that is, as an invariant does with its square.  Choose invariants from which every invariant can be built with integer powers.

        A refused extension changes nothing.
        '''
        variables = self._own_system().symbols
        invariant_choice = self._as_exponent_matrix(invariant_choice, variables)
        monomials = list(scale_action(variables, invariant_choice))

        ## Step 1: Check we have invariants
        choice_actions = self.scaling_matrix * invariant_choice
        if not choice_actions.is_zero_matrix:
            offenders = [monomials[column] for column in range(invariant_choice.shape[1])
                         if not choice_actions[:, column].is_zero_matrix]
            named = ', '.join(map(str, offenders))
            raise ValueError(
                '{} {} not {} of the scaling action, so the system cannot be rewritten in '
                'terms of {}.'.format(
                    named,
                    'is' if len(offenders) == 1 else 'are',
                    'an invariant' if len(offenders) == 1 else 'invariants',
                    'it' if len(offenders) == 1 else 'them'))

        ## Step 2: complete W_d P to a unimodular matrix, in the chosen monomials' words
        try:
            column_operations = extend_rectangular_matrix(self.inv_herm_mult_d * invariant_choice)
        except ValueError:
            raise ValueError(
                '{} cannot be part of an integer basis of the invariants: some invariant '
                'that is not a product of integer powers of {} has a power that is, as an '
                'invariant does with its square.  Choose invariants from which every '
                'invariant can be built with integer powers.'.format(
                    ', '.join(map(str, monomials)),
                    'it' if len(monomials) == 1 else 'them'))

        ## Step 3: the invariant block becomes V_n U; V_i stays
        self._herm_mult[:, self.r:] = self.herm_mult_n * column_operations
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

        ## Step 4: in the order the schemes read
        self.order_invariant_columns()

    def order_invariant_columns(self):
        '''
        Put the invariant columns in the order the reduction schemes read them: those in
        the parameters alone, then those with the independent variable, then those with a
        dependent variable and not the independent one.  Within each kind the columns keep
        their order.  Changes this translator, as the ``multiplier_*`` operations do.

        It is a permutation of the invariant columns, so the invariants, the auxiliaries and
        :math:`A V` are unchanged; what changes is which column each invariant is in.  The
        parameter scheme applies only when the parameter invariants come first, then the
        clock, then the dependents, so this is what lets it apply after operations that
        move the columns -- :meth:`extend_from_invariants` calls it, and
        :meth:`multiplier_add_columns` and the other column operations leave the order to
        the caller.

        >>> translator = ODETranslator(ODESystem(equations=[
        ...     'ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...     'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']))
        >>> translator.multiplier_swap_columns(2, 6)
        >>> translator.invariant_monomials()
        Matrix([[s/e_0, k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, k_2/(e_0*k_1)]])
        >>> translator.order_invariant_columns()
        >>> translator.invariant_monomials()
        Matrix([[k_m1/(e_0*k_1), k_2/(e_0*k_1), e_0*k_1*t, s/e_0, c/e_0]])
        '''
        system = self._own_system()
        dependents = set(system.dependents)
        clock = system.independent_variable

        def kind(monomial):
            if clock in monomial.free_symbols:
                return 1
            return 2 if monomial.free_symbols & dependents else 0

        monomials = list(scale_action(system.symbols, self.herm_mult_n))
        order = sorted(range(len(monomials)), key=lambda column: (kind(monomials[column]), column))
        if order == list(range(len(monomials))):
            return
        self._herm_mult[:, self.r:] = self.herm_mult_n[:, order]
        self._inv_herm_mult = None
        self._dep_var_inv_herm_mult_cache = {}

    def copy(self):
        '''
        An independent copy of this translator: the same system, scaling, multiplier and
        naming, none of them shared.  The ``multiplier_*`` operations,
        :meth:`isolate_clock` and :meth:`extend_from_invariants` change the translator they
        are called on, so this is how to keep the original.

        :rtype: ODETranslator
        '''
        return copy.deepcopy(self)

    __copy__ = copy

    def _as_exponent_matrix(self, invariant_choice, variables):
        '''
        The exponent matrix of some chosen invariants, however they were written.

        A :class:`sympy.Matrix` is already one and is returned as it came.  Otherwise each
        entry is a monomial in `variables`, and one monomial on its own need not be wrapped
        in a list.

        Every symbol of a monomial must be one of `variables`.  `monomial_to_powers` looks
        up only the symbols it is given, so a symbol that is not among them contributes
        nothing and is silently dropped -- which would turn a typo into a different
        invariant rather than an error.

        Returns:
            sympy.Matrix: :math:`n \\times k`, one invariant per column.

        Raises:
            ValueError: If an entry is not a monomial, names a symbol the scaling action
                does not act on, or needs a fractional power.
        '''
        if isinstance(invariant_choice, sympy.MatrixBase):
            return invariant_choice

        if isinstance(invariant_choice, (str, sympy.Expr)):
            invariant_choice = [invariant_choice]

        known = set(variables)
        columns = []
        for monomial in invariant_choice:
            if isinstance(monomial, str):
                monomial = sympify_expression(monomial)

            if not is_monomial(monomial):
                raise ValueError(
                    '{} is not a monomial, so it is not something a scaling reduction can '
                    'produce: every invariant is a product of integer powers of the '
                    'symbols.  A sum of invariants is invariant, but it is written in '
                    'terms of these rather than chosen among them.'.format(monomial))

            # Every base must be one of the symbols and every exponent a whole number,
            # which is what makes the choice a Laurent monomial and so a column of
            # exponents.  Checked on the powers dict rather than per symbol, because a
            # fractional power of a product keeps the product as one base -- `sqrt(h*p/d)`
            # is `(h*p/d)**(1/2)` -- and `monomial_to_powers`, looking up only the
            # symbols it is given, would find none of them and return all zeros.
            for base, exponent in monomial.as_powers_dict().items():
                if base.is_number and not base.is_Rational:
                    # A named constant: `E`, `I`, `pi`.  Almost always `sympy.sympify`
                    # where `desr.sympify_expression` was meant -- the two print
                    # identically, so the only tell is that the name is missing from
                    # `free_symbols`.  Worth saying outright, because a modeller writing
                    # `E` for an enzyme has no reason to suspect Euler's number.
                    also_a_symbol = to_symbol(str(base))
                    raise ValueError(
                        "{} contains sympy's own {}, not a symbol named {!r}{}.  Build "
                        'the expression with desr.sympify_expression, which reads every '
                        'name as a symbol; sympy.sympify does not, and the two print the '
                        'same.'.format(
                            monomial, base, str(base),
                            ', which this system does have' if also_a_symbol in known
                            else ''))

                if base.is_number:
                    raise ValueError(
                        'Write {} without its factor of {}: only the exponents of the '
                        'symbols pick out an invariant, so the factor would be dropped '
                        'rather than honoured.'.format(monomial, base))

                if not exponent.is_Integer:
                    raise ValueError(
                        '{} needs the fractional power {} of {}, and the Hermite '
                        'multipliers this works with are integer matrices, so an '
                        'invariant has to be a product of whole-number powers.'.format(
                            monomial, exponent, base))

                if not base.is_Symbol or base not in known:
                    raise ValueError(
                        '{} names {}, which the scaling action does not act on.  It acts '
                        'on {}.'.format(monomial, base, ', '.join(map(str, variables))))

            columns.append(monomial_to_powers(monomial, variables))

        if not columns:
            raise ValueError('No invariants were given to extend from.')

        return sympy.Matrix(columns).T

    def is_scale_invariant_expr(self, expr):
        '''
        Whether an expression is left unchanged by the scaling action.

        Each symbol is multiplied by its weight in every row of the scaling matrix --
        :math:`z_j \\mapsto \\lambda_1^{A_{1j}} \\cdots \\lambda_r^{A_{rj}} z_j`.  The
        expression is scale-invariant when that changes nothing.  The test is made on the
        expression itself.  It holds for any rational expression, not only for a
        monomial: a sum is scale-invariant exactly when the :math:`\\lambda` cancel from it.

        Args:
            expr (sympy.Expr or str): The expression to test.  A string is parsed with
                the library's own convention.

        Returns:
            bool

        Raises:
            ValueError: If the expression mentions a symbol the scaling does not act on,
                since there is then no weight to give it.

        >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(equations)
        >>> translator = ODETranslator(system)

        The invariants the reduction finds are invariant, and a bare symbol the scaling
        moves is not:

        >>> all(translator.is_scale_invariant_expr(m) for m in translator.invariant_monomials())
        True
        >>> translator.is_scale_invariant_expr('s')
        False

        A sum can be invariant without being a monomial.  The two concentrations scale
        together, so their sum scales with them, and dividing by a third undoes it:

        >>> translator.is_scale_invariant_expr('c + s')
        False
        >>> translator.is_scale_invariant_expr('(c + s)/e_0')
        True

        A symbol the scaling knows nothing about is refused rather than guessed at:

        >>> translator.is_scale_invariant_expr('s/q')
        Traceback (most recent call last):
            ...
        ValueError: The scaling does not act on q, so whether s/q is invariant is not something it can say.  It acts on e_0, k_1, k_2, k_m1, t, c, s.
        '''
        variable_order = tuple(self._own_system().symbols)

        if isinstance(expr, str):
            expr = sympify_expression(expr)
        expr = sympy.sympify(expr)

        unknown = expr.free_symbols - set(variable_order)
        if unknown:
            raise ValueError(
                'The scaling does not act on {}, so whether {} is invariant is not '
                'something it can say.  It acts on {}.'.format(
                    ', '.join(sorted(map(str, unknown))), expr,
                    ', '.join(map(str, variable_order))))

        # Dummies, so that no symbol of the caller's can be mistaken for a scale, and
        # positive, so that sympy will combine their powers.
        scales = [sympy.Dummy('lambda', positive=True) for _ in range(self.r)]
        scaled = {}
        for column, symbol in enumerate(variable_order):
            factor = sympy.Integer(1)
            for row, scale in enumerate(scales):
                factor *= scale ** self.scaling_matrix[row, column]
            scaled[symbol] = factor * symbol

        difference = expr.subs(scaled, simultaneous=True) - expr
        return sympy.simplify(sympy.cancel(sympy.together(difference))) == 0



def scale_action(vect, scaling_matrix):
    '''
    Given a vector of sympy expressions, determine the action defined by scaling_matrix
    I.e. Given vect, calculate vect^scaling_matrix (in notation of Hubert Labahn).

    Args:
        vect (iter of sympy.Expression):
            Element of the algebraic torus that is going to act on the system.
        scaling_matrix (sympy.Matrix):
            Matrix that defines the action on the system.

    Returns:
        sympy.Matrix:
            Matrix that, when multiplied element-wise with an element of the manifold, gives the result of the action.


    Example 3.3

    >>> x = sympy.var('x')
    >>> A = sympy.Matrix([[2, 3]])
    >>> scale_action([x], A)
    Matrix([[x**2, x**3]])

    Example 3.4

    >>> v = sympy.var('m v')
    >>> A = sympy.Matrix([[6, 0, -4, 1, 3], [0, 3, 1, -4, 3]])
    >>> scale_action(v, A)
    Matrix([[m**6, v**3, v/m**4, m/v**4, m**3*v**3]])
    '''
    assert len(vect) == scaling_matrix.shape[0]
    out = []
    for col in scaling_matrix.T.tolist():
        mon = 1
        for var, power in zip(vect, col):
            mon *= var ** power
        out.append(mon)
    return sympy.Matrix(out).T

def extend_rectangular_matrix(matrix_):
    """
    Given a rectangular :math:`n \\times m` integer matrix, extend it to a unimodular one by appending columns.

    Parameters
    ----------
    matrix_ : sympy.Matrix
        The rectangular matrix to be extended.


    Returns
    -------
    sympy.Matrix
        Square matrix of determinant 1.


    >>> matrix_ = sympy.Matrix([[1, 0],
    ...                         [0, 1],
    ...                         [0, 0],])
    >>> extend_rectangular_matrix(matrix_)
    Matrix([
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1]])

    A matrix that cannot be extended to a unimodular one is refused.

    >>> matrix_[0, 0] = 2
    >>> extend_rectangular_matrix(matrix_=matrix_)
    Traceback (most recent call last):
        ...
    ValueError: Unable to extend the matrix
    Matrix([[2, 0], [0, 1], [0, 0]])
    to a unimodular matrix.

    We can extend some more interesting matrices.

    >>> matrix_ = sympy.Matrix([[3, 2],
    ...                         [-2, 1],
    ...                         [5, 6],])
    >>> extend_rectangular_matrix(matrix_)
    Matrix([
    [ 3, 2, -3],
    [-2, 1,  1],
    [ 5, 6, -6]])
    """
    matrix_ = matrix_.copy()
    if len(matrix_.shape) != 2:
        raise ValueError('Can only extend arrays of dimension 2, not {}'.format(len(matrix_.shape)))

    n, m = matrix_.shape

    # Assume we have more rows than columns
    if n < m:
        return extend_rectangular_matrix(matrix_.T).T
    elif n == m:
        return matrix_

    # Compute the unique normal row Hermite multiplier, so that multiplier . matrix_ = [I; 0].
    # matrix_ extends to a unimodular matrix exactly when this row HNF is [I; 0]; then
    # [matrix_ | extension] = multiplier^-1, so the canonical extension is the last n - m
    # columns of multiplier^-1.  Using the *normal* (unique) Hermite multiplier makes the
    # extension unique and independent of the underlying HNF backend, unlike the non-unique
    # transformation matrices returned by the Smith normal form.
    hermite_normal_form, multiplier = normal_hnf_row(matrix_)

    # Extendable to a determinant +-1 matrix exactly when the row HNF is the identity on top of zeros.
    if (hermite_normal_form[:m, :] != sympy.eye(m)) or (not hermite_normal_form[m:, :].is_zero_matrix):
        raise ValueError('Unable to extend the matrix\n{}\nto a unimodular matrix.'.format(matrix_))

    extension = _int_inv(multiplier)[:, m:]

    extended = sympy.Matrix.hstack(matrix_, extension)

    assert extended.shape[0] == extended.shape[1] == n
    if abs(extended.det()) != 1:
        raise RuntimeError('Extended matrix\n{}\nhas determinant {}, not +-1'.format(extended, extended.det()))

    return extended

__all__ = ['ODETranslator', 'ReductionScheme', 'scale_action', 'extend_rectangular_matrix',
           'NAMING_SCHEME_KEYS', 'DEFAULT_NAMING_SCHEME', 'RoundTripSymbols']

if __name__ == '__main__':
    import doctest
    doctest.testmod()
