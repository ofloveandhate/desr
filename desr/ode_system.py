import itertools
import re
import warnings

import sympy

from desr.matrix_normal_forms import hnf_col, hnf_row, normal_hnf_col
from desr.sympy_helper import (CONSISTENCY_TOLERANCE, expressions_to_variables,
                               unique_array_stable, monomial_to_powers,
                               sympify_expression, to_symbol)
from desr.tex_tools import (TexParseError, expr_to_tex, tex_to_sympy, _read_tex_line,
                            variable_at_zero)


def _same_expression(first, second):
    '''
    Whether two expressions are equal as functions.  For rational functions, which is what
    a system's rates, values and relations are, this is exact: they are equal when their
    difference cancels to zero over a common denominator.  For others (a root, an
    exponential) :func:`sympy.simplify` is tried as well, and an expression it cannot show
    to be zero counts as nonzero, so two equal expressions may be reported unequal but two
    unequal ones are never reported equal.
    '''
    difference = sympy.sympify(first) - sympy.sympify(second)
    if sympy.cancel(difference) == 0:
        return True
    return sympy.simplify(difference) == 0


def _same_relation(first, second):
    '''
    Whether two equations hold at the same points: whether the numerators of
    `lhs - rhs`, over a common denominator, are a nonzero constant multiple of each
    other.  ``a = 2*b`` is ``2*a = 4*b``; ``a**2 = b**4`` is not ``a = b**2``, since the
    first also holds where ``a = -b**2``.
    '''
    numerators = [sympy.fraction(sympy.cancel(equation.lhs - equation.rhs))[0]
                  for equation in (first, second)]
    if numerators[1] == 0:
        return numerators[0] == 0
    ratio = sympy.cancel(numerators[0] / numerators[1])
    return ratio.is_number and ratio != 0


def _same_requirement(first, second):
    '''Whether two same-dimension requirements, ``(lhs, rhs)``, relate the same two sides.'''
    return any(_same_expression(first[0], a) and _same_expression(first[1], b)
               for a, b in (second, second[::-1]))


def _same_collection(first, second, same):
    '''Whether every item of each has one `same` as it in the other.'''
    return (all(any(same(a, b) for b in second) for a in first)
            and all(any(same(a, b) for a in first) for b in second))


def _same_mapping(first, second):
    '''Whether two dicts have the same keys, with values that are the same expression.'''
    return (set(first) == set(second)
            and all(_same_expression(first[key], second[key]) for key in first))


#: A derivative line of plain equations, ``d<name>/d<name> = rate``, with the two names
#: and the rate as its groups.  Spaces may stand around every part, so
#: ``d space / d time = ...`` is one.  A name begins with a letter or an underscore, so
#: ``d1/d2 = 3`` is not one, and neither is anything with a ``*`` in it: a symbol named
#: ``d`` is an ordinary symbol.
_DERIVATIVE_LINE = re.compile(
    r'^\s*d\s*([A-Za-z_]\w*)\s*/\s*d\s*([A-Za-z_]\w*)\s*=+\s*(.*)$', re.DOTALL)


def _equations_by_symbol(equations, indep_var):
    '''
    ``{symbol: rate}`` from ``(name, rate)`` pairs, refusing a second equation for a symbol.

    Every way of building a system collects its equations here, so that two equations for
    one symbol are refused however they were written, rather than the later one silently
    replacing the earlier.  Names and rates may be strings or sympy objects.

    Raises:
        ValueError: If one symbol is given two equations, or is given twice with
            :const:`None` among them.
    '''
    by_symbol = {}
    for name, rate in equations:
        symbol = to_symbol(name) if isinstance(name, str) else name
        rate = sympify_expression(rate) if isinstance(rate, str) else sympy.sympify(rate)
        if symbol in by_symbol:
            if by_symbol[symbol] is not None and rate is not None:
                raise ValueError(
                    '{0} is given two equations, d{0}/d{1} = {2} and d{0}/d{1} = {3}.'.format(
                        symbol, indep_var, by_symbol[symbol], rate))
            # None declares a parameter rather than giving an equation, and says so.
            def stated(value):
                return ('None, declaring it a parameter' if value is None
                        else 'd{}/d{} = {}'.format(symbol, indep_var, value))
            raise ValueError('{} is given twice, {} and {}.'.format(
                symbol, stated(by_symbol[symbol]), stated(rate)))
        by_symbol[symbol] = rate
    return by_symbol


def _as_equation_sides(equation, what, method):
    '''
    Split a whole equation into its two sides.

    A constraint and an initial condition are each written as one equation on paper, so the
    methods that take them accept them that way -- as a string, or as a :class:`sympy.Eq`.

    Args:
        equation: A string holding one ``=`` or ``==``, or a :class:`sympy.Eq`.
        what (str): What kind of thing it should be, for the error messages.
        method (str): The method to name in the error messages.

    Returns:
        tuple: `(lhs, rhs)`, each still in whatever form it arrived in.

    Raises:
        ValueError: If there is no equals sign, or more than one.
    '''
    if isinstance(equation, sympy.Eq):
        return equation.lhs, equation.rhs

    if not isinstance(equation, str):
        raise ValueError(
            '{} was given a single {}, which is one side of an equation rather than a '
            'whole one.  Pass one string or sympy.Eq holding the {}.'.format(
                method, type(equation).__name__, what))

    if ':=' in equation:
        raise ValueError(
            '{!r} is a definition, written with :=, and {} takes {}.  A definition is '
            'given with add_definition.'.format(equation, method, 'an ' + what if what[0] in
                                                'aeiou' else 'a ' + what))

    # One or more `=` is one separator, so `=` and `==` read the same way -- the second is
    # how a constraint prints, and retyping what was printed should work.
    sides = [side.strip() for side in re.split(r'=+', equation)]
    if len(sides) != 2:
        raise ValueError(
            '{!r} has {} equals signs, so it is not one {}.  Write one '
            'equation.'.format(equation, len(sides) - 1, what))

    return sides[0], sides[1]


def _as_definition_sides(definition, method):
    '''
    Split a definition, ``name := expression``, into its two sides.

    Args:
        definition (str): One ``:=``, with a name on its left.
        method (str): The method to name in the error messages.

    Returns:
        tuple: `(name, expression)`, still as strings.

    Raises:
        ValueError: If there is no ``:=``, or more than one.
    '''
    if not isinstance(definition, str):
        raise ValueError(
            '{} was given a single {}.  Pass one string, "name := expression", or the name '
            'and the expression separately.'.format(method, type(definition).__name__))
    sides = [side.strip() for side in definition.split(':=')]
    if len(sides) != 2:
        raise ValueError(
            '{!r} is not one definition.  A definition is written "name := expression"; a '
            'relation among symbols the system already has is a constraint, given with '
            'add_constraint.'.format(definition))
    return sides[0], sides[1]


def _holds_identically(relation):
    '''
    Whether a relation holds whatever its symbols are, so that stating it says nothing.

    Sympy settles some on construction (``Eq(a, a)`` is ``True``) but not all:
    ``k/(s*(k + 1)) + 1/(s*(k + 1)) == 1/s`` needs simplifying to be seen.

    Args:
        relation: A :class:`sympy.Eq`, or the boolean sympy made of one.

    Returns:
        bool
    '''
    if relation == sympy.true:
        return True
    if relation == sympy.false:
        return False
    return sympy.simplify(relation.lhs - relation.rhs) == 0


def _terms_scaling_differently(expression, symbols, scaling_matrix):
    '''
    Two terms of an expression that a scaling moves by different factors, if there are.

    An expression has a single dimension when every term of its numerator scales alike, and
    every term of its denominator does.

    Args:
        expression (sympy.Expr): In `symbols`.
        symbols (list of sympy.Symbol): The columns of `scaling_matrix`.
        scaling_matrix (sympy.Matrix): One row per scaling symmetry.

    Returns:
        tuple: Two terms that scale differently, or ``()`` if all agree.
    '''
    numerator, denominator = sympy.together(expression).as_numer_denom()
    for part in (numerator, denominator):
        terms = sympy.Add.make_args(sympy.expand(part))
        reference = terms[0]
        for term in terms[1:]:
            powers = sympy.Matrix(monomial_to_powers(term / reference, symbols))
            if not (scaling_matrix * powers).is_zero_matrix:
                return (reference, term)
    return ()


def _is_introduction(old, new, names):
    '''
    Whether substituting `new` for `old` names an expression: `old` is not a single symbol,
    and `new` is a symbol the system does not have.

    Args:
        old, new (sympy.Expr): One pair of a substitution.
        names (set): The system's symbols and defined names.
    '''
    return (not isinstance(old, sympy.Symbol) and not old.is_number
            and isinstance(new, sympy.Symbol) and new not in names)


def _as_initial_condition_pairs(initial_conditions):
    '''
    Normalise the ways an initial condition can be written into `(variable, value)` pairs.

    ``C(0) = 0`` is how it is written on paper, so that is accepted, and so is the bare
    ``C`` that only this method ever needed.  Which means all of these say the same thing::

        {'C': 0}                  {'C(0)': 0}
        'C(0) = 0'                ['C(0) = 0']               {'C(0) = 0'}

    Args:
        initial_conditions: A dict keyed by variable or by ``variable(0)``; one equation as
            a string or :class:`sympy.Eq`; or any iterable of such equations.

    Returns:
        list: `(variable, value)` pairs, the variable still a string or symbol.

    Raises:
        ValueError: If an equation does not have exactly one equals sign, or if neither
            side of one is a variable at zero.
    '''
    if isinstance(initial_conditions, dict):
        # `C(0)` or plain `C`; the notation is allowed but not required, since the method
        # is only ever about initial conditions.
        pairs = []
        for variable, value in initial_conditions.items():
            if isinstance(variable, str):
                variable = variable_at_zero(variable) or variable
            pairs.append((variable, value))
        return pairs

    if isinstance(initial_conditions, (str, sympy.Basic)):
        initial_conditions = [initial_conditions]

    pairs = []
    for equation in initial_conditions:
        lhs, rhs = _as_equation_sides(equation, 'initial condition',
                                      'update_initial_conditions')

        at_zero = _side_at_zero(lhs)
        if at_zero is None:
            at_zero, rhs = _side_at_zero(rhs), lhs

        if at_zero is None:
            raise ValueError(
                'Neither side of {!r} is a variable at zero, so it does not say what '
                'anything starts at.  Write it as `C(0) = 0`.'.format(equation))

        pairs.append((at_zero, rhs))
    return pairs


def _side_at_zero(side):
    '''
    The variable in one side of an equation, when that side is `C(0)`, else :const:`None`.

    Handles the two shapes a side arrives in: the text of a string equation, and the
    :class:`sympy.Function` that :func:`desr.tex_tools.tex_to_sympy` produces for the same
    notation, so a parsed line can be handed straight back.
    '''
    if isinstance(side, str):
        return variable_at_zero(side)

    if isinstance(side, sympy.core.function.AppliedUndef) and side.args == (sympy.S.Zero,):
        return to_symbol(side.func.__name__)

    return None


class ConflictingParameterValues(ValueError):
    '''
    Raised when the values given for a system's parameters contradict one of its
    constraints.

    A constraint says something true of the parameters, so values that do not satisfy it
    and a constraint that the values do not satisfy are the same mistake seen from two
    sides, and there is no way to tell which of them the caller got wrong.  Preferring
    either silently is how a wrong number reaches a paper.

    The numeric half of the library raises its own
    :class:`desr.numerics.ConflictingKnownValues` for the neighbouring case: values of
    the original symbols *at a point* on a solution that do not agree with each other.
    Two exceptions, because `parameter_values` and `known_values` are two different
    things -- the first holds the values of the parameters, true everywhere, and the second
    holds measurements at one time.
    '''
    pass


def _as_substitution_pairs(to_sub, extra_args):
    '''
    Normalise the argument shapes :meth:`sympy.core.basic.Basic.subs` accepts into a list of
    `(old, new)` pairs, so that :meth:`ODESystem.subs` takes the same shapes sympy does.

    Args:
        to_sub: A dict, an iterable of `(old, new)` pairs, or the `old` of an `old, new` pair.
        extra_args (tuple): The positional arguments following `to_sub`; either empty, or the
            single `new` of an `old, new` pair.

    Returns:
        list: The `(old, new)` pairs, in the order given.  A dict keeps its insertion order.
    '''
    if extra_args:
        if len(extra_args) > 1:
            raise ValueError('subs takes either one argument -- a dict or an iterable of '
                             '(old, new) pairs -- or two, an old and a new.  Got {} '
                             'arguments.'.format(1 + len(extra_args)))
        return [(to_sub, extra_args[0])]

    if isinstance(to_sub, dict):
        return list(to_sub.items())

    if isinstance(to_sub, (str, sympy.Basic)):
        raise ValueError('subs was given a single {} with nothing to replace it by.  Pass a '
                         'dict, an iterable of (old, new) pairs, or both an old and a '
                         'new.'.format(type(to_sub).__name__))

    pairs = [tuple(pair) for pair in to_sub]
    for pair in pairs:
        if len(pair) != 2:
            raise ValueError('subs expects (old, new) pairs; got a group of {}: '
                             '{}.'.format(len(pair), pair))
    return pairs


class ODESystem(object):
    '''
    A system of differential equations.

    **The vocabulary**, since it is a thing that trips people up:

    - :attr:`~desr.ode_system.ODESystem.symbols` is every name the system declares.  It
      is what :math:`n` counts.
    - :attr:`~desr.ode_system.ODESystem.parameters` are the :math:`p` symbols with no
      equation of their own.
    - the *variables* are the rest -- the ones that actually vary -- namely
      :attr:`~desr.ode_system.ODESystem.independent_variable` and the :math:`q`
      :attr:`~desr.ode_system.ODESystem.dependents`.

    So :math:`\\textrm{symbols} = \\textrm{parameters} + \\textrm{variables}` and
    :math:`n = p + 1 + q`.

    :attr:`~desr.ode_system.ODESystem.derivatives` is an ordered tuple the same length as
    `symbols`, holding each derivative with respect to the independent variable.  The
    classification is read straight off it, which is why it is exhaustive: the independent
    variable, a :const:`None` for a parameter, or an expression for a dependent.

    An equation that says zero is still an equation.  :math:`dw/dt = 0` states that
    :math:`w` is *conserved*, which is a fact about a dependent; to say instead that it does
    not vary at all, name it in `parameters` or call
    :meth:`~desr.ode_system.ODESystem.make_parameter`.  Both print as `0`, so only the
    classification tells them apart -- see :attr:`~desr.ode_system.ODESystem.symbol_kinds`.

    Build one from a form that says which derivative belongs to which symbol:

    >>> x, y, k = sympy.symbols('x y k')
    >>> ODESystem({x: -k*x + y, y: x})
    dt/dt = 1
    dx/dt = -k*x + y
    dy/dt = x
    parameters: k
    >>> ODESystem(equations=['dx/dt = -k*x + y', 'dy/dt = x']) == ODESystem({x: -k*x + y, y: x})
    True

    Args:
        derivative_dict (dict, optional): ``{symbol: its derivative}``, as
            :meth:`from_dict` takes it.  Symbols and expressions may be given as strings.
        equations (str or list of str, optional): Equations of the form ``dx/dt = ...``,
            as :meth:`from_equations` takes them.
        tex (str, optional): LaTeX, as :meth:`from_tex` takes it.
        **options: Passed to whichever of those methods builds the system, such as
            ``indep_var``, ``initial_conditions`` and ``parameters``.

    Exactly one of the three forms is given.  A string is not taken without its keyword,
    since equations and LaTeX read some text differently, and parallel lists of symbols
    and derivatives are not taken at all: they do not say which derivative is whose.

    '''

    def __init__(self, derivative_dict=None, *refused, equations=None, tex=None, **options):
        given = [form for form, value in (('a dict of derivatives', derivative_dict),
                                          ('equations=', equations), ('tex=', tex))
                 if value is not None]
        if (isinstance(derivative_dict, (list, tuple)) and not refused
                and derivative_dict and all(isinstance(each, str) for each in derivative_dict)):
            raise TypeError(
                'A list of strings is read as equations when it is named so: '
                'ODESystem(equations=[...]).')
        if refused or isinstance(derivative_dict, (list, tuple)):
            raise TypeError(
                'An ODESystem is not built from parallel lists of symbols and '
                'derivatives, which do not say which derivative belongs to which '
                'symbol.  Pass a dict, ODESystem({x: rate_of_x, ...}), or the '
                'equations themselves, ODESystem(equations=[\'dx/dt = ...\']) or '
                'ODESystem(tex=r\'\\frac{dx}{dt} = ...\').')
        if isinstance(derivative_dict, str):
            raise TypeError(
                'A string can be equations or LaTeX, and the two read some text '
                'differently, so say which: ODESystem(equations=...) or '
                'ODESystem(tex=...).')
        if len(given) != 1:
            raise TypeError(
                'An ODESystem is built from exactly one of a dict of derivatives, '
                'equations= or tex=; {}.'.format(
                    'none was given' if not given else ' and '.join(given) + ' were given'))
        if tex is not None:
            built = ODESystem.from_tex(tex, **options)
        elif equations is not None:
            built = ODESystem.from_equations(equations, **options)
        else:
            built = ODESystem.from_dict(derivative_dict, **options)
        self.__dict__.update(built.__dict__)

    @classmethod
    def _from_variables(cls, variables, derivatives, **options):
        '''
        A system from parallel tuples of its symbols and their derivatives.

        For the library's own use, which builds systems -- reduced ones above all -- from
        exactly these tuples, with the record a reduction carries.  The public
        constructor takes only forms that say which derivative belongs to which symbol.

        Args:
            variables (tuple of sympy.Symbol): Ordered tuple of symbols.  The argument keeps its
                old name for now; it is the `symbols` of the constructed system.
            derivatives (tuple of sympy.Expression): Ordered tuple of derivatives, :const:`None` for a parameter.
            indep_var (sympy.Symbol, optional): Independent variable we are differentiating with respect to.
            initial_conditions (dict, optional): ``{dependent variable: its initial value}``.
            same_dimensions (iter of pairs, optional): ``(lhs, rhs)`` pairs, each a
                requirement of :meth:`require_same_dimension`.
            parameters (iter of str or sympy.Symbol, optional): Symbols to treat as parameters,
                discarding the zero equations they were given.
            scheme (desr.ode_translation.ReductionScheme, optional): For a reduced system, which reduction produced
                it.  **Stored, not inferred**: a reduced system handed on by itself cannot work
                out where it came from, and inferring is only right when
                :meth:`~desr.ode_translation.ODETranslator.translate` did the choosing.
            reduction_scaling_matrix (sympy.Matrix, optional): For a reduced system, the
                scaling matrix the reduction used, over the original system's symbols.  It
                may be only part of the original system's maximal scaling.
            auxiliary_names (iter of sympy.Symbol, optional): For a reduced system, which of
                its symbols are auxiliaries -- normalised directions, free to be set to
                anything.  Also stored rather than inferred: auxiliary-ness is a fact about
                which block of the Hermite multiplier a symbol came from, and nothing in the
                reduced system's own equations records it.
            physical_dimensions (dict, optional): Declared physical dimensions, as
                :meth:`set_dimension` records them.
            original_system (ODESystem, optional): For a reduced system, the system it was
                reduced from.  `named_symbols`' monomials are written in *that* system's
                symbols, so without it the record names symbols belonging to nobody, and two
                different originals using the same letters are indistinguishable.  It is also
                what tells a reduction this library produced from one assembled by hand.
            forward_monomials (iter of sympy.Expr, optional): For a reduced system, what every
                column of the Hermite multiplier stands for, as a monomial in the original
                symbols, in column order -- the `r` auxiliaries and then the invariants.
                This is `named_symbols` completed: that one is keyed by the symbols the
                reduction kept, so a column it normalised away or identified with the clock
                has no entry there, and the change of variables is one column short of
                square.  With this it is square, and a reduced system is enough on its own
                to carry numbers across the reduction in either direction.
            named_symbols (dict, optional): For a reduced system, what each of its symbols
                stands for: a map to the Laurent monomial in the *original* system's symbols
                that it denotes.  Stored rather than asked of a translator afterwards, because
                a translator is a machine whose multiplier and naming scheme can be changed
                after it has produced a system -- and then its answers describe a different
                reduction than the one in hand.  Together with `normalisations` this is the
                whole change of variables: the exponent vectors of these monomials are the
                multiplier columns that produced them, so a reduced system carrying both can
                be read, and reversed, without reference to the machine that made it.
            normalisations (dict, optional): For a reduced system, the original symbols that
                the reduction set to 1, and the 1 it set them to.  Stored because it is a
                statement about the *original* system's symbols, which the reduced system no
                longer mentions: nothing in a reduced system records which of the original
                parameters were normalised to obtain it.  See
                :meth:`~desr.ode_translation.ODETranslator.normalisations`.
        '''
        system = cls.__new__(cls)
        system._setup(variables, derivatives, **options)
        return system

    def _refuse_one_spelling_for_two_symbols(self, adding=()):
        '''
        Refuse a system in which two different sympy symbols have one name.

        `adding` holds symbols about to join the system, checked with it before they do.

        A sympy symbol made with assumptions, ``sympy.Symbol('s', positive=True)``, is a
        different object from the plain ``s`` that desr reads a name as, so a system given
        the one and equations written in the other would carry two symbols called `s`.
        Which is meant cannot be told, and every later step would treat them as two.

        Raises:
            ValueError: naming the spelling and how the two differ.
        '''
        symbols = set(self._variables) | set(adding)
        for derivative in self._derivatives:
            if derivative is not None:
                symbols |= sympy.sympify(derivative).free_symbols
        by_name = {}
        for symbol in symbols:
            by_name.setdefault(str(symbol), set()).add(symbol)
        for name, spelled in sorted(by_name.items()):
            if len(spelled) < 2:
                continue
            # The assumptions as written, where sympy keeps them, rather than every one
            # they imply.
            written = [getattr(symbol, '_assumptions_orig', symbol.assumptions0)
                       for symbol in spelled]
            assumptions = sorted({', '.join('{}={}'.format(key, value)
                                            for key, value in sorted(given.items()))
                                  for given in written
                                  if given and given != {'commutative': True}})
            raise ValueError(
                'Two different symbols are both called {name}{told}.  desr reads a name as a '
                'plain symbol; give {name!r}, or sympy.Symbol({name!r}), wherever the symbol '
                'is passed.'.format(
                    name=name,
                    told=(', one made with the assumptions {}'.format(', '.join(assumptions))
                          if assumptions else '')))

    def _setup(self, variables, derivatives, indep_var=None, initial_conditions=None, same_dimensions=None, constraints=None, is_reduced=False, parameters=None, scheme=None, reduction_scaling_matrix=None, auxiliary_names=None, parameter_values=None, normalisations=None, named_symbols=None, original_system=None,
               forward_monomials=None, physical_dimensions=None, definitions=None):
        self._variables = tuple(variables)
        self._derivatives = tuple(derivatives)
        # Set first: the equations may be written with an abbreviation, and every check
        # below has to know which names are abbreviations rather than unknown symbols.
        self._definitions = dict(definitions or {})

        self._indep_var = to_symbol('t') if indep_var is None else indep_var

        # initialize some class member storage
        self._initial_conditions = {}
        self._parameter_values = {}
        self._constraints = []
        # (lhs, rhs) pairs, each saying [lhs] = [rhs].
        self._same_dimension_requirements = []
        self._is_reduced = is_reduced

        # What a reduced system cannot re-derive about itself, and so must carry.
        self._scheme = scheme
        self._reduction_scaling_matrix = (None if reduction_scaling_matrix is None
                                          else sympy.Matrix(reduction_scaling_matrix))
        self._auxiliary_names = tuple(auxiliary_names or ())
        self._normalisations = dict(normalisations or {})
        self._named_symbols = None if named_symbols is None else dict(named_symbols)
        self._physical_dimensions = dict(physical_dimensions or {})
        self._forward_monomials = (None if forward_monomials is None
                                  else tuple(forward_monomials))
        self._original_system = original_system

        # sanity checks
        assert len(self._variables) == len(self._derivatives)
        assert self._derivatives[self.independent_variable_index] == sympy.sympify(1)
        self._refuse_one_spelling_for_two_symbols()

        # Reclassify before anything else reads the derivatives, so that the rest of
        # construction sees the system the caller asked for.
        if parameters is not None:
            for parameter in parameters:
                self.make_parameter(parameter)

        # carry over additional arguments
        if initial_conditions is not None:
            self.update_initial_conditions(initial_conditions=initial_conditions)

        for lhs, rhs in same_dimensions or ():
            self.require_same_dimension(lhs, rhs)

        if constraints is not None:
            if type(constraints) is not list:
                raise TypeError(f'constraints must be a list of sympy equalities')

            for c in constraints:
                if not isinstance(c,sympy.core.relational.Equality):
                    raise TypeError(f'{c} is not a sympy equality.  Constraints must be sympy equalities.')
            self._constraints = constraints

        # After the constraints, because a value is checked against them, and this branch
        # assigns `_constraints` directly rather than going through `add_constraint`.
        if parameter_values is not None:
            self.update_parameter_values(parameter_values)

        self._variable_sanity_check()


    def __eq__(self, other):
        '''
        Two systems are equal when they state the same thing: the same symbols and
        independent variable, the same equations, definitions, constraints, initial
        conditions, values, same-dimension requirements and declared physical dimensions.
        Expressions are compared as functions, so a rate written two ways is one rate, and
        constraints as relations, in any order.  How a reduced system was made is not
        compared.

        The symbol order is not compared either, but it is the column order of the
        scaling matrix, so two equal systems in different orders may reduce differently.
        Equal systems whose orders differ say so with a :class:`UserWarning`.

        >>> one = ODESystem.from_equations(['dx/dt = x/(1 + x)'])
        >>> one == ODESystem.from_equations(['dx/dt = (x + x**2)/(1 + x)**2'])
        True
        >>> constrained = ODESystem.from_equations(['dx/dt = a*x - b*x**2'])
        >>> constrained.add_constraint('a', 'b')
        >>> constrained == ODESystem.from_equations(['dx/dt = a*x - b*x**2'])
        False
        '''
        if type(self) is not type(other):
            return False

        if set(self.symbols) != set(other.symbols):
            return False
        if self._indep_var != other._indep_var:
            return False

        # The equations: a parameter has none.
        self_der, other_der = self.derivative_dict, other.derivative_dict
        for symbol in self.symbols:
            rate, other_rate = self_der.get(symbol), other_der.get(symbol)
            if (rate is None) != (other_rate is None):
                return False
            if rate is not None and not _same_expression(rate, other_rate):
                return False

        if not (_same_mapping(self._definitions, other._definitions)
                and _same_mapping(self._initial_conditions, other._initial_conditions)
                and _same_mapping(self._parameter_values, other._parameter_values)
                and _same_mapping(self._physical_dimensions, other._physical_dimensions)
                and _same_collection(self._constraints, other._constraints,
                                     _same_relation)
                and _same_collection(self._same_dimension_requirements,
                                     other._same_dimension_requirements,
                                     _same_requirement)):
            return False

        if tuple(self.symbols) != tuple(other.symbols):
            warnings.warn(
                'These systems are equal, but their symbols are in different orders, {} '
                'and {}.  The order is the column order of the scaling matrix, so they '
                'may reduce differently.'.format(
                    ', '.join(map(str, self.symbols)), ', '.join(map(str, other.symbols))),
                UserWarning, stacklevel=2)
        return True

    def copy(self):
        '''
        Returns:
            ODESystem: A copy of the system.
        '''
        system = ODESystem._from_variables(self._variables, self._derivatives, indep_var=self._indep_var,
                           is_reduced=self.is_reduced,
                           same_dimensions=self._same_dimension_requirements,
                           scheme=self._scheme,
                           reduction_scaling_matrix=self._reduction_scaling_matrix,
                           auxiliary_names=self._auxiliary_names,
                           normalisations=self._normalisations,
                           named_symbols=self._named_symbols,
                           original_system=self._original_system,
                           forward_monomials=self._forward_monomials,
                           physical_dimensions=self._physical_dimensions,
                           definitions=self._definitions)
        system.update_initial_conditions(self.initial_conditions)
        for eqn in self.constraints:
            system.add_constraint(eqn.lhs, eqn.rhs)
        # After the constraints, so the copy's values are checked against them exactly as
        # the original's were.  A copy that could not reproduce the original would mean
        # the original was never valid.
        system.update_parameter_values(self.parameter_values)


        return system

    @property
    def is_reduced(self):
        return self._is_reduced


    @property
    def independent_variable(self):
        """
        Return the independent variable: the one everything is differentiated with respect to.

        Hubert & Labahn call it *time*, which it usually is.  The library does not insist on
        that -- it could be arclength or a spatial coordinate -- so the general name is used
        here, with :py:attr:`~indep_var` as a short alias for typing at a prompt.

        Returns:
            sympy.Symbol
        """
        return self._indep_var

    #: Short alias for :py:attr:`~independent_variable`.  The library itself spells the name
    #: out, so that a search for the long form finds every use within desr.
    indep_var = independent_variable

    @property
    def independent_variable_index(self):
        """
        Return the index of the independent variable in :py:attr:`~symbols`.

        Under the canonical order this equals :py:attr:`~num_parameters`, since the
        parameters come first.

        Return:
             int
        """
        return self.symbols.index(self.independent_variable)

    #: Short alias for :py:attr:`~independent_variable_index`.
    indep_var_index = independent_variable_index

    @property
    def symbols(self):
        '''
        Every symbol the system declares: the parameters, the independent variable and the
        dependent variables, in order.

        **The vocabulary.**  `symbols` is the collective; it is what :math:`n` counts.  The
        *variables* are the ones that actually vary -- the independent variable and the
        dependents -- and the *parameters* are the rest.  So

        .. math::

            \\textrm{symbols} = \\textrm{parameters} + \\textrm{variables},
            \\qquad n = p + 1 + q.

        Returns:
            tuple: Ordered tuple of every symbol in the system.
        '''
        return self._variables

    @property
    def parameters(self):
        '''
        The parameters of the system: the symbols with no equation of their own.

        A symbol whose equation says zero is *conserved*, which is a different thing, and so
        is a dependent rather than a parameter.  See :attr:`~desr.ode_system.ODESystem.dependents`.

        Returns:
            tuple: The parameters, in symbol order.

        >>> system = ODESystem.from_equations(['dz/dt = a*z', 'dw/dt = 0'])
        >>> system.parameters
        (a,)
        >>> system.dependents
        (w, z)
        '''
        return tuple(var for var, deriv in zip(self.symbols, self._derivatives) if deriv is None)

    @property
    def num_parameters(self):
        '''
        Returns:
            int: The number of parameters.
        '''
        return len(self.parameters)

    @property
    def dependents(self):
        '''
        The dependents: the symbols with an equation of their own, excluding the independent
        variable.

        ``dependents`` is short for the dependent variables, so that it pairs with
        :attr:`~parameters` without either needing a noun bolted on.

        A conserved symbol, whose equation says zero, is a dependent.

        Returns:
            tuple: The dependents, in symbol order.

        >>> _input = {'x': 'c_0*x*y', 'y': 'c_1*(1-x)*(1-y)*t'}
        >>> _input = {sympy.Symbol(k): sympy.sympify(v) for k, v in _input.items()}
        >>> system = ODESystem.from_dict(_input)
        >>> system.dependents
        (x, y)

        A dependent may move at unit rate; being told apart from the independent variable is
        a matter of which symbol it is, not of what its equation happens to say.

        >>> ODESystem.from_equations(['dx/dt = 1']).dependents
        (x,)
        '''
        return tuple(var for var, deriv in zip(self.symbols, self._derivatives)
                     if deriv is not None and var != self.independent_variable)

    @property
    def num_dependents(self):
        '''
        Returns:
            int: The number of dependents, excluding the independent variable.
        '''
        return len(self.dependents)

    @property
    def variables(self):
        '''
        The symbols that actually vary: the independent variable, then the dependents.

        The complement of :attr:`~parameters` within :attr:`~symbols`, and the set the
        classification rule asks about -- an invariant is a parameter exactly when its
        monomial involves none of these.

        Note that this is **not** what `variables` meant before 2.0, when it was the
        collective and is now :attr:`~symbols`.  The rename went in first and this came
        back afterwards, so that nothing could silently receive the shorter tuple.

        Returns:
            tuple: The independent variable followed by the dependents.

        >>> system = ODESystem.from_equations(['dz/dt = a*z', 'dw/dt = 0'])
        >>> system.symbols
        (a, t, w, z)
        >>> system.parameters, system.variables
        ((a,), (t, w, z))
        >>> system.num_parameters + system.num_variables == len(system.symbols)
        True
        '''
        return (self.independent_variable,) + self.dependents

    @property
    def num_variables(self):
        '''
        Returns:
            int: The number of symbols that vary, which is ``1 + num_dependents``.
        '''
        return 1 + self.num_dependents

    @property
    def rate_zero_dependents(self):
        '''
        The dependents whose equation says zero: the rows of :meth:`symbol_table` with
        ``is_rate_zero`` true.

        Such a dependent is constant along each solution.  Its value can differ from one
        solution to the next.  A parameter has no equation at all.  The two look alike in
        a printed system.  :attr:`~parameters` and :attr:`~symbol_kinds` tell them apart.

        A quantity that is constant along solutions need not be a single symbol.  In
        Michaelis-Menten written with the free enzyme :math:`e` as a variable, :math:`e + c`
        is one.  This lists only the symbols whose own rate is zero.

        Returns:
            tuple: The dependents whose rate is zero, in symbol order.

        >>> system = ODESystem.from_equations(['dx/dt = a*x - b*x*y',
        ...                                    'dy/dt = b*x*y - c*y',
        ...                                    'dw/dt = 0'])
        >>> system.rate_zero_dependents
        (w,)
        >>> system.parameters
        (a, b, c)

        `w` is not a parameter, and saying `dw/dt = 0` is how you state that:

        >>> system.derivative_dict[sympy.Symbol('w')]
        0
        '''
        return tuple(var for var in self.dependents
                     if self.derivative_dict[var] == 0)

    @property
    def scheme(self):
        '''
        Which reduction produced this system, or :const:`None` if it is not a reduction.

        :rtype: desr.ode_translation.ReductionScheme or None
        '''
        return self._scheme

    @property
    def num_scaling_symmetries(self):
        '''
        The number of scaling symmetries this system has: the rows of
        :meth:`maximal_scaling_matrix`.

        The same on every system, original or reduced.  A reduced system can have
        symmetries of its own.  The count a reduction removed is the number of rows of
        :attr:`reduction_scaling_matrix`.

        Returns:
            int

        Michaelis-Menten has two.  Its reduction has none:

        >>> from desr.ode_translation import ODETranslator
        >>> mm = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...                                'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> mm.num_scaling_symmetries
        2
        >>> ODETranslator(mm).translate().num_scaling_symmetries
        0

        Hubert & Labahn 6.6 has one.  Its general reduction keeps `t` and the auxiliary
        :math:`t z_1^2` as symbols, and each can be scaled alone:

        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> hl66.num_scaling_symmetries
        1
        >>> reduced = ODETranslator(hl66).translate()
        >>> reduced.num_scaling_symmetries
        2
        >>> reduced.reduction_scaling_matrix.rows
        1
        '''
        return self.maximal_scaling_matrix().rows

    @property
    def reduction_scaling_matrix(self):
        '''
        The scaling matrix the reduction used, or :const:`None` if this is not a reduction.

        Its columns are the **original** system's symbols, in that system's order.  Its
        rows are the scalings the reduction removed, so their number is the reduction's
        :math:`r`.  It is a copy of the translator's
        :attr:`~desr.ode_translation.ODETranslator.scaling_matrix` when it translated.

        **It may be only part of the original system's maximal scaling.**  A translator
        built with ``scaling_matrix=`` reduces by the scaling it is given.
        ``original_system.maximal_scaling_matrix()`` is then a different matrix.  A reduced
        symbol is scale-invariant, and has a dimension, relative to this one.

        :rtype: sympy.Matrix or None

        Michaelis-Menten reduced by its concentration scaling alone keeps `k_2`.  Under
        that scaling `k_2` is scale-invariant.  Under the original's maximal scaling it is
        not, since it has dimension 1/time:

        >>> from desr.ode_translation import ODETranslator
        >>> mm = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...                                'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> mm.symbols
        (e_0, k_1, k_2, k_m1, t, c, s)
        >>> mm.maximal_scaling_matrix()
        Matrix([
        [0, -1, -1, -1, 1, 0, 0],
        [1, -1,  0,  0, 0, 1, 1]])
        >>> reduced = ODETranslator(mm, scaling_matrix=mm.maximal_scaling_matrix()[1:, :]).translate()
        >>> reduced.reduction_scaling_matrix
        Matrix([[1, -1, 0, 0, 0, 1, 1]])
        >>> reduced.symbols
        (k_2, k_m1, kappa_1, t, nu_1, nu_2)
        '''
        return (None if self._reduction_scaling_matrix is None
                else self._reduction_scaling_matrix.copy())

    @property
    def auxiliary_names(self):
        '''
        The symbols that are auxiliaries: normalised directions, free to take any value.

        Empty for an original system, and for one reduced by the parameter scheme, which
        normalises its auxiliaries to 1 and discards them.

        Being an auxiliary is not a kind.  An auxiliary is a parameter or a dependent, as
        :attr:`symbol_kinds` says.  Being an auxiliary says the value may be chosen.  The
        kind says whether it varies.

        By default every auxiliary listed here is a dependent.  An auxiliary that is a
        monomial in the original parameters alone cannot vary.  A reduction normalises it
        to 1 and :attr:`normalisations` records it.  Prey-predator's general reduction keeps
        none of its three auxiliaries for that reason.  Hubert & Labahn 6.6's auxiliary
        :math:`t z_1^2` involves a dependent and is kept.  With
        ``normalise_parameters=False`` the parameter auxiliaries are kept too.

        Returns:
            tuple: The auxiliaries, in symbol order.
        '''
        return self._auxiliary_names

    def is_auxiliary(self, variable):
        '''
        Whether `variable` is an auxiliary of this system.

        Args:
            variable (str or sympy.Symbol): The symbol to ask about.

        :rtype: bool
        '''
        if isinstance(variable, str):
            variable = sympy.Symbol(variable)
        return variable in self._auxiliary_names

    @property
    def original_system(self):
        '''
        The system this one was reduced from, or :const:`None` if it is not a reduction.

        :attr:`named_symbols` writes each of this system's symbols as a monomial in *this*
        system's symbols, so the two belong together: without the referent the monomials
        name symbols belonging to nobody, and two different originals that happen to use
        the same letters cannot be told apart.

        It also tells a reduction this library produced from one assembled by hand, which
        a reader of :attr:`named_symbols` needs, since :const:`None` there could otherwise
        mean either.

        Its :meth:`maximal_scaling_matrix` need not be the scaling the reduction used:
        that is :attr:`reduction_scaling_matrix`.

        Returns:
            ODESystem or None
        '''
        return self._original_system

    def translator(self, **options):
        '''
        A translator for this system: ``ODETranslator(self, **options)``,
        and nothing else.

        Args:
            **options: As :class:`~desr.ode_translation.ODETranslator` takes them, such
                as ``naming_scheme`` or ``scaling_matrix``.

        Returns:
            desr.ode_translation.ODETranslator

        >>> system = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K)'])
        >>> system.translator().invariant_monomials()
        Matrix([[r*t, n/K]])
        '''
        from .ode_translation import ODETranslator
        return ODETranslator(self, **options)

    def reduce_scaling_symmetries(self, **options):
        '''
        This system with its scaling symmetries removed:
        ``self.translator().translate(**options)``, and nothing else.

        The short way, for when the defaults are what is wanted.  For anything that is
        set on the translator -- a naming scheme, a choice of invariants,
        :meth:`~desr.ode_translation.ODETranslator.isolate_clock` -- get the translator
        from :meth:`translator`, adjust it, and call its
        :meth:`~desr.ode_translation.ODETranslator.translate`.

        Args:
            **options: As :meth:`~desr.ode_translation.ODETranslator.translate` takes
                them: ``include_auxiliaries``, ``normalise_parameters``, ``rescale_clock``.

        Returns:
            ODESystem: the reduced system, which records what each of its symbols
            stands for in :attr:`named_symbols`.

        >>> system = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K)'])
        >>> reduced = system.reduce_scaling_symmetries()
        >>> reduced
        dtau/dtau = 1
        dnu_1/dtau = -nu_1**2 + nu_1
        >>> reduced.named_symbols
        {tau: r*t, nu_1: n/K}
        '''
        return self.translator().translate(**options)

    def numeric_translator(self):
        '''
        A :class:`~desr.numerics.NumericTranslator` for this reduction.

        The short way to say ``NumericTranslator(reduced)``, and the one that cannot be
        pointed at the wrong reduction: it is built from this system rather than from a
        translator that might since have been adjusted, or that might produce a different
        reduction than the one in hand if it were asked again.

        :mod:`desr.numerics` is imported here rather than at the top of this module,
        because it needs :mod:`numpy` and ``import desr`` must not.

        Returns:
            desr.numerics.NumericTranslator

        Raises:
            ValueError: if this system is not a reduction a translation produced, and so
                carries no record of what its symbols mean.
        '''
        from .numerics import NumericTranslator
        return NumericTranslator(self)

    @property
    def forward_monomials(self):
        '''
        What every column of the reduction's Hermite multiplier stands for, as a
        monomial in the **original** system's symbols, in column order: the :math:`r`
        auxiliaries first, then the invariants.

        Named for the direction it goes -- original to reduced -- and the same
        quantity as
        :meth:`~desr.ode_translation.ODETranslator.forward_monomials`, carried by the
        reduced system so that it does not need the translator that made it.
        :meth:`~desr.ode_translation.ODETranslator.reverse_monomials` is the other
        way.

        :const:`None` when this is not a reduction, for the reason
        :attr:`named_symbols` gives.

        This is :attr:`named_symbols` completed.  That one is keyed by the symbols the
        reduction *kept*, so a column normalised away, identified with the clock, or
        dropped has no entry in it -- and the change of variables comes out short of
        square, which is exactly the case a recovery needs.  Here every column is
        present whatever became of it, so the exponent vectors of these monomials are
        the multiplier itself, and a reduced system can carry numbers in either
        direction without the translator that made it.

        Under the dependent-variable scheme the monomials are written in the symbols
        other than the independent variable, because that is what its multiplier is
        indexed by; :attr:`scheme` says which case applies.

        Returns:
            tuple or None
        '''
        return self._forward_monomials

    @property
    def symbol_kinds(self):
        '''
        The kind of each symbol: ``'parameter'``, ``'independent'`` or ``'dependent'``.

        Every symbol of every system has exactly one kind.  It is read from what the
        system states about the symbol.  The independent variable is ``'independent'``.  A
        symbol with no equation is a ``'parameter'``.  A symbol with an equation is a
        ``'dependent'``.  That includes a symbol whose equation says 0.

        Being an auxiliary is not a kind.  An auxiliary of a reduction is a parameter or a
        dependent.  :attr:`auxiliary_names` says which symbols are auxiliaries.  A reduction
        decides each reduced symbol's kind from its monomial.  It writes the reduced system
        to match: a reduced parameter has no equation.

        Returns:
            dict: ``{symbol: kind}``, in this system's symbol order.

        >>> system = ODESystem.from_equations(['dx/dt = a*x - b*w', 'dw/dt = 0'])
        >>> system.symbol_kinds
        {a: 'parameter', b: 'parameter', t: 'independent', w: 'dependent', x: 'dependent'}

        Hubert & Labahn 6.6's general reduction keeps its auxiliary :math:`t z_1^2`, which
        varies, so it is a dependent:

        >>> from desr.ode_translation import ODETranslator
        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> reduced = ODETranslator(hl66).translate()
        >>> reduced.symbol_kinds
        {t: 'independent', xi_1: 'dependent', nu_1: 'dependent', nu_2: 'dependent'}
        >>> reduced.auxiliary_names
        (xi_1,)
        '''
        return {symbol: ('independent' if symbol == self.independent_variable
                         else 'parameter' if derivative is None else 'dependent')
                for symbol, derivative in zip(self.symbols, self.derivatives)}

    def symbol_table(self):
        '''
        One row per symbol, with a column for each thing known about it.

        Kind, role and being an auxiliary are separate properties.  Each is relative to
        something different.  A kind is relative to this system.  A role, scaled or
        scale-invariant, is relative to a scaling.  Being an auxiliary is relative to a
        reduction.  The table keeps one column for each, so no property hides another.
        See :doc:`/explanations/symbol_kinds`.

        Returns:
            list of dict: in symbol order, with keys

            ``symbol``
                the symbol.
            ``monomial``
                for a reduced system, the Laurent monomial in the original symbols that
                this symbol stands for.  :const:`None` on a system that is not a
                reduction, and for a symbol a substitution introduced.
            ``is_parameter``, ``is_independent``, ``is_dependent``
                its kind, as :attr:`symbol_kinds` gives it.  Exactly one is true.
            ``is_rate_zero``
                for a dependent, whether its equation says 0.  False for the independent
                variable, whose rate is 1.  :const:`None` for a parameter, which has no
                equation.
            ``is_scale_invariant``
                whether the scaling leaves it alone.  On a system that is not a
                reduction, the scaling is the system's :meth:`maximal_scaling_matrix`.  On a
                reduced system it is :attr:`reduction_scaling_matrix`, applied to the
                symbol's monomial.  :const:`None` where there is no monomial.
            ``is_auxiliary``
                whether it is one of the reduction's auxiliaries, as
                :attr:`auxiliary_names` gives them.  False on a system that is not a
                reduction.
            ``dimension``
                its dimension, relative to the same scaling as ``is_scale_invariant``.
                1 exactly when it is scale-invariant.  :const:`None` where there is no
                monomial.  It is in the names :meth:`set_dimension` declared where they
                reach, and in desr's structural names elsewhere.  A reduction by part of
                the original's scaling gives structural names throughout: a declared
                name may name a direction that part does not have.
            ``value``
                the value given for it with :meth:`update_parameter_values`, or
                :const:`None`.
            ``initial_value``
                for a dependent, its initial condition, or :const:`None`.
            ``initial_value_of``
                the dependents whose initial condition is this symbol, as a tuple.
                Empty when there are none.
            ``definition``
                for a defined parameter, the expression it is defined as, or
                :const:`None`.

        The table satisfies these rules: exactly one kind per row; an auxiliary is never
        scale-invariant; ``is_rate_zero`` is :const:`None` exactly for the parameters.

        Every row has the same keys in the same order.  ``pandas.DataFrame(table)`` takes
        it as it is, with one column per key.

        >>> from desr.ode_translation import ODETranslator
        >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> reduced = ODETranslator(hl66).translate()
        >>> for row in reduced.symbol_table():
        ...     print(row['symbol'], row['monomial'], row['is_dependent'],
        ...           row['is_scale_invariant'], row['is_auxiliary'], row['dimension'])
        t t False False False [z_1]**(-3)
        xi_1 t*z_1**2 True False True 1/[z_1]
        nu_1 t*z_1**3 True True False 1
        nu_2 z_1**2*z_2/t True True False 1
        '''
        kinds = self.symbol_kinds
        monomials, scaling, over = self._symbol_table_scaling()
        dimensions = None if over is None else over._dimensions_against(scaling)
        initial = self.initial_conditions
        starts = {}
        for variable, start in initial.items():
            if isinstance(start, sympy.Symbol):
                starts.setdefault(start, []).append(variable)
        values = self.parameter_values
        definitions = self.definitions
        auxiliaries = set(self.auxiliary_names)

        rows = []
        for symbol, derivative in zip(self.symbols, self.derivatives):
            kind = kinds[symbol]
            monomial = monomials.get(symbol)
            if monomial is None:
                scale_invariant = dimension = None
            else:
                powers = monomial.as_powers_dict()
                dimension = sympy.simplify(sympy.prod(
                    [dimensions[s] ** powers[s] for s in over.symbols if powers.get(s, 0)]))
                exponents = sympy.Matrix([powers.get(s, 0) for s in over.symbols])
                scale_invariant = (scaling * exponents).is_zero_matrix
            rows.append({
                'symbol': symbol,
                'monomial': None if self._named_symbols is None
                            else self._named_symbols.get(symbol),
                'is_parameter': kind == 'parameter',
                'is_independent': kind == 'independent',
                'is_dependent': kind == 'dependent',
                'is_rate_zero': (None if kind == 'parameter'
                                 else kind == 'dependent' and derivative == 0),
                'is_scale_invariant': scale_invariant,
                'is_auxiliary': symbol in auxiliaries,
                'dimension': dimension,
                'value': values.get(symbol),
                'initial_value': initial.get(symbol),
                'initial_value_of': tuple(starts.get(symbol, ())),
                'definition': definitions.get(symbol),
            })
        return rows

    def _symbol_table_scaling(self):
        '''
        What :meth:`symbol_table` measures roles and dimensions against.

        Returns ``(monomials, scaling, over)``: each symbol's monomial in the symbols of
        `over`, and the scaling matrix over those symbols.  A system that is not a
        reduction measures its own symbols against its maximal scaling.  A reduced system
        measures each symbol's recorded monomial against the scaling the reduction used.
        A reduced system with no such record has nothing to measure against: ``({}, None,
        None)``.
        '''
        if self._reduction_scaling_matrix is not None and self._original_system is not None:
            return (dict(self._named_symbols or {}), self._reduction_scaling_matrix,
                    self._original_system)
        if self.is_reduced:
            return {}, None, None
        return ({symbol: symbol for symbol in self.symbols}, self.maximal_scaling_matrix(),
                self)

    @property
    def scaled_symbols(self):
        '''
        The symbols the scaling moves, in symbol order.  :meth:`symbol_table` says which
        scaling: a system's own maximal one, or the one its reduction used.

        :rtype: tuple of sympy.Symbol
        '''
        return tuple(row['symbol'] for row in self.symbol_table()
                     if row['is_scale_invariant'] is False)

    @property
    def scale_invariant_symbols(self):
        '''
        The symbols the scaling leaves alone, in symbol order.  :meth:`symbol_table` says
        which scaling: a system's own maximal one, or the one its reduction used.

        :rtype: tuple of sympy.Symbol

        Michaelis-Menten reduced by its concentration scaling alone keeps `k_2`, `k_m1`
        and `t` as they were.  That scaling leaves them alone:

        >>> from desr.ode_translation import ODETranslator
        >>> mm = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...                                'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> mm.scale_invariant_symbols
        ()
        >>> concentration = mm.maximal_scaling_matrix()[1:, :]
        >>> reduced = ODETranslator(mm, scaling_matrix=concentration).translate()
        >>> reduced.scale_invariant_symbols
        (k_2, k_m1, kappa_1, t, nu_1, nu_2)
        '''
        return tuple(row['symbol'] for row in self.symbol_table()
                     if row['is_scale_invariant'] is True)

    @property
    def named_symbols(self):
        '''
        What each symbol of this reduced system stands for.

        A map from the system's own symbol to the Laurent monomial in the **original**
        system's symbols that it denotes -- ``{tau: k_2_3*t, xi_1: x, nu_1: e*k_0_1/k_2_3, ...}``.

        :const:`None` for a system that is not a reduction, and for one reduced by hand
        rather than by a translation.  **Not an empty dict**: the map only means anything
        relative to some other system, and an original system has none to be relative to,
        so there is nothing to report rather than nothing reported.  The two readings have
        to be told apart, because a reader that cannot distinguish "no record" from "an
        empty record" falls back to guessing the layout by counting, and a wrong guess
        there is silently wrong numbers.  :attr:`scheme` and
        :attr:`reduction_scaling_matrix` are :const:`None` for the same reason, while
        :attr:`auxiliary_names` and :attr:`normalisations` are empty for the opposite one:
        those ask something a non-reduction can truthfully answer with *none*.

        Recorded by the translation rather than asked of a translator afterwards.  A
        translator is a machine: :meth:`~desr.ode_translation.ODETranslator.multiplier_add_columns`
        and its siblings change which invariants it produces, so a translator asked after
        the fact answers about the reduction it would do *now*, not the one that made this
        system.  The result has to be able to speak for itself.

        With :attr:`normalisations` this is the entire change of variables.  Each
        monomial's exponent vector over the original symbols is the multiplier column that
        produced it, and the two together form a square unimodular matrix, so everything a
        reader or a recovery needs is here.

        Returns:
            dict or None: ``{reduced symbol: monomial in the original symbols}``.
        '''
        return None if self._named_symbols is None else dict(self._named_symbols)

    @property
    def normalisations(self):
        '''
        The value each original symbol takes in the units this reduction chose.

        The reduction adopts auxiliaries as units: for the enzyme-catalysed chain it
        takes :math:`1/k_{23}` as the unit of time and two monomials in the rate
        constants as units of concentration.  Each adopted quantity then measures 1, the
        way a metre measures one metre.  Working that through
        :attr:`~desr.ode_translation.ODETranslator.inv_herm_mult`, which writes every
        original symbol as a monomial in the reduced ones, leaves some original symbols
        as numbers, and those are what this records.

        So ``{k_2_3: 1}`` is a **consequence** of the units chosen, not a claim about
        :math:`k_{23}`.  Read as a claim it is not even false, since :math:`k_{23}` has
        dimension 1/time and a quantity of dimension 1/time cannot equal a pure number
        until a unit is named.

        **Substituting this into an invariant gives its value, not an equality.**  The
        enzyme chain's :math:`\\nu_1` is :math:`e k_{01}/k_{23}`, which is dimensionless.
        Substituting here turns it into :math:`e`, which is not -- what the result means
        is "the value of :math:`e` in the chosen units", and the dimensionless reading is
        only available in the first form.  This is why
        :attr:`named_symbols` records monomials in the caller's symbols and never
        substitutes.

        Empty when nothing was normalised: for an original system, for a general reduction
        asked not to normalise, and for one with no parameter auxiliary to spend.

        A parameter reduction normalises every auxiliary, so this is where its choice of
        units is recorded as well.  That it keeps none of the auxiliaries afterwards is a
        separate fact, and the reason :attr:`auxiliary_names` is empty there; the symbols
        recorded here are the *original* ones the choice pins, which exist either way.
        :meth:`~desr.ode_translation.ODETranslator.substitutions` is the fuller table,
        giving an image for every original symbol rather than only the pinned ones.

        Returns:
            dict: ``{original symbol: 1}``.
        '''
        return dict(self._normalisations)

    @property
    def derivatives(self):
        ''' Getter for an ordered tuple of expressions representing the derivatives of self.symbols.

        A parameter has no equation, and so is reported as :const:`None`.  That is not the
        same answer as ``0``, which is the equation of a conserved variable.

        Returns:
            tuple: Ordered tuple of sympy.Expression, or :const:`None` for a parameter.
        '''
        return self._derivatives

    @property
    def derivative_dict(self):
        '''
        Return a symbol: expr mapping, over the symbols that have an equation.

        Returns:
            dict: Keys are the independent and dependent variables, value is the derivative with respect to the independent variable.
        '''
        return dict(filter(lambda x: x[1] is not None, zip(self.symbols, self._derivatives)))

    def make_parameter(self, variable):
        '''
        Declare a symbol to be a parameter, discarding the equation it was given.

        Only a symbol that does not move can become a parameter: one that is already a
        parameter, in which case this does nothing, or one whose equation says zero.  An
        explicit :math:`dw/dt = 0` says :math:`w` is conserved, which is a statement about
        a dependent variable; this is how to say instead that it is fixed by the model.

        The symbol keeps its place in the ordering.  Only
        :meth:`~desr.ode_system.ODESystem.default_order_symbols` moves it to sit with the
        other parameters, because the ordering decides which parameters are normalised away.

        Args:
            variable (str, sympy.Symbol): The symbol to reclassify.

        Raises:
            ValueError: If the symbol is unknown to the system, is the independent
                variable, has an equation saying it moves, or has an initial condition.

        >>> system = ODESystem.from_equations(['dz/dt = a*z', 'dw/dt = 0'])
        >>> system.make_parameter('w')
        >>> system.parameters
        (a, w)
        >>> system.dependents
        (z,)

        >>> system.make_parameter('z')
        Traceback (most recent call last):
            ...
        ValueError: Cannot make a parameter of z, which moves: dz/dt = a*z.
        '''
        if isinstance(variable, str):
            variable = to_symbol(variable)

        if variable not in self.symbols:
            raise ValueError('Cannot make a parameter of {}, which is not a symbol of the '
                             'system.'.format(variable))

        if variable == self.independent_variable:
            raise ValueError('Cannot make a parameter of {}, the independent '
                             'variable.'.format(variable))

        index = self.symbols.index(variable)
        derivative = self._derivatives[index]

        if derivative is None:
            return

        if derivative != sympy.sympify(0):
            raise ValueError('Cannot make a parameter of {}, which moves: d{}/d{} = {}.'.format(
                variable, variable, self.independent_variable, derivative))

        initial_condition = self._initial_conditions.get(variable)
        if initial_condition is not None:
            raise ValueError('Cannot make a parameter of {}, which has an initial condition '
                             '{}(0) = {}.  Drop the initial condition first.'.format(
                                 variable, variable, initial_condition))

        derivatives = list(self._derivatives)
        derivatives[index] = None
        self._derivatives = tuple(derivatives)

    @property
    def initial_conditions(self):
        '''
        Return a dependent: initial-value mapping.

        Returns:
            dict: Keys are dependents, value is the expression for their initial condition.
        '''
        return self._initial_conditions.copy()

    @property
    def constraints(self):
        '''
        Returns the constraints imposed on the system.

        Returns:

        '''
        return self._constraints[:]

    @property
    def dimension_requirements(self):
        '''
        The same-dimension requirements, as :meth:`require_same_dimension` was given them.

        Returns:
            tuple: ``(lhs, rhs)`` pairs, each saying :math:`[lhs] = [rhs]`.
        '''
        return tuple(self._same_dimension_requirements)


    def simplify_derivatives(self):
        '''
        use sympy to collect the derivatives, in an effort to make them
        simpler to print to screen / into tex for a paper, etc

        Returns:
            None
        '''

        new_derivs = []

        for d in self._derivatives:
            if d is not None:
                for v in self.symbols:
                    d = sympy.collect(d,v)
            new_derivs.append(d)

        self._derivatives = tuple(new_derivs)


    def update_initial_conditions(self, initial_conditions):
        '''
        Update the internal record of initial conditions.

        Args:
            initial_conditions: Written whichever way reads best where it is written.  All
                of these say the same thing::

                    {'C': 0}                  {'C(0)': 0}
                    'C(0) = 0'                ['C(0) = 0']               {'C(0) = 0'}

                That is, a dict keyed by the variable or by ``variable(0)``; one equation
                as a string or :class:`sympy.Eq`; or any iterable of such equations.

        >>> _input = {'x': 'c_0*x*y', 'y': 'c_1*(1-x)*(1-y)*t'}
        >>> _input = {sympy.Symbol(k): sympy.sympify(v) for k, v in _input.items()}
        >>> system = ODESystem.from_dict(_input)
        >>> system.update_initial_conditions({'x': 'x_0'})
        >>> system.initial_conditions
        {x: x_0}

        >>> system
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*t*(1 - x)*(1 - y)
        x(0) = x_0
        parameters: c_0, c_1, x_0

        >>> system.update_initial_conditions({'c_0': 'k'})
        Traceback (most recent call last):
            ...
        ValueError: Cannot set initial condition k for c_0, which is not a dependent variable of the system.

        >>> system
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*t*(1 - x)*(1 - y)
        x(0) = x_0
        parameters: c_0, c_1, x_0

        >>> system.is_reduced
        False

        A **number** is a value, and in a system that has not been reduced a value still
        carries units: ``0`` there is a concentration, not the dimensionless ``0`` of a
        reduced system.  So the number is recorded as the value of a symbol, which is the
        thing that has the units, and the symbol's name is inferred from the variable's:

        >>> system.update_initial_conditions({'y': 0})
        >>> system
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*t*(1 - x)*(1 - y)
        x(0) = x_0
        y(0) = y_0
        parameters: c_0, c_1, x_0, y_0
        parameter values: y_0 = 0

        Which is what lets a zero initial condition be stated at all.  The symbolic side
        is untouched by the value -- ``y/y_0`` is a true statement about units whatever
        ``y_0`` turns out to be -- so the reduction stays entirely symbolic, and the one
        thing that cannot happen is for the reduction to *divide* by ``y_0``.  That is
        checked when a reduced system is built; see
        :meth:`desr.ode_translation.ODETranslator.symbols_that_must_not_be_zero`, forward.

        >>> system.parameter_values
        {y_0: 0}

        A reduced system is the other case: its symbols are dimensionless, so a number
        there has no units to carry and stays a number.  That is how ``nu_1(0) = 1`` comes
        out of a reduction.

        An expression that is neither is still refused:

        >>> system.update_initial_conditions({'x': 'c_0 + c_1'})
        Traceback (most recent call last):
            ...
        ValueError: an initial condition for a non-reduced system should just be a single symbol.  you have c_0, c_1
        '''
        for variable, init_cond in _as_initial_condition_pairs(initial_conditions):

            # convert through sympy
            if not isinstance(variable, sympy.Symbol):
                variable = sympy.Symbol(variable)

            if isinstance(init_cond, str):
                init_cond = sympify_expression(init_cond)
            elif not isinstance(init_cond, sympy.Basic):
                # A plain int or float.  Only strings were converted before, because only
                # symbols could be initial conditions.
                init_cond = sympy.sympify(init_cond)

            # We can only set initial conditions for dependent variables we already know about.
            if variable not in self.dependents:
                raise ValueError('Cannot set initial condition {} for {}, which is not a dependent variable of the system.'.format(init_cond,
                                                                                                              variable))



            # A number in a system that has not been reduced still has units -- a `0` for a
            # concentration is a concentration -- so it is recorded as the *value* of a
            # symbol, and the symbol is what carries the units into `_expressions`.  That
            # keeps the reduction entirely symbolic: `C/C_0` says the two have the same
            # units whatever C_0's value turns out to be.
            #
            # A reduced system is the other case and keeps the number.  Its symbols are
            # dimensionless, so there are no units to carry and no `1`s of different units
            # to confuse, which is how `nu_1(0) = 1` comes out of a reduction.
            value = None
            if init_cond.is_number and not self.is_reduced:
                init_cond, value = self._initial_condition_symbol(variable), init_cond

            ics_vars = expressions_to_variables([init_cond]) # convert.

            if not self.is_reduced:

                if len(ics_vars) != 1:
                    # Sorted, because a set's repr varies between runs and an error whose
                    # text moves cannot be matched on.
                    named = ', '.join(sorted(map(str, ics_vars))) or 'none'
                    raise ValueError(f'an initial condition for a non-reduced system should just be a single symbol.  you have {named}')

                if init_cond.is_constant():
                    raise ValueError(f"initial condition `{init_cond}` doesn't appear to be a symbol.  Non-reduced systems can only have symbols as initial conditions.")

            # Whatever symbols the initial condition names and the system does not yet
            # have become parameters -- the *symbols*, never the expression itself.
            #
            # The expression is the case worth spelling out.  A reduced system's initial
            # condition need not be a single symbol: once a column operation changes what
            # a dependent is measured in, `v(0)` comes out as a monomial in two reduced
            # parameters, such as `kappa_5/kappa_1`.  Adding that to the symbol list made it
            # a "parameter" that is not a symbol at all, and the next `subs` died in
            # `_variable_sanity_check` saying so.
            new_symbols = sorted(init_cond.free_symbols - set(self.symbols), key=str)
            if new_symbols:
                self._add_parameters(new_symbols)

            self._initial_conditions[variable] = init_cond

            # After `_add_parameters`, which is what makes the symbol a parameter that can
            # be given a value.
            if value is not None:
                self.update_parameter_values({init_cond: value})

    def _initial_condition_symbol(self, variable):
        '''
        The symbol that carries a dependent variable's initial value.

        Inferred from the variable's own name -- `C` gives `C_0` -- which is the convention
        the library already writes by hand everywhere, so a caller who passes a number gets
        the symbol they would have chosen.

        An existing parameter of that name is reused, since that is what it is for.  A name
        already taken by something else is refused rather than quietly repurposed; pass the
        symbol you mean instead of a number.

        Raises:
            ValueError: If the inferred name is taken by a variable, or is already another
                dependent variable's initial condition.
        '''
        symbol = to_symbol('{}_0'.format(variable))

        if symbol in self.variables:
            raise ValueError(
                'The initial value of {} would be called {}, but {} is already a variable '
                'of this system.  Pass the symbol you want it to be instead of a '
                'number.'.format(variable, symbol, symbol))

        taken_by = [other for other, init_cond in self._initial_conditions.items()
                    if init_cond == symbol and other != variable]
        if taken_by:
            raise ValueError(
                'The initial value of {} would be called {}, but {} is already the initial '
                'condition of {}.  Pass the symbol you want it to be instead of a '
                'number.'.format(variable, symbol, symbol,
                                 ', '.join(map(str, sorted(taken_by, key=str)))))

        return symbol


    @property
    def parameter_values(self):
        '''
        The numeric values of the parameters, for those that are known.

        Returns:
            dict: {sympy.Symbol: sympy.Expr} for each parameter whose value has been set.

        A parameter is fixed by the model, so its value is true everywhere, which is
        what makes it a fact the *system* can carry.  That is a different thing from
        :mod:`desr.numerics`' ``known_values``, which are values of the original symbols
        at one point on a solution and may name a dependent variable; see
        :meth:`update_parameter_values`.
        '''
        return self._parameter_values.copy()

    def value_of(self, expression):
        '''
        What an expression works out to, if the values say, and :const:`None` if they do not.

        The counterpart of reading the expression itself.  A reduced parameter is an
        invariant and an invariant is a monomial, so sometimes the monomial is what you
        want to see and sometimes the number is; this is the second of those, for anything
        written in the system's symbols.

        Args:
            expression: An expression in the system's symbols; a string is read as one.

        Returns:
            sympy.Expr, None: The value, or :const:`None` when the values do not determine
            one.  The test is whether a number comes out, not whether every symbol had a
            value: a known zero settles whatever it multiplies, so ``C_0 * C`` is zero
            when ``C_0`` is, though `C` never has a value at all.

        >>> eqns = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.update_parameter_values({'c_0': 2, 'c_1': 3})
        >>> system.value_of('c_0 * c_1')
        6
        >>> system.value_of('c_0 / c_1')
        2/3

        A variable has no value, so nothing containing one does:

        >>> system.value_of('c_0 * x') is None
        True
        '''
        if isinstance(expression, str):
            expression = sympify_expression(expression)

        value = expression.subs(self._parameter_values)
        return value if value.is_number else None

    @property
    def initial_condition_values(self):
        '''
        What each initial condition works out to, for those the values settle.

        `C(0)` is recorded as the symbol that carries its units -- `C_0` -- and after a
        reduction as whichever invariant that became.  Both are worth being able to read:
        the symbol says *what* the initial value is, and this says what it *is*.  So a
        system that was told ``C(0) = 0`` can be asked either way, before or after
        reducing.

        Returns:
            dict: {variable: value}, holding only the variables whose initial value is
            settled by :attr:`parameter_values`.

        >>> eqns = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.update_initial_conditions(['x(0) = 0', 'y(0) = y_0'])
        >>> system.initial_conditions
        {x: x_0, y: y_0}
        >>> system.initial_condition_values
        {x: 0}

        ``y_0`` has no value, so `y` is absent rather than present and meaningless.
        '''
        values = {}
        for variable, init_cond in self._initial_conditions.items():
            value = self.value_of(init_cond)
            if value is not None:
                values[variable] = value
        return values

    def update_parameter_values(self, parameter_values):
        '''
        Record numeric values for some of the parameters.

        Args:
            parameter_values (dict): {parameter: number}.  Keys may be strings.

        Raises:
            ValueError: If a key is not a parameter, or a value is not a number.
            ConflictingParameterValues: If the values contradict one of the system's
                constraints.

        >>> eqns = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.update_parameter_values({'c_0': 2})
        >>> system.parameter_values
        {c_0: 2}

        >>> system
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*(1 - x)*(1 - y)
        parameters: c_0, c_1
        parameter values: c_0 = 2

        A dependent variable has no single value to record, so it is refused and told
        where such a value does belong:

        >>> system.update_parameter_values({'x': 2})
        Traceback (most recent call last):
            ...
        ValueError: x is a dependent variable, so it has no one value to record; parameter_values holds the values of the parameters.  For its value at a point on a solution, pass known_values= to desr.numerics.NumericTranslator.reverse.

        A value is a number.  A relation among parameters is a constraint:

        >>> system.update_parameter_values({'c_1': 'c_0 + 1'})
        Traceback (most recent call last):
            ...
        ValueError: c_0 + 1 is not a number, so it cannot be the value of c_1.  A relation among parameters is a constraint; add it with add_constraint.

        Values are checked against the definitions and the constraints, in whichever order
        they arrive:

        >>> system.add_definition('c_2 := c_0 + c_1')
        >>> system.update_parameter_values({'c_1': 3, 'c_2': 5})
        >>> try:  # ConflictingParameterValues, which is a ValueError
        ...     system.update_parameter_values({'c_2': 6})
        ... except ValueError as caught:
        ...     print(caught)
        The definition c_2 := c_0 + c_1 reads 6 == 5 under the given values, which do not satisfy it.  Values involved: c_0 = 2, c_1 = 3, c_2 = 6.

        The check is the same one whichever of the two arrives second, so a constraint
        added after the values is refused as well.  It has to relate parameters that are
        already valued: one naming a new parameter can always be satisfied by choosing
        that parameter's value, so it says nothing yet.

        >>> try:
        ...     system.add_constraint('c_1', 'c_0')
        ... except ValueError as caught:
        ...     print(caught)
        The constraint c_1 == c_0 reads 3 == 2 under the given values, which do not satisfy it.  Values involved: c_0 = 2, c_1 = 3.
        '''
        new_values = {}
        for parameter, value in parameter_values.items():
            if not isinstance(parameter, sympy.Symbol):
                parameter = to_symbol(parameter)

            if isinstance(value, str):
                value = sympify_expression(value)
            else:
                value = sympy.sympify(value)

            if parameter in self.variables:
                # The independent variable and the dependents both move, so neither has a
                # value the system can hold.  Say where a point value does go, because
                # `known_values` is the next thing such a caller will reach for and the
                # names are close enough to be mixed up.
                role = ('the independent variable' if parameter == self.independent_variable
                        else 'a dependent variable')
                raise ValueError(
                    '{} is {}, so it has no one value to record; parameter_values holds '
                    'the values of the parameters.  For its value at a point on a solution, '
                    'pass known_values= to '
                    'desr.numerics.NumericTranslator.reverse.'.format(parameter, role))

            if parameter not in self.parameters:
                raise ValueError(
                    '{} is not a symbol of this system, so there is nothing to give a '
                    'value to.  Its symbols are {}.'.format(
                        parameter, ', '.join(map(str, self.symbols))))

            if not value.is_number:
                raise ValueError(
                    '{} is not a number, so it cannot be the value of {}.  A relation '
                    'among parameters is a constraint; add it with '
                    'add_constraint.'.format(value, parameter))

            new_values[parameter] = value

        # All or nothing: a dict half applied before a later key raised would leave the
        # system in a state the caller did not ask for and cannot see.
        candidate = {**self._parameter_values, **new_values}
        self._check_values_against_relations(candidate, self.constraints)
        self._check_values_against_relations(
            candidate, self._defined_parameter_relations(), kind='definition')
        self._parameter_values = candidate

    def _defined_parameter_relations(self):
        '''
        list: ``name == expression`` for each defined parameter.
        '''
        return [sympy.Eq(name, expression) for name, expression in self._definitions.items()
                if name in self._variables]

    def _check_values_against_relations(self, values, relations, kind='constraint'):
        '''
        Refuse parameter values that contradict a constraint, or a defined parameter's
        definition.

        Only a relation whose every symbol has a value can be checked; the rest say
        nothing yet and are left alone.  The values and the relations are passed in because
        each caller is checking a state the system is not in yet:
        :meth:`update_parameter_values` new values against the standing relations,
        :meth:`add_constraint` a new constraint against the standing values, and
        :meth:`_settle_definitions` changed definitions against the standing values.

        Args:
            values (dict): ``{parameter: number}``.
            relations (list of sympy.Eq): The constraints, or ``name == expression`` for
                each defined parameter.
            kind (str): ``'constraint'`` or ``'definition'``, which the error message names
                and writes with ``==`` or ``:=`` accordingly.

        Raises:
            ConflictingParameterValues: If a fully-valued relation does not hold.
        '''
        for eqn in relations:
            lhs, rhs = eqn.lhs.subs(values), eqn.rhs.subs(values)
            if lhs.free_symbols or rhs.free_symbols:
                continue

            difference = abs(sympy.N(lhs - rhs))
            scale = max(abs(sympy.N(lhs)), abs(sympy.N(rhs)), 1)
            if difference / scale <= CONSISTENCY_TOLERANCE:
                continue

            involved = sorted((symbol for symbol in expressions_to_variables([eqn.lhs, eqn.rhs])
                               if symbol in values), key=str)
            raise ConflictingParameterValues(
                'The {} {} {} {} reads {} == {} under the given values, which do '
                'not satisfy it.  Values involved: {}.'.format(
                    kind, eqn.lhs, ':=' if kind == 'definition' else '==', eqn.rhs, lhs, rhs,
                    ', '.join('{} = {}'.format(symbol, values[symbol])
                              for symbol in involved)))

    def require_same_dimension(self, lhs, rhs):
        '''
        Require two expressions to have the same dimension, :math:`[lhs] = [rhs]`.

        This is something only the modeller knows -- the equations do not say that a
        threshold is measured in the units of the concentration it is compared with -- and
        it narrows the scaling symmetries to those under which both sides scale alike.  It
        is a relation, as a constraint is, so requirements accumulate across calls and a
        symbol may appear in as many of them as it needs.

        Either side is an expression in the system's symbols and defined names, or a
        number: a number is dimensionless, so ``require_same_dimension('x', 1)`` makes `x`
        dimensionless.  A defined name stands for its definition.

        Args:
            lhs (str or sympy.Expr or number): One side.
            rhs (str or sympy.Expr or number): The other.

        Raises:
            ValueError: If a side names something the system does not have, or is 0,
                which has no dimension.

        >>> system = ODESystem.from_equations(['dx/dt = -k*x', 'dy/dt = -k*y'])
        >>> system.maximal_scaling_matrix().shape[0]
        3
        >>> system.require_same_dimension('x', 'y')
        >>> system.require_same_dimension('x', 1)
        >>> system.maximal_scaling_matrix().shape[0]
        1
        >>> system.dimension_requirements
        ((x, y), (x, 1))
        '''
        sides = (sympify_expression(lhs), sympify_expression(rhs))
        known = set(self._variables) | set(self._definitions)
        for side in sides:
            if sympy.simplify(side) == 0:
                raise ValueError(
                    'The same-dimension requirement [{}] = [{}] has 0 as a side, and 0 '
                    'has no dimension.'.format(*sides))
            unknown = sorted(expressions_to_variables([side]) - known, key=str)
            if unknown:
                raise ValueError(
                    'The same-dimension requirement [{}] = [{}] names {}, which {} not a '
                    'symbol of this system.'.format(
                        sides[0], sides[1], ', '.join(map(str, unknown)),
                        'is' if len(unknown) == 1 else 'are'))
        self._same_dimension_requirements.append(sides)

    def add_constraint(self, lhs, rhs=None):
        '''
        Add a constraint: a relation among parameters the system already has.

        A constraint narrows the model -- the parameters are not independent -- so it narrows
        the scaling symmetries to those that keep it true.  It introduces no name; to name an
        expression, write a definition with :meth:`add_definition`.  A relation involving a
        variable is a statement about trajectories, which a constraint cannot make.  A
        relation that holds whatever the parameters are says nothing, and is not kept.

        Args:
            lhs: The left hand side of the constraint, or -- with `rhs` left out -- the
                whole of it, written the way it is written on paper: a single string
                ``'c_0 = c_1**2'``, or a :class:`sympy.Eq`.
            rhs (sympy.Expr, optional): The right hand side of the constraint.

        >>> system = ODESystem.from_equations(['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)'])
        >>> system.add_constraint('c_0 = c_1**2')
        >>> system
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*(1 - x)*(1 - y)
        c_0 == c_1**2
        parameters: c_0, c_1

        A new name is a definition:

        >>> system.add_constraint('c_2 = c_0 + c_1')
        Traceback (most recent call last):
            ...
        ValueError: c_2 is not a symbol of this system, and a constraint relates symbols the system has.  To name an expression, define it: add_definition('c_2 := c_0 + c_1').

        >>> system.add_constraint('c_0 = c_1 + x')
        Traceback (most recent call last):
            ...
        ValueError: c_0 = c_1 + x involves the variable x, and a constraint relates parameters.

        >>> system.add_constraint('c_0', 0)
        Traceback (most recent call last):
            ...
        ValueError: Cannot express equality constraint with 0. (c_0 == 0)

        One string says the same thing as the two sides passed separately, and ``==`` reads
        the same as ``=``:

        >>> system.add_constraint('c_1 == c_0**3')
        >>> system.constraints[-1]
        Eq(c_1, c_0**3)

        >>> system.add_constraint('c_0 = c_1 = 2')
        Traceback (most recent call last):
            ...
        ValueError: 'c_0 = c_1 = 2' has 2 equals signs, so it is not one constraint.  Write one equation.
        '''
        if rhs is None:
            lhs, rhs = _as_equation_sides(lhs, 'constraint', 'add_constraint')

        if isinstance(lhs, str):
            lhs = sympify_expression(lhs)
        if isinstance(rhs, str):
            rhs = sympify_expression(rhs)
        if (lhs == 0) or (rhs == 0):
            raise ValueError(f'Cannot express equality constraint with 0. ({lhs} == {rhs})')

        mentioned = expressions_to_variables([lhs, rhs])
        variables_mentioned = sorted(mentioned & set(self.variables), key=str)
        if variables_mentioned:
            raise ValueError('{} = {} involves the variable{} {}, and a constraint relates '
                             'parameters.'.format(
                                 lhs, rhs, '' if len(variables_mentioned) == 1 else 's',
                                 ', '.join(map(str, variables_mentioned))))
        abbreviations_mentioned = sorted(mentioned & set(self.abbreviations), key=str)
        if abbreviations_mentioned:
            raise ValueError('{} = {} involves {}, an abbreviation for something that moves, '
                             'and a constraint relates parameters.'.format(
                                 lhs, rhs, ', '.join(map(str, abbreviations_mentioned))))
        unknown = sorted(mentioned - set(self.symbols), key=str)
        if unknown:
            raise ValueError("{} {} not {} of this system, and a constraint relates "
                             "symbols the system has.  To name an expression, define it: "
                             "add_definition('{} := {}').".format(
                                 ', '.join(map(str, unknown)),
                                 'is' if len(unknown) == 1 else 'are',
                                 'a symbol' if len(unknown) == 1 else 'symbols', lhs, rhs))

        # A relation that always holds says nothing about the model, and narrows no
        # symmetry, so it is not kept; one that never holds cannot be.
        constraint = sympy.Eq(lhs, rhs)
        if constraint == sympy.false:
            raise ValueError('{} = {} never holds, so it cannot be a constraint.'.format(
                lhs, rhs))
        if _holds_identically(constraint):
            return

        # A constraint and the parameter values must agree, and the check is the same one
        # whichever of them arrives second.
        self._check_values_against_relations(self._parameter_values, [constraint])
        self._constraints.append(constraint)

    @property
    def definitions(self):
        '''
        The system's definitions, ``{name: expression}``, in the order they were given.

        A definition names an expression.  Where the expression is in parameters alone, the
        name is a **defined parameter**: one of :attr:`parameters`, with a dimension, usable
        as any parameter is.  Where it involves a variable, directly or through another
        definition, the name is an **abbreviation**: the equations may be written with it,
        but it is neither a parameter nor a variable, and not one of :attr:`symbols`.  See
        :attr:`abbreviations`.

        Every computation sees the abbreviations written out, so the scaling symmetries are
        those of the equations with every definition expanded.

        Returns:
            dict: ``{name: expression}``, a copy.
        '''
        return dict(self._definitions)

    @property
    def abbreviations(self):
        '''
        The defined names that stand for something that moves, in the order defined.

        An abbreviation is notation: the equations may be written with it, and every
        computation writes it out.  It is not one of :attr:`symbols`.

        Returns:
            tuple of sympy.Symbol
        '''
        symbols = set(self._variables)
        return tuple(name for name in self._definitions if name not in symbols)

    def add_definition(self, name, expression=None):
        '''
        Name an expression: ``K_m := (k_m1 + k_2)/k_1``.

        A definition in parameters alone gives a parameter, which may be used as any
        parameter is -- a unit, part of an invariant.  One involving a variable gives an
        abbreviation, which the equations may be written with.  See :attr:`definitions`.

        The order in which a system is put together does not matter.  A name used in the
        equations before it is defined is a parameter until then, and defining it makes it
        whatever its definition says; one defined first and used afterwards is the same.
        What would contradict the definition is refused: a name with an equation of its own,
        and a name for something that moves that the system already treats as constant.

        Args:
            name: The name, or -- with `expression` left out -- the whole definition as one
                string, ``'K_m := (k_m1 + k_2)/k_1'``.
            expression (optional): What the name stands for.

        Raises:
            ValueError: For a definition that contradicts the system, refers to itself, is
                one of a cycle of definitions, or gives a defined name a different
                expression.

        >>> system = ODESystem.from_equations(['dx/dt = -k*w*x', 'dy/dt = k*w*x - y'])
        >>> system.parameters
        (k, w)
        >>> system.add_definition('w := x + y')
        >>> system.parameters, system.abbreviations
        ((k,), (w,))
        >>> system
        dt/dt = 1
        dx/dt = -k*w*x
        dy/dt = k*w*x - y
        w := x + y
        parameters: k

        >>> system.add_definition('K := 2*k')
        >>> system.parameters
        (k, K)

        >>> system.add_definition('y := 3*x')
        Traceback (most recent call last):
            ...
        ValueError: y has an equation of its own, so it cannot also be defined.
        '''
        if expression is None:
            name, expression = _as_definition_sides(name, 'add_definition')
        if isinstance(name, str):
            name = sympify_expression(name)
        expression = (sympify_expression(expression) if isinstance(expression, str)
                      else sympy.sympify(expression))

        if not isinstance(name, sympy.Symbol):
            raise ValueError('A definition names one symbol, and {} is not one.'.format(name))
        if name == self.independent_variable:
            raise ValueError('{} is the independent variable, so it cannot be '
                             'defined.'.format(name))
        if name in self.dependents:
            raise ValueError('{} has an equation of its own, so it cannot also be '
                             'defined.'.format(name))
        if name in expression.free_symbols:
            raise ValueError('{} := {} defines {} in terms of itself.'.format(
                name, expression, name))
        if name in self._definitions:
            if sympy.simplify(self._definitions[name] - expression) == 0:
                return
            raise ValueError('{} is already defined, as {}.'.format(
                name, self._definitions[name]))

        before = (self._variables, self._derivatives, dict(self._definitions))
        self._definitions[name] = expression
        try:
            self._settle_definitions()
        except ValueError:
            self._variables, self._derivatives, self._definitions = before
            raise

    def _definitions_written_out(self):
        '''
        Every definition with the others it mentions written out, so each is in symbols
        that are not defined.

        Without a cycle, substituting all of them at once, as many times as there are
        definitions, leaves none mentioned, and the result does not depend on any order.

        Returns:
            dict: ``{name: expression}``.

        Raises:
            ValueError: If the definitions refer to one another in a cycle.
        '''
        written_out = dict(self._definitions)
        for _ in range(len(written_out)):
            written_out = {name: expression.subs(written_out, simultaneous=True)
                           for name, expression in written_out.items()}
        cyclic = sorted((name for name, expression in written_out.items()
                         if expression.free_symbols & set(written_out)), key=str)
        if cyclic:
            raise ValueError('The definitions of {} refer to one another in a cycle, so '
                             'none of them has a value.'.format(', '.join(map(str, cyclic))))
        return written_out

    def _settle_definitions(self):
        '''
        Make the symbols agree with the definitions.

        Each defined name is a defined parameter or an abbreviation, according to whether
        its definition, written out, mentions something that moves.  An abbreviation is not
        a symbol, so a name the equations had made a parameter before it was defined stops
        being one; a defined parameter is a symbol, at the end of the parameter block; and
        a symbol that a definition mentions and the system did not have is a parameter.
        This is what makes the order of statements not matter.

        Raises:
            ValueError: For a cycle, or for an abbreviation the system treats as constant.
        '''
        written_out = self._definitions_written_out()
        variables = set(self.variables)
        abbreviations = {name for name, expression in written_out.items()
                         if expression.free_symbols & variables}

        # A name the equations made a parameter before it was defined stops being a symbol.
        for name in abbreviations:
            if name in self._variables:
                self._refuse_if_held_a_parameter(name)
                at = self._variables.index(name)
                self._variables = self._variables[:at] + self._variables[at + 1:]
                self._derivatives = self._derivatives[:at] + self._derivatives[at + 1:]

        defined_parameters = [name for name in self._definitions
                              if name not in abbreviations and name not in self._variables]
        self._add_parameters(defined_parameters)

        mentioned = set().union(*(expression.free_symbols
                                  for expression in self._definitions.values()))
        new_symbols = sorted(mentioned - set(self._variables) - set(self._definitions),
                             key=str)
        self._add_parameters(new_symbols)

        self._check_values_against_relations(
            self._parameter_values, self._defined_parameter_relations(), kind='definition')

    def _refuse_if_held_a_parameter(self, name):
        '''
        Refuse to make `name` an abbreviation when the system already says it is a parameter.

        Raises:
            ValueError: Naming each statement that says so.
        '''
        statements = []
        if name in self._parameter_values:
            statements.append('it has the value {}'.format(self._parameter_values[name]))
        if any(name in constraint.free_symbols for constraint in self._constraints):
            statements.append('a constraint relates it')
        if any(name in side.free_symbols
               for requirement in self._same_dimension_requirements for side in requirement):
            statements.append('a same-dimension requirement names it')
        if name in self._physical_dimensions:
            statements.append('it is declared to have a dimension')
        if any(name in value.free_symbols for value in self._initial_conditions.values()):
            statements.append('an initial condition is written with it')
        if name in self._auxiliary_names:
            statements.append('it is an auxiliary of a reduction')
        if statements:
            raise ValueError(
                '{} := {} involves a variable, so {} stands for something that moves; but '
                '{}, which says it is a parameter.'.format(
                    name, self._definitions[name], name, ', and '.join(statements)))

    def _add_parameters(self, new_vars):
        '''
        Record `new_vars` as parameters of the system, at the end of the parameter block.

        New parameters must land *before* the independent variable, not at the end of the
        symbol list.  The canonical order is parameters, independent variable, dependents,
        and a parameter sitting after the dependents breaks it: the parameter reduction
        scheme needs the independent variable at index `num_parameters`, so appending to the
        end silently costs the scheme.  It is easy to miss, because :meth:`__repr__` groups
        the symbols by classification and so prints a sane-looking `parameters:` line
        either way.

        The insertion point is the independent variable's index rather than
        `num_parameters`, so that a system the caller has deliberately put in a
        non-canonical order -- :meth:`reorder_symbols` allows any permutation -- is not
        silently rearranged around the new parameter.  For a canonical system the two
        agree.

        Args:
            new_vars (list of sympy.Symbol): The parameters to add.  May be empty.
        '''
        if not new_vars:
            return
        # Before anything changes: a symbol made with assumptions is a second symbol of
        # a name the system may already have.
        self._refuse_one_spelling_for_two_symbols(new_vars)
        at = self.independent_variable_index
        variables = list(self._variables)
        derivatives = list(self._derivatives)
        self._variables = tuple(variables[:at] + list(new_vars) + variables[at:])
        self._derivatives = tuple(derivatives[:at] + [None] * len(new_vars) + derivatives[at:])

    def _refuse_unknown_names(self, mapping):
        '''
        Refuse a substitution whose left-hand side mentions a name the system does not have.

        sympy's own substitution replaces what it finds and ignores the rest, so a
        misspelt name, or one a reduction no longer makes, would give the system back
        unchanged with no word said.  A left-hand side written in the system's own names
        that happens not to occur in its equations is a different case, and is not
        refused here.

        Raises:
            ValueError: naming the unknown names and the ones the system has.
        '''
        known = set(self.symbols) | set(self._definitions)
        for lhs, rhs in mapping.items():
            unknown = sorted(lhs.free_symbols - known, key=str)
            if not unknown:
                continue
            plural = len(unknown) > 1
            raise ValueError(
                'unable to make substitution {} -> {}.  {} {} not {} of this system, so '
                'there is nothing to substitute.  Its symbols are {}{}.'.format(
                    lhs, rhs, ', '.join(map(str, unknown)), 'are' if plural else 'is',
                    'symbols' if plural else 'a symbol',
                    ', '.join(map(str, self.symbols)),
                    ', and it defines {}'.format(', '.join(map(str, self._definitions)))
                    if self._definitions else ''))

    def subs(self, to_sub, *args):
        '''
        Make substitutions throughout the system, returning a new system.

        Named and shaped after :meth:`sympy.core.basic.Basic.subs`, which it extends from one
        expression to a whole system.  A substitution is complete: it is made in the
        equations as written, the definitions, the initial conditions, the constraints, the
        same-dimension requirements and the parameter values, and it carries the system's
        records along.  It only substitutes: the equations are written as they were, and
        :meth:`expanded` and :meth:`factored` rewrite them.  Like sympy's, it does not
        mutate; it returns a new system.

        The pairs are applied **simultaneously**, as one map: the order they are given in
        does not matter, and ``{x: y, y: x}`` swaps two names.

        What a substitution may do:

        - **Rename** any symbol, or defined name, to a name the system will not otherwise
          have, keeping its place in the symbol order and its equation, initial condition,
          value, kind and definition.  The independent variable can only be renamed.
        - **Name an expression**: ``{a_2 + a_12: b_22}`` writes the equations with `b_22`
          and records the definition ``b_22 := a_2 + a_12``, so the system remembers what
          `b_22` stands for and its symmetries are still those of the model.
        - **Rewrite parameters** as expressions in parameters, which may be new symbols;
          a new symbol is a parameter, placed at the end of the parameter block.  A
          parameter may also be replaced by another parameter of the system, which merges
          the two.
        - **Replace a parameter by 0**, which no rescaling changes: a known zero, or a
          special case of the model.

        What it refuses, each with the reason:

        - a dependent variable replaced by anything but a new name.  That is a change of
          dependent variable, and its equation would have to change by the chain rule,
          which a substitution into right-hand sides does not do;
        - an expression that brings a dependent variable or the independent variable into
          the place of a parameter, which would make a parameter equal to something that
          moves;
        - any number but 0.  A value such as ``a = 2`` holds only in one choice of units,
          so substituting it fixes that choice and loses the symmetry that would have
          rescaled it.  Record a value with :meth:`update_parameter_values` instead, which
          keeps the symbol;
        - a renaming onto a name the system keeps, and the independent variable in any
          substitution but a renaming of itself;
        - a defined name replaced by anything but a new name, which would contradict its
          definition;
        - a name the system does not have, as a symbol or a defined name, anywhere on a
          left-hand side.  There would be nothing to substitute, and a misspelt name
          would otherwise give the system back unchanged without a word.

        Args:
            to_sub: The substitutions, in any of the forms :meth:`sympy.core.basic.Basic.subs`
                takes -- a dict `{old: new}`, an iterable of `(old, new)` pairs, or the two
                arguments `old, new`.  A dict shows the old-new pairs in one object and is the
                form the examples use.

        Returns:
            ODESystem: System with substitutions carried out.

        Raises:
            ValueError: For a substitution of a kind listed above as refused.
            ConflictingParameterValues: If the substitution contradicts a known value.

        >>> eqns = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.subs({'c_0': 'k', 'x': 'X'})
        dt/dt = 1
        dX/dt = X*k*y
        dy/dt = c_1*(1 - X)*(1 - y)
        parameters: k, c_1

        >>> system.subs({'x': 'y', 'y': 'x'})
        dt/dt = 1
        dy/dt = c_0*x*y
        dx/dt = c_1*(1 - x)*(1 - y)
        parameters: c_0, c_1

        Naming an expression writes the equations with the name, and remembers what it
        stands for:

        >>> system.subs({'1 - x': 'z'})
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*z*(1 - y)
        z := 1 - x
        parameters: c_0, c_1

        >>> system.subs({'x': '1-z'})
        Traceback (most recent call last):
        ...
        ValueError: unable to make substitution x -> 1 - z.  It replaces the dependent variable x by an expression, which is a change of dependent variable: its equation would have to change by the chain rule, and substitution does not do that.  A dependent variable can only be renamed.

        >>> system.subs({'c_0': '2'})
        Traceback (most recent call last):
        ...
        ValueError: unable to make substitution c_0 -> 2.  A value holds only in one choice of units, so substituting it would fix that choice and lose the symmetry that rescales it.  Record it with update_parameter_values, which keeps the symbol.  Only 0, which no rescaling changes, can be substituted.

        A name the system does not have is refused rather than quietly matched to nothing:

        >>> system.subs({'c0': 'k'})
        Traceback (most recent call last):
        ...
        ValueError: unable to make substitution c0 -> k.  c0 is not a symbol of this system, so there is nothing to substitute.  Its symbols are c_0, c_1, t, x, y.

        The sympy call shapes work too, and mean the same thing:

        >>> system.subs('c_0', '0') == system.subs({'c_0': '0'})
        True
        >>> system.subs([('c_0', '0')]) == system.subs({'c_0': '0'})
        True
        '''
        pairs = [(sympify_expression(lhs), sympify_expression(rhs))
                 for lhs, rhs in _as_substitution_pairs(to_sub, args)]
        mapping = {}
        for lhs, rhs in pairs:
            if lhs in mapping and mapping[lhs] != rhs:
                raise ValueError('{} is given two replacements, {} and {}.  A substitution '
                                 'is one map.'.format(lhs, mapping[lhs], rhs))
            mapping[lhs] = rhs
        self._refuse_unknown_names(mapping)
        renames = self._checked_renames(mapping)

        def substituted(expression):
            return expression.subs(mapping, simultaneous=True)

        indep_var = renames.get(self.independent_variable, self.independent_variable)
        symbols = [renames.get(symbol, symbol) for symbol in self.symbols]

        # The independent variable's derivative is the number 1 and stays it.
        derivatives = [d if (d is None or symbol == self.independent_variable)
                       else substituted(d)
                       for symbol, d in zip(self.symbols, self._derivatives)]

        # Definitions follow their names and are substituted into like everything else;
        # a new name for an expression is a new definition, of the expression as the rest of
        # this substitution leaves it.
        names = set(self.symbols) | set(self._definitions)
        # A defined name the substitution replaces, by what its definition becomes, has
        # nothing left to define.
        definitions = {renames.get(name, name): substituted(expression)
                       for name, expression in self._definitions.items()
                       if name not in mapping or name in renames}
        symbol_replacements = {old: new for old, new in mapping.items()
                               if isinstance(old, sympy.Symbol)}
        for old, new in mapping.items():
            if _is_introduction(old, new, names):
                definitions[new] = old.subs(symbol_replacements, simultaneous=True)
        # A definition the substitution makes say `name := name` says nothing, as a
        # constraint made true does not: it goes, and the name is an ordinary symbol.
        definitions = {name: expression for name, expression in definitions.items()
                       if sympy.simplify(expression - name) != 0}
        # One it makes mention its own name has been turned round: `epsilon := c0/(c1 + 1)`
        # with c0 -> epsilon*(c1 + 1) makes epsilon the parameter c0 was written in.  It is
        # then a relation among the parameters, a constraint, and not a definition.
        constraints = []
        turned_round = [name for name, expression in definitions.items()
                        if name in expression.free_symbols]
        for name in turned_round:
            if name not in symbols:
                raise ValueError(
                    'The substitution writes {} in terms of itself, and {} stands for '
                    'something that moves, so the relation cannot be kept as a '
                    'constraint.'.format(name, name))
            relation = sympy.Eq(name, definitions.pop(name))
            if relation == sympy.false:
                raise ValueError('The substitution makes the definition of {} false.'.format(
                    name))
            if relation != sympy.true:
                constraints.append(relation)

        # An initial condition belongs to a dependent, which a substitution can only
        # rename, and its value is an expression like any other.
        initial_conditions = {renames.get(variable, variable): substituted(value)
                              for variable, value in self.initial_conditions.items()}

        # After any a turned-round definition became, above.
        for constraint in self.constraints:
            result = substituted(constraint)
            if result == sympy.false:
                raise ValueError('The substitution makes the constraint {} false.'.format(
                    constraint))
            if not _holds_identically(result):
                constraints.append(result)

        # A same-dimension requirement is a relation between two expressions, and is
        # substituted into as a constraint is.
        same_dimensions = []
        for requirement in self._same_dimension_requirements:
            sides = tuple(substituted(side) for side in requirement)
            if any(sympy.simplify(side) == 0 for side in sides):
                raise ValueError(
                    'The substitution makes a side of the same-dimension requirement '
                    '[{}] = [{}] zero, and 0 has no dimension.'.format(*requirement))
            same_dimensions.append(sides)

        parameter_values = self._substituted_parameter_values(mapping, renames)

        # New symbols are parameters, at the end of the parameter block: before the
        # independent variable, so the parameter scheme keeps its layout.  None, not 0,
        # since 0 would declare a conserved dependent.
        mentioned = set(expressions_to_variables(
            [d for d in derivatives if d is not None] + constraints
            + list(initial_conditions.values())
            + [side for requirement in same_dimensions for side in requirement]
            + list(definitions.values())))
        # A defined name is settled below: an abbreviation is not a symbol at all.
        introduced = sorted(mentioned - set(symbols) - set(definitions), key=str)
        at = symbols.index(indep_var)
        # What each slot held before the substitution, so a slot can be traced back.
        originals = list(self.symbols)
        originals = originals[:at] + [None] * len(introduced) + originals[at:]
        symbols = symbols[:at] + introduced + symbols[at:]
        derivatives = derivatives[:at] + [None] * len(introduced) + derivatives[at:]

        # A symbol is kept when it has an equation -- every dependent, renamed or not, and
        # the independent variable -- or when anything still mentions it: an expression,
        # a requirement, a value, a declared dimension.  An auxiliary is kept even when it
        # appears nowhere: under the general scheme it is often a monomial in the original
        # parameters, with no equation of its own, and it is part of the record of how this
        # system was reduced.  And a symbol nothing mentioned before is kept unless it is
        # replaced: the substitution did not take it out, so it is not the substitution's
        # to drop.  A reduced parameter that only `substitutions()` refers to is one.
        replaced = {symbol for symbol in mapping
                    if isinstance(symbol, sympy.Symbol) and symbol not in renames}
        referenced_before = (
            set(expressions_to_variables(
                [d for d in self._derivatives if d is not None] + list(self._constraints)
                + list(self._initial_conditions.values())
                + [side for requirement in self._same_dimension_requirements
                   for side in requirement]
                + list(self._definitions.values())))
            | set(self._initial_conditions) | set(self._parameter_values)
            | set(self._physical_dimensions) | set(self._auxiliary_names)
            | set(self._definitions))
        physical_dimensions = {renames.get(symbol, symbol): dimension
                               for symbol, dimension in self._physical_dimensions.items()
                               if symbol not in replaced}
        auxiliaries = [renames.get(aux, aux) for aux in self._auxiliary_names
                       if aux not in replaced]
        referenced = (mentioned | set(initial_conditions)
                      | set(parameter_values) | set(physical_dimensions) | set(auxiliaries)
                      | set(definitions))
        # A symbol the substitution rewrote away loses its slot when its name has gone to
        # another symbol: in {a: b, b: c + d}, `b` now names what `a` was.
        names_given_away = replaced & set(renames.values())
        is_kept = [original not in names_given_away
                   and (derivative is not None or symbol in referenced
                        or (original is not None and original not in replaced
                            and original not in referenced_before))
                   for symbol, derivative, original in zip(symbols, derivatives, originals)]
        new_symbols = [symbol for symbol, kept in zip(symbols, is_kept) if kept]
        new_derivatives = [derivative for derivative, kept in zip(derivatives, is_kept) if kept]
        present = set(new_symbols)
        # The checks above make this impossible; it is here so that no path can give two
        # symbols one name, each with its own equation.
        if len(present) != len(new_symbols):
            raise ValueError('The substitution would name more than one symbol {}.'.format(
                ', '.join(sorted({str(s) for s in new_symbols if new_symbols.count(s) > 1}))))

        def carried(record):
            '''A record keyed by this system's symbols, through the renames.  A symbol the
            substitution rewrote is no longer the quantity its entry described.'''
            return {renames.get(name, name): entry for name, entry in record.items()
                    if name not in replaced and renames.get(name, name) in present}

        # A substitution renames and rewrites; it does not change where the system came from,
        # so the stored provenance travels with it.
        subs_system = ODESystem._from_variables(new_symbols, new_derivatives,
                                initial_conditions=initial_conditions,
                                same_dimensions=same_dimensions,
                                parameter_values={symbol: value for symbol, value
                                                  in parameter_values.items()
                                                  if symbol in present},
                                indep_var=indep_var,
                                constraints=constraints,
                                is_reduced = self.is_reduced,
                                scheme=self._scheme,
                                reduction_scaling_matrix=self._reduction_scaling_matrix,
                                auxiliary_names=[aux for aux in auxiliaries if aux in present],
                                # Keyed by the *original* system's symbols, which a
                                # substitution on the reduced system does not mention, so
                                # it travels unchanged.
                                normalisations=self._normalisations,
                                # Keyed by *this* system's symbols: a rename renames a key.
                                # A symbol the substitution rewrote, or introduced, denotes
                                # no monomial of the original system, so it has no entry.
                                named_symbols=None if self._named_symbols is None
                                else carried(self._named_symbols),
                                original_system=self._original_system,
                                # In the *original* system's symbols, so a
                                # substitution on this one leaves them alone.
                                forward_monomials=self._forward_monomials,
                                physical_dimensions={symbol: dimension for symbol, dimension
                                                     in physical_dimensions.items()
                                                     if symbol in present},
                                definitions=definitions)

        # A defined name is a parameter or an abbreviation according to its definition,
        # which may have changed: settle each, as add_definition does.
        subs_system._settle_definitions()
        subs_system._variable_sanity_check()
        return subs_system

    def expanded(self):
        '''
        The system with its abbreviations written out and its equations expanded: what
        every computation sees.  This system is left as it is.

        Returns:
            ODESystem

        >>> system = ODESystem.from_equations(['dx/dt = -k*w*x', 'dy/dt = k*w*x - y'])
        >>> system.add_definition('w := x + y')
        >>> system.expanded()
        dt/dt = 1
        dx/dt = -k*x**2 - k*x*y
        dy/dt = k*x**2 + k*x*y - y
        w := x + y
        parameters: k
        '''
        written_out = self._abbreviations_written_out()
        system = self.copy()
        system._derivatives = tuple(
            None if rate is None else sympy.expand(rate.subs(written_out, simultaneous=True))
            for rate in system._derivatives)
        return system

    def factored(self):
        '''
        The system with each equation factorised, as written: abbreviations stay.  This
        system is left as it is.

        Returns:
            ODESystem

        >>> ODESystem.from_equations(['dx/dt = a*x*y - a*x', 'dy/dt = -y']).factored()
        dt/dt = 1
        dx/dt = a*x*(y - 1)
        dy/dt = -y
        parameters: a
        '''
        system = self.copy()
        system._derivatives = tuple(None if rate is None else sympy.factor(rate)
                                    for rate in system._derivatives)
        return system

    def _checked_renames(self, mapping):
        '''
        Check a substitution against what a substitution may do, and find its renames.

        See :meth:`subs` for the rules.  A **rename** gives a symbol of this system a name
        it will not otherwise have: the new name is not a symbol of the system, or is one
        the same substitution renames away (a swap).  A parameter replaced by another
        parameter the system keeps is a merge, not a rename.

        Args:
            mapping (dict): ``{old: new}``, sympified.

        Returns:
            dict: ``{old symbol: new symbol}`` for every rename.

        Raises:
            ValueError: For a substitution :meth:`subs` refuses.
        '''
        symbols = set(self.symbols)
        defined = set(self._definitions)
        names = symbols | defined
        dependents = set(self.dependents)
        clock = self.independent_variable
        variables = set(self.variables)

        def refuse(lhs, rhs, why):
            raise ValueError('unable to make substitution {} -> {}.  {}'.format(lhs, rhs, why))

        renames = {}
        for lhs, rhs in mapping.items():
            lhs_symbols = lhs.free_symbols
            rhs_symbols = rhs.free_symbols
            is_symbol_pair = isinstance(lhs, sympy.Symbol) and isinstance(rhs, sympy.Symbol)

            if _is_introduction(lhs, rhs, names):
                # A new name for an expression: a definition, recorded by `subs`.
                continue
            if lhs in defined and not is_symbol_pair:
                # Replacing a defined name agrees with its definition when it is replaced
                # by what the definition becomes under the same substitution:
                # c0 := c1 + 1 with {c0: sigma + 1, c1: sigma}.  Anything else contradicts it.
                becomes = self._definitions[lhs].subs(mapping, simultaneous=True)
                if sympy.simplify(rhs - becomes) != 0:
                    refuse(lhs, rhs, '{} is defined as {}, which this substitution makes {}, '
                           'so replacing it by {} would contradict its definition.  A '
                           'defined name can be renamed, or replaced by what its definition '
                           'becomes.'.format(lhs, self._definitions[lhs], becomes, rhs))
                continue

            if clock in lhs_symbols:
                if not (lhs == clock and is_symbol_pair):
                    refuse(lhs, rhs, 'The independent variable {} can only be renamed.'.format(clock))
            elif clock in rhs_symbols:
                refuse(lhs, rhs, 'It brings the independent variable {} into the place of {}, '
                       'which a substitution cannot do: a parameter does not vary, and a '
                       'dependent variable has its own equation.'.format(clock, lhs))
            elif lhs_symbols & dependents:
                if rhs.is_number:
                    refuse(lhs, rhs,
                           'A dependent variable cannot be given a value: it moves.  Its '
                           'starting value is set with update_initial_conditions.')
                if not is_symbol_pair:
                    refuse(lhs, rhs,
                           'It replaces the dependent variable {} by an expression, which is '
                           'a change of dependent variable: its equation would have to change '
                           'by the chain rule, and substitution does not do that.  A '
                           'dependent variable can only be renamed.'.format(
                               ', '.join(sorted(map(str, lhs_symbols & dependents)))))
            elif rhs_symbols & variables:
                # The independent variable was refused above, so these are dependents.
                refuse(lhs, rhs,
                       'It makes {} equal to an expression in the dependent variables {}, but '
                       '{} is a parameter and they move.'.format(
                           lhs, ', '.join(sorted(map(str, rhs_symbols & variables))), lhs))
            elif rhs.is_number and rhs != 0:
                refuse(lhs, rhs,
                       'A value holds only in one choice of units, so substituting it would '
                       'fix that choice and lose the symmetry that rescales it.  Record it '
                       'with update_parameter_values, which keeps the symbol.  Only 0, which '
                       'no rescaling changes, can be substituted.')

            if is_symbol_pair and lhs in names and lhs != rhs:
                renames[lhs] = rhs

        # A rename's new name must be one the system will not otherwise have: not one of
        # its names, or one this same substitution renames or rewrites away.  Renaming
        # onto a kept parameter merges two parameters, which a substitution may do; onto
        # any other kept name, or for a defined name, it would give the system two things
        # of one name.  A merge is not a rename, so it leaves `renames`.
        for old, new in list(renames.items()):
            if new in names and new not in mapping:
                if (old in dependents or old == clock or new in variables
                        or old in defined or new in defined):
                    refuse(old, new, '{} is already a name in this system, so the system '
                           'would have two things called {}.'.format(new, new))
                del renames[old]
        for new in set(renames.values()):
            sources = [old for old, target in renames.items() if target == new]
            if len(sources) > 1:
                if set(sources) & variables:
                    refuse(sources[0], new, 'More than one symbol would be called {}: '
                           '{}.'.format(new, ', '.join(sorted(map(str, sources)))))
                # Several parameters onto one new name is a merge of them all.
                for old in sources:
                    del renames[old]
        return renames

    def _substituted_parameter_values(self, mapping, renames):
        '''
        Carry the known parameter values through a substitution.

        A value belongs to a parameter, so a renamed parameter takes its value along.  Where
        a parameter is merged into another, or replaced by 0, the substitution says two
        things about one quantity, and they must agree: merging ``a`` into ``b`` when
        ``a = 2`` and ``b = 5`` is a contradiction, and so is ``c_0 -> 0`` when ``c_0 = 2``.

        A parameter replaced by an expression keeps no value: there is no symbol left to
        hold it.

        Args:
            mapping (dict): The substitution, ``{old: new}``.
            renames (dict): Its renames, from :meth:`_checked_renames`.

        Returns:
            dict: ``{symbol: value}`` in the substituted system's names.

        Raises:
            ConflictingParameterValues: If the substitution contradicts a known value.
        '''
        def agree(first, second):
            # The rule the relations' check uses: relative to the larger, or to 1.
            difference = abs(sympy.N(first - second))
            scale = max(abs(sympy.N(first)), abs(sympy.N(second)), 1)
            return difference / scale <= CONSISTENCY_TOLERANCE

        values = {}
        # Which of this system's parameters each value came from, for the error message.
        value_source = {}
        for parameter, value in self._parameter_values.items():
            if parameter in renames:
                target = renames[parameter]
            elif parameter in mapping:
                replacement = mapping[parameter]
                if replacement.is_number:
                    if not agree(value, replacement):
                        raise ConflictingParameterValues(
                            'Substituting {} -> {} contradicts its known value {} = {}.  '
                            'Change the value, or substitute the value it has.'.format(
                                parameter, replacement, parameter, value))
                    continue
                if not isinstance(replacement, sympy.Symbol):
                    continue
                target = replacement
            else:
                target = parameter
            if target in values and not agree(values[target], value):
                raise ConflictingParameterValues(
                    'The substitution makes {} and {} one parameter, {}, but their known '
                    'values differ: {} and {}.'.format(
                        value_source[target], parameter, target, values[target], value))
            values[target] = value
            value_source[target] = parameter
        return values

    @classmethod
    def from_equations(cls, equations, *, indep_var=None, initial_conditions=None,
                       parameters=None):
        '''
        Instantiate from multiple equations.

        The lines may be any of the statements a system is made of, in any order:
        equations ``dx/dt = expr``; definitions ``name := expr``; initial conditions
        ``x(0) = value``; values ``k = 2``; and constraints among parameters, ``a = b**2``.

        Args:
            equations (str, iter of str): The lines, optionally separated by :code:`\\n`.
            indep_var (sympy.Symbol or str, optional): The independent variable.  Left out,
                it is read from the equations: :code:`t` if any line is written in
                :code:`t` or there are no equations, and otherwise the one variable the
                lines ``d<name>/d<name> = ...`` are written in.
            initial_conditions (dict, optional): ``{dependent variable: its initial value}``.
            parameters (iter of str or sympy.Symbol, optional): Symbols to treat as parameters,
                discarding the zero equations they were given.

        Returns:
            ODESystem: System of equations.

        Raises:
            ValueError: If no line is written in :code:`t`, the lines are written in more
                than one variable, and `indep_var` does not say which it is.

        >>> eqns = ['dx/dt = c_0*x*y', 'dy/dt = c_1*(1-x)*(1-y)']
        >>> ODESystem.from_equations(eqns)
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*(1 - x)*(1 - y)
        parameters: c_0, c_1

        The equations say which variable is the independent one, and spaces may stand
        around every part of a derivative:

        >>> eqns = '\\n'.join(['dy/dx = c_0*x*y', 'd z / d x = c_1*(1-y)*z**2'])
        >>> ODESystem.from_equations(eqns)
        dx/dx = 1
        dy/dx = c_0*x*y
        dz/dx = c_1*z**2*(1 - y)
        parameters: c_0, c_1

        A line written in :code:`t` settles that it is :code:`t`, and then a line shaped
        like a derivative in another variable is a relation among parameters, as
        ``da/db = 3`` is here.  `indep_var` says which it is when the lines do not:

        >>> ODESystem.from_equations(['dx/dt = da*x - db*x', 'da/db = 3'])
        dt/dt = 1
        dx/dt = da*x - db*x
        da/db == 3
        parameters: da, db
        >>> ODESystem.from_equations(['dx/ds = da*x - db*x', 'da/db = 3'], indep_var='s')
        ds/ds = 1
        dx/ds = da*x - db*x
        da/db == 3
        parameters: da, db

        A variable written down with a zero equation is conserved, and stays a dependent
        variable; `parameters` is how to ask for it to be a parameter instead.

        >>> ODESystem.from_equations(['dz/dt = a*z', 'dw/dt = 0'])
        dt/dt = 1
        dw/dt = 0
        dz/dt = a*z
        parameters: a
        >>> ODESystem.from_equations(['dz/dt = a*z', 'dw/dt = 0'], parameters=['w'])
        dt/dt = 1
        dz/dt = a*z
        parameters: a, w

        Definitions, initial conditions, values and constraints may be among the lines:

        >>> ODESystem.from_equations(['dx/dt = -k*w*x', 'w := x + y', 'dy/dt = k*w*x - y',
        ...                           'x(0) = x_0', 'k = 2'])
        dt/dt = 1
        dx/dt = -k*w*x
        dy/dt = k*w*x - y
        x(0) = x_0
        w := x + y
        parameters: k, x_0
        parameter values: k = 2
        '''
        if isinstance(equations, str):
            equations = equations.strip().split('\n')
        lines = [line for line in equations if line.strip()]

        initial_condition_pattern = re.compile(r'^\s*\w+\s*\(\s*0\s*\)\s*=')
        definitions = [_as_definition_sides(line, 'from_equations')
                       for line in lines if ':=' in line]
        equality_lines = [line for line in lines if ':=' not in line]

        # Each line with its reading as a derivative, if it has the shape of one, and the
        # variables those are written in, in the order met.
        shaped = [(line, _DERIVATIVE_LINE.match(line)) for line in equality_lines]
        written_in = []
        for line, match in shaped:
            if match and match.group(2) not in written_in:
                written_in.append(match.group(2))

        said = indep_var is not None
        if said:
            if isinstance(indep_var, str):
                indep_var = to_symbol(indep_var)
        elif not written_in or 't' in written_in:
            # t is the default, and a line written in t settles that it is t.
            indep_var = to_symbol('t')
        elif len(written_in) == 1:
            indep_var = to_symbol(written_in[0])
        else:
            first = [next(line.strip() for line, match in shaped
                          if match and match.group(2) == name) for name in written_in]
            raise ValueError(
                'These equations are written in more than one independent variable, {} and '
                '{}: {}.  Say which it is with indep_var.'.format(
                    ', '.join(written_in[:-1]), written_in[-1], '; '.join(first)))
        clock = str(indep_var)

        derivative_lines = [line for line, match in shaped
                            if match and match.group(2) == clock]
        initial_condition_lines = [line for line, match in shaped
                                   if not match and initial_condition_pattern.match(line)]
        # Everything else is a relation.  That includes a line shaped like a derivative
        # in some other variable: `da/db = 3` relates the parameters da and db.  Spaces do
        # not change which symbols those are.
        relations = []
        for line, match in shaped:
            if (match and match.group(2) == clock) or (
                    not match and initial_condition_pattern.match(line)):
                continue
            lhs, rhs = _as_equation_sides(line, 'constraint or value', 'from_equations')
            if match:
                lhs = 'd{}/d{}'.format(match.group(1), match.group(2))
            relations.append((line, match, lhs, rhs))

        deriv_dict = _equations_by_symbol(
            [parse_de(line, indep_var=clock) for line in derivative_lines], indep_var)
        system = cls.from_dict(deriv_dict=deriv_dict, indep_var=indep_var, initial_conditions=initial_conditions, parameters=parameters)

        # The definitions first: a constraint, a value or an initial condition may be about
        # a defined parameter.
        for name, expression in definitions:
            system.add_definition(name, expression)
        if initial_condition_lines:
            system.update_initial_conditions(initial_condition_lines)

        sides = [(sympify_expression(lhs), sympify_expression(rhs))
                 for line, match, lhs, rhs in relations]
        # A line shaped like a derivative is asked about on its own first, so that a
        # refusal of it can say what it looks like and which variable the system is in.
        for (line, match, lhs, rhs), relation in zip(relations, sides):
            if match is None:
                continue
            try:
                system._classify_relations([relation], refusal=ValueError)
            except ValueError as refused:
                raise ValueError(
                    '{} is written as a derivative with respect to {}, and the independent '
                    'variable is {}, as {} says.  Read as a relation instead, it is '
                    'refused: {}'.format(
                        line.strip(), match.group(2), clock,
                        'indep_var' if said else 'a line written in t', refused)) from None
        constraints, values = system._classify_relations(sides, refusal=ValueError)
        for lhs, rhs in constraints:
            system.add_constraint(lhs, rhs)
        if values:
            system.update_parameter_values(values)

        system.default_order_symbols()

        system._variable_sanity_check()

        return system

    @classmethod
    def from_dict(cls, deriv_dict, *, indep_var=sympy.Symbol('t'), initial_conditions=None,
                  parameters=None):
        '''
        Instantiate from a dict of derivatives, ``{symbol: its derivative}``.

        Args:
            deriv_dict (dict): {symbol: derivative} mapping; keys and values may be sympy
                objects or strings.  A symbol absent from the mapping, but appearing in the
                expressions, is a parameter, and so is one given :const:`None`, as
                :attr:`derivatives` holds a parameter.
            indep_var (sympy.Symbol): Independent variable, that the derivatives are with respect to.
            initial_conditions (dict, optional): ``{dependent variable: its initial value}``.
            parameters (iter of str or sympy.Symbol, optional): Symbols to treat as parameters,
                discarding the zero equations they were given.


        Returns:
            ODESystem: System of ODEs.

        Raises:
            ValueError: If the independent variable is given a derivative other than 1,
                which includes naming one of the dependent variables as ``indep_var``.

        >>> _input = {'x': 'c_0*x*y', 'y': 'c_1*(1-x)*(1-y)'}
        >>> _input = {sympy.Symbol(k): sympy.sympify(v) for k, v in _input.items()}
        >>> ODESystem.from_dict(_input)
        dt/dt = 1
        dx/dt = c_0*x*y
        dy/dt = c_1*(1 - x)*(1 - y)
        parameters: c_0, c_1

        >>> _input = {'y':  'c_0*x*y', 'z': 'c_1*(1-y)*z**2'}
        >>> _input = {sympy.Symbol(k): sympy.sympify(v) for k, v in _input.items()}
        >>> ODESystem.from_dict(_input, indep_var=sympy.Symbol('x'))
        dx/dx = 1
        dy/dx = c_0*x*y
        dz/dx = c_1*z**2*(1 - y)
        parameters: c_0, c_1

        A symbol given :const:`None` is a parameter, which is how :attr:`derivatives`
        holds one, so one system's symbols and derivatives build another's equations,
        parameters and all, given its independent variable:

        >>> system = ODESystem.from_dict({'x': '-k*x', 'm': None}, indep_var='s')
        >>> system.parameters
        (k, m)
        >>> ODESystem.from_dict(dict(zip(system.symbols, system.derivatives)),
        ...                     indep_var=system.independent_variable) == system
        True

        Only the equations are rebuilt.  Definitions, initial conditions, constraints and
        values are given separately.
        '''
        # Names and expressions may be strings, read with the library's own convention, as
        # `from_equations` reads them.
        if isinstance(indep_var, str):
            indep_var = to_symbol(indep_var)
        deriv_dict = _equations_by_symbol(deriv_dict.items(), indep_var)

        # `None` is how a parameter is stored, and `derivatives` holds one so, so a dict may
        # say it the same way: the symbol is declared, with no equation.  That lets one
        # system's symbols and derivatives build another.
        declared = {symbol for symbol, rate in deriv_dict.items() if rate is None}
        if indep_var in declared:
            raise ValueError(
                '{0} is the independent variable, and was given None, which declares a '
                'parameter.  Its derivative is 1 and need not be stated.'.format(indep_var))
        deriv_dict = {symbol: rate for symbol, rate in deriv_dict.items() if rate is not None}

        # A system is first order and explicit: each rate is an expression in the symbols.
        for symbol, rate in deriv_dict.items():
            if rate.has(sympy.Derivative):
                raise ValueError(
                    'The rate d{}/d{} = {} contains a derivative.  A system is first '
                    'order and explicit: each rate is an expression in the symbols, with '
                    'no derivative in it.'.format(symbol, indep_var, rate))
            # A derivative written out in a rate is read as two symbols, `dy` and `dt`.
            # Where y is a dependent variable of this system and t its independent
            # variable, the two together are what the derivative of y looks like.
            named = {str(mentioned) for mentioned in rate.free_symbols}
            if 'd{}'.format(indep_var) in named:
                for dependent in deriv_dict:
                    if dependent != indep_var and 'd{}'.format(dependent) in named:
                        raise ValueError(
                            'The rate d{0}/d{1} = {2} has the symbols d{3} and d{1}, and '
                            '{3} is a dependent variable of this system and {1} its '
                            'independent variable, so it reads as the derivative of {3} '
                            'with respect to {1}.  A system is first order and explicit: a '
                            'rate cannot contain a derivative.  If d{3} and d{1} are '
                            'symbols of their own, give them other names.'.format(
                                symbol, indep_var, rate, dependent))

        # Make a tuple of all symbols.  A symbol that appears only in an initial
        # condition is added by `update_initial_conditions`, which the constructor calls
        # and which reads every way an initial condition may be written.
        variables = set(expressions_to_variables(deriv_dict.values())).union(
            set(deriv_dict.keys()), declared)
        variables = tuple(variables.union(set([indep_var])))

        # The independent variable's derivative is 1.  Stating that is allowed, as 1 or as
        # 1.0, which is the same value; any other rate for it contradicts it, and that is
        # also what naming a dependent variable as the independent variable amounts to.
        stated = deriv_dict.get(indep_var)
        if stated is not None and not (stated - 1).is_zero:
            raise ValueError(
                '{0} is the independent variable, and was given the equation d{0}/d{0} = {1}.  '
                'Its derivative is 1 and need not be stated.  If {0} is a dependent variable, '
                'the independent variable has to be another symbol.'.format(indep_var, stated))
        # A copy, so that the caller's dict does not gain an entry for the clock.
        deriv_dict = dict(deriv_dict)
        deriv_dict[indep_var] = sympy.sympify(1)

        system = cls._from_variables(variables,
                     tuple([deriv_dict.get(var) for var in variables]),
                     indep_var=indep_var,
                     initial_conditions=initial_conditions,
                     parameters=parameters)

        system.default_order_symbols()

        system._variable_sanity_check()

        return system

    def __repr__(self):
        # None means "no equation", so the None's are exactly the parameters; they are
        # named below instead of being given a line claiming they do not move.  That leaves
        # `d_/dt = 0` free to mean what it says -- a conserved dependent variable.
        lines = ['d{}/d{} = {}'.format(var, self.independent_variable, expr)
                 for var, expr in zip(self.symbols, self._derivatives) if expr is not None]
        for v in self.dependents:
            init_cond = self.initial_conditions.get(v)
            if init_cond is not None:
                lines.append('{}(0) = {}'.format(v, init_cond))
        for name, expression in self._definitions.items():
            lines.append('{} := {}'.format(name, expression))
        for eqn in self.constraints:
            lines.append('{} == {}'.format(eqn.lhs, eqn.rhs))
        if self.parameters:
            lines.append('parameters: {}'.format(', '.join(map(str, self.parameters))))
        # On its own line rather than annotating the one above, so that a system with no
        # values known prints exactly as it always did.
        if self._parameter_values:
            lines.append('parameter values: {}'.format(
                ', '.join('{} = {}'.format(parameter, self._parameter_values[parameter])
                          for parameter in self.parameters
                          if parameter in self._parameter_values)))
        return '\n'.join(lines)

    def to_tex(self, digits_as_subscripts=False):
        '''
        Args:
            digits_as_subscripts (bool): Typeset the digits that end the first part of a
                name as a subscript, so ``z1`` is :math:`z_1`.  Off by default: each name
                is written so that :meth:`from_tex` reads it back, and ``z1`` is written
                upright, ``\\mathrm{z1}``, so as not to look like ``z_1``.  The TeX this
                option writes reads back with ``from_tex(subscripts_as_digits=True)``.

        Returns:
            str: TeX representation.

        Parameters are left out.  :math:`dk_1/dt = 0` is not part of the mathematics of the
        system; it is how this library records that :math:`k_1` has no equation, and it was
        being deleted by hand from the generated tex anyway.  A conserved variable, which
        does have an equation, keeps its line.

        >>> eqns = ['dC/dt = -C*k_2 - C*k_m1 + E*S*k_1',
        ... 'dE/dt = C*k_2 + C*k_m1 - E*S*k_1',
        ... 'dP/dt = C*k_2',
        ... 'dS/dt = C*k_m1 - E*S*k_1']
        >>> system = ODESystem.from_equations('\\n'.join(eqns))
        >>> print(system.to_tex())
        \\frac{dt}{dt} &= 1 \\\\
        \\frac{dC}{dt} &= - C k_{2} - C k_{-1} + E S k_{1} \\\\
        \\frac{dE}{dt} &= C k_{2} + C k_{-1} - E S k_{1} \\\\
        \\frac{dP}{dt} &= C k_{2} \\\\
        \\frac{dS}{dt} &= C k_{-1} - E S k_{1}

        >>> system.update_initial_conditions({'C': 'C_0'})
        >>> print(system.to_tex())
        \\frac{dt}{dt} &= 1 \\\\
        \\frac{dC}{dt} &= - C k_{2} - C k_{-1} + E S k_{1} \\\\
        \\frac{dE}{dt} &= C k_{2} + C k_{-1} - E S k_{1} \\\\
        \\frac{dP}{dt} &= C k_{2} \\\\
        \\frac{dS}{dt} &= C k_{-1} - E S k_{1} \\\\
        C\\left(0\\right) &= C_{0}

        >>> system.add_definition('K_m', '(k_m1 + k_2) / k_1')
        >>> print(system.to_tex())
        \\frac{dt}{dt} &= 1 \\\\
        \\frac{dC}{dt} &= - C k_{2} - C k_{-1} + E S k_{1} \\\\
        \\frac{dE}{dt} &= C k_{2} + C k_{-1} - E S k_{1} \\\\
        \\frac{dP}{dt} &= C k_{2} \\\\
        \\frac{dS}{dt} &= C k_{-1} - E S k_{1} \\\\
        C\\left(0\\right) &= C_{0} \\\\
        K_{m} &:= \\frac{k_{2} + k_{-1}}{k_{1}}

        A system written ``z1``, ``z2``, typeset with subscripts and read back:

        >>> hl = ODESystem(equations=['dz1/dt = z1*(1+z1*z2)', 'dz2/dt = z2*(1/t - z1*z2)'])
        >>> print(hl.to_tex(digits_as_subscripts=True))
        \\frac{dt}{dt} &= 1 \\\\
        \\frac{dz_{1}}{dt} &= z_{1} \\left(z_{1} z_{2} + 1\\right) \\\\
        \\frac{dz_{2}}{dt} &= z_{2} \\left(- z_{1} z_{2} + \\frac{1}{t}\\right)
        >>> ODESystem.from_tex(hl.to_tex(digits_as_subscripts=True),
        ...                    subscripts_as_digits=True) == hl
        True
        '''
        def tex(expr):
            return expr_to_tex(expr, digits_as_subscripts=digits_as_subscripts)

        line_template = '\\frac{{d{}}}{{d{}}} &= {}'
        # `expr is not None` is the test for "this variable has an equation".  A parameter
        # is stored as None precisely because it has none, so skipping the None's drops the
        # parameters and keeps every real equation -- including a conserved variable's
        # `= 0`, which is an equation and must appear.  Testing `expr != 0` instead would
        # delete the conservation law along with the parameters.
        lines = [line_template.format(tex(var), tex(self.independent_variable), tex(expr))
                 for var, expr in zip(self.symbols, self._derivatives) if expr is not None]
        # Here, by contrast, None only means that `self.initial_conditions` has no entry
        # for this variable.
        for v in self.dependents:
            init_cond = self.initial_conditions.get(v)
            if init_cond is not None:
                lines.append('{}\\left(0\\right) &= {}'.format(tex(v), tex(init_cond)))
        for name, expression in self._definitions.items():
            lines.append('{} &:= {}'.format(tex(name), tex(expression)))
        for eqn in self.constraints:
            lines.append('{} &= {}'.format(tex(eqn.lhs), tex(eqn.rhs)))
        # A known value is a stated fact about the system, like a constraint, so it is
        # written down.  Leaving it out was the one thing `from_tex` could not recover from
        # `to_tex`, and losing it silently is worse than a line a reader can delete.
        for parameter in self.parameters:
            if parameter in self._parameter_values:
                lines.append('{} &= {}'.format(
                    tex(parameter), tex(self._parameter_values[parameter])))
        return ' \\\\\n'.join(lines)

    @classmethod
    def from_tex(cls, tex, *, parameters=None, primes='name', indep_var=None,
                 subscripts_as_digits=False):
        """
        Given the LaTeX of a system of differential equations, return a ODESystem of it.

        Every line of the tex is one of five things:

        - a **derivative**, which is an equation of the system;
        - a **definition**, written with ``:=`` or ``\\coloneqq``, which names an expression;
          see :attr:`definitions`;
        - a variable **at zero** -- `C(0) = C_0`, or `C(0) = 0` -- which is an initial
          condition;
        - a parameter given a **number** -- `k_1 = 2` -- which is its value;
        - a relation among parameters the system has, which is a constraint.

        A ``=`` line that mentions a variable, or a name the system does not have, is
        refused: naming an expression is a definition, and is written with ``:=``.  The
        lines may come in any order.

        Args:
            tex (str): LaTeX
            parameters (iter of str or sympy.Symbol, optional): Symbols to treat as
                parameters, discarding the zero equations they were given.
            primes (str): ``'name'`` (the default) or ``'derivative'``; see
                :func:`desr.tex_tools.tex_to_sympy_one_line`.
            indep_var (sympy.Symbol or str, optional): The independent variable, for tex
                that does not say.  The tex says it wherever a derivative is written
                ``\\frac{dx}{ds}``, and then this is not needed.  A prime read as a
                derivative does not say; it is in the variable the other lines or this
                argument give, and in :code:`t` otherwise.
            subscripts_as_digits (bool): Read a subscript of digits alone as part of the
                name, so ``z_{1}`` is ``z1``: the reading of ``to_tex(digits_as_subscripts=True)``.
                See :func:`desr.tex_tools.tex_to_sympy_one_line`.

        Returns:
            ODESystem: System of ODEs.

        Raises:
            TexParseError: For a ``=`` line that should be a definition, or a definition the
                system refuses; for derivatives written in more than one independent
                variable; and for an `indep_var` that is not the one the tex is written in.

        >>> eqns = [r'\\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\',
        ... r'\\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\',
        ... r'\\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\',
        ... r'\\frac{dP}{dt} &= k_2 C']
        >>> ODESystem.from_tex('\\n'.join(eqns))
        dt/dt = 1
        dC/dt = -C*k_2 - C*k_m1 + E*S*k_1
        dE/dt = C*k_2 + C*k_m1 - E*S*k_1
        dP/dt = C*k_2
        dS/dt = C*k_m1 - E*S*k_1
        parameters: k_1, k_2, k_m1

        Initial conditions are read from the tex too, in the form :meth:`to_tex` writes
        them, so a system survives the round trip:

        >>> eqns = eqns + ['\\\\\\\\ S\\\\left(0\\\\right) &= S_0 \\\\\\\\',
        ...                'C\\\\left(0\\\\right) &= 0']
        >>> system = ODESystem.from_tex('\\n'.join(eqns))
        >>> system
        dt/dt = 1
        dC/dt = -C*k_2 - C*k_m1 + E*S*k_1
        dE/dt = C*k_2 + C*k_m1 - E*S*k_1
        dP/dt = C*k_2
        dS/dt = C*k_m1 - E*S*k_1
        C(0) = C_0
        S(0) = S_0
        parameters: k_1, k_2, k_m1, S_0, C_0
        parameter values: C_0 = 0
        """
        derivatives = []
        # The variable each derivative line is written in, with the first line that is.
        written_in = {}

        # A list, not a dict keyed by the left-hand side: `K_m = 2` and `K_m = 3` are both
        # about K_m, and a dict would silently keep only the later one.
        relations = []
        definitions = []
        initial_conditions = {}

        # Line by line, as tex_to_sympy splits it, so that a definition is known by its
        # `:=` before the line is read as an equation.
        for line in re.split(r'\\\\|\n', tex):
            if not line.strip():
                continue
            is_definition = ':=' in line or '\\coloneqq' in line
            if is_definition:
                line = line.replace('\\coloneqq', '=').replace(':=', '=')
            eqn, names_clock = _read_tex_line(line, primes=primes,
                                              subscripts_as_digits=subscripts_as_digits)
            if not isinstance(eqn, sympy.Eq):
                raise TexParseError(
                    '{!r} is not an equation.  Each line of the tex is an equation, a '
                    'definition with :=, an initial condition or a value; a line that '
                    'continues the one before it is not read.'.format(line.strip()))
            if is_definition:
                definitions.append((eqn.lhs, eqn.rhs))
            elif isinstance(eqn.lhs, sympy.core.function.AppliedUndef):
                # `C(0) = ...`.  A symbol evaluated at zero is an initial condition, and
                # it cannot be applied until the system exists and knows which symbols
                # are dependent.
                initial_conditions[to_symbol(eqn.lhs.func.__name__)] = eqn.rhs

            elif not isinstance(eqn.lhs, sympy.Derivative):
                # Not a derivative, so it relates existing quantities.  Which kind of
                # relation it is cannot be known until every derivative line has been
                # read, because that is what says which symbols are dependent.
                relations.append((eqn.lhs, eqn.rhs))

            else:
                # add to the dict from which we will construct the system
                derivatives.append((eqn.lhs.args[0], eqn.rhs))

                # A dot, or a prime read as a derivative, does not name the variable it is
                # in; every other derivative does.
                if names_clock:
                    written_in.setdefault(eqn.lhs.variables[0], line.replace('&', '').strip())

        # Every derivative is written in the one independent variable.
        if len(written_in) > 1:
            names = [str(variable) for variable in written_in]
            raise TexParseError(
                'The derivatives are written in more than one independent variable, {} and '
                '{}: {}.  A system of ordinary differential equations has one.'.format(
                    ', '.join(names[:-1]), names[-1], ';  '.join(written_in.values())))
        if isinstance(indep_var, str):
            indep_var = to_symbol(indep_var)
        for variable, line in written_in.items():
            if indep_var is None:
                indep_var = variable
            elif indep_var != variable:
                raise TexParseError(
                    'indep_var says the independent variable is {}, and the tex is written '
                    'in {}: {}.'.format(indep_var, variable, line))
        if indep_var is None:
            indep_var = to_symbol('t')

        # make the system which we will eventually return.
        system = cls.from_dict(deriv_dict=_equations_by_symbol(derivatives, indep_var),
                               indep_var=indep_var, parameters=parameters)

        # The definitions first: a constraint or a value may be about a defined parameter.
        for name, expression in definitions:
            try:
                system.add_definition(name, expression)
            except ValueError as error:
                raise TexParseError(str(error)) from error

        # Then the initial conditions, which may introduce a parameter that a value is for:
        # `C(0) = C_0` and then `C_0 = 0`.
        if initial_conditions:
            system.update_initial_conditions(initial_conditions)

        constraints, values = system._classify_relations(relations)

        for lhs, rhs in constraints:
            system.add_constraint(lhs, rhs)

        # Last of all, because a value may be for a parameter an initial condition minted,
        # and because it is checked against the constraints already added.
        if values:
            system.update_parameter_values(values)

        # cuz i'd prefer to NOT be insane.
        system._variable_sanity_check()

        return system

    def _classify_relations(self, relations, refusal=TexParseError):
        '''
        Split the ``=`` lines that are neither equations nor initial conditions, of tex or
        of plain equations, into values and constraints.

        A symbol given a number is a **value** -- `k_1 = 2` means what a paper means by
        it -- and a relation among parameters the system has is a **constraint**.  Anything
        else on a ``=`` line is refused: a line mentioning a variable, or a name the system
        does not have, names an expression, which is a definition and is written ``:=``.

        Called on the system built from the derivative lines, with its definitions and
        initial conditions added.

        Args:
            relations (list): `(lhs, rhs)` for each ``=`` line, sympified, in the order
                written.  A list, because two lines may share a left-hand side.
            refusal (type): The exception to raise: :class:`TexParseError` for tex,
                ``ValueError`` for plain equations.

        Returns:
            tuple: (constraints, values).  `constraints` is a list of `(lhs, rhs)`;
            `values` is a dict keyed by the symbol.

        Raises:
            refusal: For a line that should be a definition, or a symbol given two
                different values.
        '''
        moving = set(self.variables) | set(self.abbreviations)
        known = set(self.symbols)

        constraints, values = [], {}
        for lhs, rhs in relations:
            mentioned = expressions_to_variables([lhs, rhs])
            if mentioned & moving:
                if lhs in self.dependents:
                    raise refusal(
                        '{} = {} gives {} a value, but it has an equation of its own; a '
                        'starting value is written {}(0) = ....'.format(lhs, rhs, lhs, lhs))
                raise refusal(
                    '{} = {} mentions something that moves, so it is not a constraint.  To '
                    'name an expression, write a definition with :=.'.format(lhs, rhs))
            unknown = sorted(mentioned - known, key=str)
            if unknown:
                raise refusal(
                    '{} = {} introduces {}, which the system does not have.  To name an '
                    'expression, write a definition with :=.'.format(
                        lhs, rhs, ', '.join(map(str, unknown))))

            # A symbol given a number is its **value**.  That is what a paper means by
            # `k_1 = 2`, and a constraint could not hold it anyway -- `add_constraint`
            # refuses a side that is zero, so `C_0 = 0` would have nowhere else to go.
            # Either way round, since a paper may write the number first.
            if isinstance(lhs, sympy.Symbol) and rhs.is_number:
                symbol, value = lhs, rhs
            elif isinstance(rhs, sympy.Symbol) and lhs.is_number:
                symbol, value = rhs, lhs
            else:
                constraints.append((lhs, rhs))
                continue

            if symbol in values and values[symbol] != value:
                raise refusal(
                    '{} is given two values, {} and {}.'.format(symbol, values[symbol],
                                                                value))
            values[symbol] = value

        return constraints, values

    def _expressions(self):
        """
        The expressions a scaling symmetry must leave invariant, with the abbreviations
        written out: one for each equation, initial condition, constraint, defined
        parameter and same-dimension requirement.  Each term of each gives a column of
        :meth:`exponent_matrix`.

        Returns:
            list of sympy.Expr
        """
        written_out = self._abbreviations_written_out()

        # first, the derivatives.  The independent variable is excluded by being the
        # independent variable, not by its derivative happening to equal 1: a dependent
        # variable moving at unit rate has a real equation, and `t * 1 / x` is a real
        # constraint on the scaling.
        exprs = [self._indep_var * expr.subs(written_out, simultaneous=True) / var
                 for var, expr in self.derivative_dict.items()
                 if var != self.independent_variable]

        # next, initial conditions
        exprs.extend([var / init_cond.subs(written_out, simultaneous=True)
                      for var, init_cond in self.initial_conditions.items()])

        # then, the constraints on the parameters
        exprs.extend([eq.lhs / eq.rhs for eq in self.constraints])

        # A defined parameter is a symbol, and its definition fixes how it scales.  The
        # definition is checked to scale consistently first (see
        # `_check_definitions_scale`), so this relation only gives the name its dimension.
        exprs.extend([name / expression for name, expression in self._definitions.items()
                      if name in self._variables])

        # finally, the things required to have the same dimension
        exprs.extend([(lhs / rhs).subs(written_out, simultaneous=True)
                      for lhs, rhs in self._same_dimension_requirements])

        return exprs

    def _variable_sanity_check(self):
        """
        Makes sure that all the symbols in the system are accounted for
        """

        exprs = self._expressions()

        expr_vars = expressions_to_variables(exprs)

        unlisted_vars = expr_vars - set(self.symbols)


        if unlisted_vars:
            raise RuntimeError(f"there are symbols in the expressions that are not in the list of symbols: {unlisted_vars}")

        # As written, the equations and definitions may also use the abbreviations.
        known = set(self.symbols) | set(self.abbreviations)
        written = [d for d in self._derivatives if d is not None] + list(
            self._definitions.values())
        unknown = expressions_to_variables(written) - known
        if unknown:
            raise RuntimeError('symbols used in the equations or definitions are neither '
                               'symbols of the system nor abbreviations: {}'.format(unknown))

        for v in self.symbols:
            found_vars = expressions_to_variables([v]) # convert.  numbers don't make it through.

            if not found_vars:
                raise RuntimeError(f"symbol `{v}` doesn't appear to be a symbol")

            if list(found_vars)[0] != sympy.sympify(v):
                raise RuntimeError(f'symbol `{v}` appears to not actually be a single symbol.  have {found_vars}')


    def exponent_matrix(self):
        '''
        Determine the 'exponent' or 'power' matrix of the system, denoted by :math:`K` in the literature,
        by gluing together the power matrices of each derivative, initial condition, constraint, and require-same-variable.

        In particular, it concatenates :math:`K_{\\left(\\frac{t}{x} \\cdot \\frac{dx}{dt}\\right)}` for each :math:`x` in :attr:`~dependents`,
        where :math:`t` is the independent variable.

        >>> eqns = '\\n'.join(['ds/dt = -k_1*e_0*s + (k_1*s + k_m1)*c',
        ... 'dc/dt = k_1*e_0*s - (k_1*s + k_m1 + k_2)*c'])
        >>> system = ODESystem.from_equations(eqns)
        >>> system.symbols
        (e_0, k_1, k_2, k_m1, t, c, s)
        >>> system.exponent_matrix()
        Matrix([
        [0, 0, 0,  1, 1, 0,  0],
        [1, 0, 0,  1, 1, 1,  0],
        [0, 1, 0,  0, 0, 0,  0],
        [0, 0, 1,  0, 0, 0,  1],
        [1, 1, 1,  1, 1, 1,  1],
        [0, 0, 0, -1, 0, 1,  1],
        [1, 0, 0,  1, 0, 0, -1]])

        While we get a different answer to the example in the paper, this is just due to choosing our reference exponent in a different way.

        Todo:
            * Change the code to agree with the paper.

        The initial-condition parameter is appended, so it lands after the dependent
        variables rather than among the parameters where it belongs; see
        :meth:`~desr.ode_system.ODESystem.default_order_symbols`.

        >>> system.update_initial_conditions({'s': 's_0'})
        >>> system.exponent_matrix()
        Matrix([
        [0, 0, 0,  1, 1, 0,  0,  0],
        [1, 0, 0,  1, 1, 1,  0,  0],
        [0, 1, 0,  0, 0, 0,  0,  0],
        [0, 0, 1,  0, 0, 0,  1,  0],
        [0, 0, 0,  0, 0, 0,  0, -1],
        [1, 1, 1,  1, 1, 1,  1,  0],
        [0, 0, 0, -1, 0, 1,  1,  0],
        [1, 0, 0,  1, 0, 0, -1,  1]])
        '''

        exprs = self._expressions()

        matrices = [rational_expr_to_exponent_matrix(expr, self.symbols) for expr in exprs]
        out = sympy.Matrix.hstack(*matrices)
        assert out.shape[0] == len(self.symbols)
        return out

    def dimensionless_expressions(self):
        '''
        Everything :meth:`exponent_matrix` takes its columns from, in column order.

        A scaling leaves the system alone exactly when it leaves every term of every
        one of these alone, so between them they are the whole of what the scaling
        matrix is computed from.  There are five sources and the equations are only
        the first: an initial condition, a constraint, a defined parameter's definition
        and a same-dimension requirement each add a quantity that has to be left alone too,
        and each adds columns.  Abbreviations are written out, as everywhere the scaling
        is computed.

        Each row is one statement of the system and the quantity it forces every scaling
        to leave alone.  An equation :math:`dx/dt = F` forces :math:`(t/x)\\,F`, expanded:
        :math:`dx/dt` scales the way :math:`x/t` does.  That is why :math:`t` appears in
        rows of :meth:`exponent_matrix` that the equations never mention.  An initial
        condition :math:`x(0) = x_0` forces :math:`x/x_0`.  A constraint or a definition
        :math:`a = b` forces :math:`a/b`.

        Returns:
            tuple of dict: in column-block order, with keys

            ``kind``
                the kind of statement: ``'equation'``, ``'initial condition'``,
                ``'constraint'``, ``'definition'`` or ``'same dimension'``.
            ``statement``
                the statement, as the system states it.  A :class:`sympy.Eq` for every
                kind but a same-dimension requirement, which is its ``(lhs, rhs)`` pair.
                An equation is ``Eq(Derivative(x, t), F)``.  An initial condition is
                ``Eq(x(0), x_0)``.
            ``scale_invariant``
                the quantity the statement forces every scaling to leave alone.

            Every row has the same keys in the same order.  ``pandas.DataFrame(rows)``
            takes them as they are.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> for row in system.dimensionless_expressions():
        ...     print(row['kind'], '|', row['statement'], '|', row['scale_invariant'])
        equation | Eq(Derivative(c, t), -c*k_1*s - c*k_2 - c*k_m1 + e_0*k_1*s) | -k_1*s*t - k_2*t - k_m1*t + e_0*k_1*s*t/c
        equation | Eq(Derivative(s, t), c*k_1*s + c*k_m1 - e_0*k_1*s) | c*k_1*t + c*k_m1*t/s - e_0*k_1*t

        Seven terms between them, and seven columns:

        >>> sum(len(sympy.Add.make_args(row['scale_invariant']))
        ...     for row in system.dimensionless_expressions())
        7
        >>> system.exponent_matrix().shape[1]
        7

        An initial condition adds a quantity, and a column with it:

        >>> system.update_initial_conditions({'s': 's_0'})
        >>> row = system.dimensionless_expressions()[-1]
        >>> row['kind'], row['statement'], row['scale_invariant']
        ('initial condition', Eq(s(0), s_0), s/s_0)
        >>> system.exponent_matrix().shape[1]
        8
        '''
        clock = self.independent_variable
        written_out = self._abbreviations_written_out()

        def write_out(expression):
            return expression.subs(written_out, simultaneous=True)

        rows = [{'kind': 'equation',
                 'statement': sympy.Eq(sympy.Derivative(symbol, clock), derivative,
                                       evaluate=False),
                 'scale_invariant': sympy.expand(clock * write_out(derivative) / symbol)}
                for symbol, derivative in self.derivative_dict.items()
                if derivative is not None and symbol != clock]

        rows.extend({'kind': 'initial condition',
                     'statement': sympy.Eq(sympy.Function(variable.name)(0),
                                           initial_condition, evaluate=False),
                     'scale_invariant': variable / write_out(initial_condition)}
                    for variable, initial_condition in self.initial_conditions.items())

        rows.extend({'kind': 'constraint', 'statement': constraint,
                     'scale_invariant': constraint.lhs / constraint.rhs}
                    for constraint in self.constraints)

        rows.extend({'kind': 'definition', 'statement': relation,
                     'scale_invariant': relation.lhs / relation.rhs}
                    for relation in self._defined_parameter_relations())

        rows.extend({'kind': 'same dimension', 'statement': (lhs, rhs),
                     'scale_invariant': write_out(lhs / rhs)}
                    for lhs, rhs in self._same_dimension_requirements)

        return tuple(rows)

    def exponent_matrix_hnf(self):
        '''
        The row Hermite normal form of :meth:`exponent_matrix`, and its multiplier.

        :math:`U K = H`.  The zero rows at the bottom of :math:`H` say which
        combinations of :math:`K`'s rows vanish, and :meth:`scaling_symmetry_rows` is
        the matching rows of :math:`U` -- the combinations themselves.

        Returns:
            tuple: ``(hermite_form, multiplier)``, as :func:`hnf_row` gives them.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> hermite_form, multiplier = system.exponent_matrix_hnf()
        >>> multiplier * system.exponent_matrix() == hermite_form
        True

        Its last two rows are zero, which is how many scalings the system has:

        >>> hermite_form[-2:, :].is_zero_matrix
        True
        '''
        return hnf_row(self.exponent_matrix())

    def scaling_symmetry_rows(self):
        '''
        The rows of :meth:`exponent_matrix_hnf`'s multiplier that annihilate the exponent
        matrix: a basis of the scalings, before it is made canonical.

        :meth:`maximal_scaling_matrix` is these rows put in row Hermite normal form,
        so that the answer does not depend on how the elimination ran.  They are not
        the same numbers, and the step between them is a real one.

        Returns:
            sympy.Matrix: one row per scaling action.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> system.scaling_symmetry_rows()
        Matrix([
        [1, 0, 1, 1, -1, 1, 1],
        [0, 1, 1, 1, -1, 0, 0]])

        Canonicalising them changes the numbers, and gives the scaling matrix:

        >>> system.maximal_scaling_matrix()
        Matrix([
        [0, -1, -1, -1, 1, 0, 0],
        [1, -1,  0,  0, 0, 1, 1]])

        Both annihilate the exponent matrix, which is what makes them scalings:

        >>> (system.scaling_symmetry_rows() * system.exponent_matrix()).is_zero_matrix
        True
        '''
        hermite_form, multiplier = self.exponent_matrix_hnf()
        zero_rows = sum(1 for row in hermite_form.tolist()
                        if all(entry == 0 for entry in row))
        return multiplier[multiplier.shape[0] - zero_rows:, :]

    def symbols_by_dimension(self, scaling_matrix=None):
        '''
        The symbols grouped by the dimension they share.

        Two symbols have the same dimension exactly when their columns of the scaling
        matrix agree, so these groups are the columns' equivalence classes.

        Args:
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.

        Returns:
            tuple: ``(dimension, symbols)`` pairs, a group's first symbol in the
            order of :attr:`symbols`.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> for dimension, symbols in system.symbols_by_dimension():
        ...     print(symbols, 'have dimension', dimension)
        (e_0, c, s) have dimension [e_0]
        (k_1,) have dimension 1/([e_0]*[t])
        (k_2, k_m1) have dimension 1/[t]
        (t,) have dimension [t]
        '''
        dimensions = self.dimensions_of(scaling_matrix)

        groups = []
        for symbol in self.symbols:
            dimension = dimensions[symbol]
            for index, (seen, symbols) in enumerate(groups):
                if seen == dimension:
                    groups[index] = (seen, symbols + [symbol])
                    break
            else:
                groups.append((dimension, [symbol]))
        return tuple((dimension, tuple(symbols)) for dimension, symbols in groups)

    def maximal_scaling_matrix(self):
        '''
        Determine the maximal scaling matrix leaving this system invariant.

        On a reduced system this is the reduced system's own scaling.  The scaling the
        reduction used is :attr:`reduction_scaling_matrix`, over the original symbols.

        Returns:
            sympy.Matrix: Maximal scaling matrix.


        >>> eqns = '\\n'.join(['ds/dt = -k_1*e_0*s + (k_1*s + k_m1)*c',
        ... 'dc/dt = k_1*e_0*s - (k_1*s + k_m1 + k_2)*c'])
        >>> system = ODESystem.from_equations(eqns)
        >>> system.maximal_scaling_matrix()
        Matrix([
        [0, -1, -1, -1, 1, 0, 0],
        [1, -1,  0,  0, 0, 1, 1]])
        '''
        self._check_definitions_scale()
        exprs = self._expressions()

        return maximal_scaling_matrix(exprs, variables=self.symbols)

    def _abbreviations_written_out(self):
        '''
        Each abbreviation as an expression in the system's symbols.

        An abbreviation may mention another abbreviation, which is written out in turn, and
        a defined parameter, which is a symbol and stays as it is.

        Returns:
            dict: ``{abbreviation: expression}``.
        '''
        written_out = {name: self._definitions[name] for name in self.abbreviations}
        for _ in range(len(written_out)):
            written_out = {name: expression.subs(written_out, simultaneous=True)
                           for name, expression in written_out.items()}
        return written_out

    def _check_definitions_scale(self):
        '''
        Check that every definition scales consistently under the system's symmetries.

        The symmetries are those of the system with every definition written out.  A
        definition then gives its name a dimension only if all its terms have one
        dimension; one whose terms differ -- ``w := z - y`` where nothing makes `z` and `y`
        scale alike -- has no single dimension, and is refused.

        Raises:
            ValueError: Naming the definition and two of its terms that scale differently.
        '''
        if not self._definitions:
            return
        written_out = self._definitions_written_out()

        def write_out(expression):
            return expression.subs(written_out, simultaneous=True)

        # The system in its undefined symbols alone, so that no definition takes part in
        # fixing the symmetries it is checked against.
        undefined_symbols = [symbol for symbol in self._variables
                             if symbol not in self._definitions]
        rates = [None if rate is None else write_out(rate)
                 for symbol, rate in zip(self._variables, self._derivatives)
                 if symbol not in self._definitions]
        constraints = []
        for constraint in self._constraints:
            written = write_out(constraint)
            if written == sympy.false:
                raise ValueError('The definitions make the constraint {} == {} false.'.format(
                    constraint.lhs, constraint.rhs))
            if written != sympy.true:
                constraints.append(written)
        undefined_system = ODESystem._from_variables(
            undefined_symbols, rates, indep_var=self.independent_variable,
            initial_conditions={variable: write_out(value)
                                for variable, value in self._initial_conditions.items()},
            constraints=constraints,
            same_dimensions=[(write_out(lhs), write_out(rhs))
                             for lhs, rhs in self._same_dimension_requirements])
        scaling_matrix = undefined_system.maximal_scaling_matrix()

        for name, expression in written_out.items():
            disagreeing = _terms_scaling_differently(expression, undefined_symbols,
                                                     scaling_matrix)
            if disagreeing:
                raise ValueError(
                    '{} := {} does not scale consistently: {} and {} scale differently '
                    'under the scaling symmetries of the system, so {} has no single '
                    'dimension.'.format(name, self._definitions[name], *disagreeing, name))

    def _for_reduction(self):
        '''
        The system a reduction works on: the abbreviations written out, and each defined
        parameter held by its definition, as a relation like a constraint.

        Returns:
            ODESystem: This system if it has no definitions; otherwise one without them.
        '''
        if not self._definitions:
            return self
        self._check_definitions_scale()
        written_out = self._abbreviations_written_out()

        def write_out(expression):
            return expression.subs(written_out, simultaneous=True)

        return ODESystem._from_variables(
            self._variables,
            [None if rate is None else write_out(rate) for rate in self._derivatives],
            indep_var=self.independent_variable,
            initial_conditions={variable: write_out(value)
                                for variable, value in self._initial_conditions.items()},
            constraints=list(self._constraints) + self._defined_parameter_relations(),
            same_dimensions=[(write_out(lhs), write_out(rhs))
                             for lhs, rhs in self._same_dimension_requirements],
            parameter_values=self._parameter_values,
            is_reduced=self.is_reduced,
            physical_dimensions=self._physical_dimensions,
            # A reduced system's records describe its symbols, which this keeps.
            scheme=self._scheme,
            reduction_scaling_matrix=self._reduction_scaling_matrix,
            auxiliary_names=self._auxiliary_names,
            normalisations=self._normalisations,
            named_symbols=self._named_symbols,
            original_system=self._original_system,
            forward_monomials=self._forward_monomials)

    def _dimension_names(self, scaling_matrix):
        '''
        One name per structural dimension, in row order, with the sign to read it by.

        ``[x]`` is read as *the dimension of* :math:`x`, and every symbol has one:
        :meth:`dimensions_of` gives it, and :meth:`dimension_of` gives it for any
        monomial in them.  So ``[c]`` means something whether or not it is one of the
        names chosen here -- on Michaelis-Menten it means ``[e_0]``, because `c` and
        `e_0` share a dimension.

        What this chooses is which :math:`r` of those values serve as the
        **generators** the others are written in.  A generator is taken to be the
        dimension of a symbol that lives in the direction **alone** and at weight
        :math:`\\pm 1`, so that the name a reader meets is the dimension of a quantity
        they can see in their own equations rather than an abstract label, and so
        that ``[t] = [t]`` holds of the symbol it was named for.  Where the weight is
        :math:`-1` the direction is generated by the *other* of :math:`\\pm e_i`,
        which is why a sign comes back with the name: both generate the same direction
        of the lattice, so choosing between them is presentation and changes no matrix.

        The independent variable is preferred when it qualifies, whichever sign it
        sits at, because a direction the clock lives in alone is a time and saying so
        beats naming it after whichever rate constant sorts first.

        A direction with no such symbol -- the row is primitive, but primitive does not
        mean it holds a :math:`\\pm 1`, and :math:`(2, 3)` holds neither -- falls back
        to ``[dimension_1]``, counting from one as the scaling factors do.  That label
        is the one name here that is *not* the dimension of anything: it names a
        dimension the system has and no symbol of the system measures.  It is also the
        only place the row order shows.

        Returns:
            list: ``(name, sign)`` per row.
        '''
        rows, columns = scaling_matrix.shape
        symbols = list(self.symbols)

        names = []
        for row in range(rows):
            chosen = None

            # The independent variable first, whichever way it sits.  A direction the
            # clock lives in alone is a time, and a reader wants that said in terms of
            # the clock rather than of whichever rate constant happens to sort first.
            # Taking it at -1 costs a negated row and nothing else.
            indep = self.independent_variable
            if indep in symbols:
                column = symbols.index(indep)
                if abs(scaling_matrix[row, column]) == 1 and not any(
                        scaling_matrix[other, column] != 0
                        for other in range(rows) if other != row):
                    chosen = (indep, scaling_matrix[row, column])

            # Otherwise weight +1, so a direction is named after a symbol that *has*
            # that dimension rather than its inverse.  Michaelis-Menten's second
            # direction holds `e_0`, `c` and `s` at +1, and any of them would do.
            for wanted in (() if chosen is not None else (1, -1)):
                for column in range(columns):
                    if scaling_matrix[row, column] != wanted:
                        continue
                    if any(scaling_matrix[other, column] != 0
                           for other in range(rows) if other != row):
                        continue
                    chosen = (symbols[column], wanted)
                    break
                if chosen is not None:
                    break
            if chosen is None:
                names.append((sympy.Symbol('[dimension_{}]'.format(row + 1)), 1))
            else:
                names.append((sympy.Symbol('[{}]'.format(chosen[0])), chosen[1]))
        return names

    def dimensions_of(self, scaling_matrix=None):
        '''
        The **structural** dimension of every symbol, as a monomial in dimension names.

        A symbol's column of the scaling matrix says how that symbol transforms under
        each scaling -- its weight.  Those weights are dimensions, written
        multiplicatively, so a rate constant comes back as a quotient of dimension names
        rather than as a list of integers.

        These dimensions are structural: they come from the equations, and there are
        :math:`r` of them.  Physical dimensions -- time, concentration -- are contained
        among them, since a dimensionally consistent system is invariant under its own
        changes of unit, but the containment is usually strict.  The cell cycle network
        has seven structural dimensions and two physical ones.  Declaring which are
        physical, with :meth:`set_dimension`, leaves this and everything downstream of it
        unchanged.

        Invariants have dimension 1.  A value is a number relative to a scale, so only at
        dimension 1 does the value not depend on the choice of scale.

        Args:
            scaling_matrix (sympy.Matrix, optional): The scaling to read dimensions from.
                Defaults to :meth:`maximal_scaling_matrix`.  Pass one when a reduction
                uses a scaling other than the maximal one, so the dimensions match it.

        Returns:
            dict: ``{symbol: dimension}``, each a Laurent monomial in dimension names.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> dimensions = system.dimensions_of()
        >>> dimensions[sympy.Symbol('t')]
        [t]
        >>> dimensions[sympy.Symbol('c')]
        [e_0]

        `c` and `e_0` share a dimension, which the equations say and nobody had to:

        >>> dimensions[sympy.Symbol('c')] == dimensions[sympy.Symbol('e_0')]
        True

        A rate constant is an inverse time, read off rather than asserted:

        >>> dimensions[sympy.Symbol('k_2')]
        1/[t]
        >>> dimensions[sympy.Symbol('k_1')]
        1/([e_0]*[t])
        '''
        if scaling_matrix is None:
            scaling_matrix = self.maximal_scaling_matrix()
        names = self._dimension_names(scaling_matrix)

        dimensions = {}
        for column, symbol in enumerate(self.symbols):
            monomial = sympy.Integer(1)
            for row, (name, sign) in enumerate(names):
                monomial *= name ** (sign * scaling_matrix[row, column])
            dimensions[symbol] = monomial
        return dimensions

    def dimension_of(self, monomial, scaling_matrix=None):
        '''
        The dimension of a monomial in this system's symbols -- the :math:`[x]` that
        :meth:`dimensions_of` gives for a single symbol, for any product of them.

        Weights add when symbols multiply, so dimensions multiply, and the dimension
        of a monomial is the product of its factors' dimensions raised to their
        powers.  An invariant comes back as 1, which is what being dimensionless is.

        Args:
            monomial (sympy.Expr): A product of the system's symbols and their
                inverses.
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.

        Returns:
            sympy.Expr: a Laurent monomial in the dimension names.

        Raises:
            ValueError: if `monomial` is not a monomial in this system's symbols.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> e_0, k_1, k_2, t, c = sympy.var('e_0 k_1 k_2 t c')
        >>> system.dimension_of(c)
        [e_0]
        >>> system.dimension_of(k_1 * e_0 * t)
        1

        That last is an invariant, and every invariant comes back the same way:

        >>> from desr.ode_translation import ODETranslator
        >>> translator = ODETranslator(system)
        >>> {system.dimension_of(invariant)
        ...  for invariant in translator.invariant_monomials()}
        {1}

        An auxiliary is where the dimensions went, so it is not 1:

        >>> system.dimension_of(1 / (e_0 * k_1))
        [t]
        '''
        given = sympify_expression(monomial)
        if sympy.simplify(given) == 0:
            raise ValueError('0 has no dimension.')
        # An abbreviation has the dimension of what it stands for, which is that of any one
        # of its terms: a definition whose terms scale differently is refused.
        representatives = {name: sympy.Add.make_args(sympy.expand(expression))[0]
                           for name, expression in self._abbreviations_written_out().items()}
        expression = given.subs(representatives, simultaneous=True)
        unknown = sorted(expression.free_symbols - set(self.symbols), key=str)
        if unknown:
            raise ValueError('{} names {}, which {} not a symbol of this system.'.format(
                given, ', '.join(map(str, unknown)), 'is' if len(unknown) == 1 else 'are'))
        powers = monomial_to_powers(expression, list(self.symbols))
        if powers is None:
            raise ValueError(
                '{} is not a monomial in this system\'s symbols.'.format(monomial))

        dimensions = self.dimensions_of(scaling_matrix)
        answer = sympy.Integer(1)
        for symbol, power in zip(self.symbols, powers):
            if power:
                answer *= dimensions[symbol] ** power
        return sympy.simplify(answer)

    def is_dimensionless(self, monomial, scaling_matrix=None):
        '''
        Whether a monomial in this system's symbols is dimensionless: whether its
        :meth:`dimension_of` is 1, so that every scaling of the system leaves it alone.

        Args:
            monomial (sympy.Expr or str): A product of the system's symbols and their
                inverses.
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.

        Returns:
            bool

        Raises:
            ValueError: if `monomial` is not a monomial in this system's symbols.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> system.is_dimensionless('k_1*e_0*t')
        True
        >>> system.is_dimensionless('c/s')
        True
        >>> system.is_dimensionless('k_2')
        False
        '''
        return self.dimension_of(monomial, scaling_matrix) == 1

    def dimension_matrix(self, scaling_matrix=None):
        '''
        The dimensions as a matrix: one row per dimension, one column per symbol.

        Column :math:`j` holds the exponents of :meth:`dimensions_of`'s answer for
        symbol :math:`j`, so reading a column down the names gives that symbol's
        dimension with no sign to remember.

        It is the scaling matrix with a row negated wherever that row's name sits at
        :math:`-1`.  Negating a row of a scaling matrix replaces :math:`\\lambda` by
        :math:`1/\\lambda` and leaves a scaling matrix, so this is the same content
        the other way up -- but only this way up do the columns read as dimensions.

        **Which way up a row ends is a choice, and not this method's.**  A direction is
        named after a symbol that lives in it alone at :math:`\\pm 1`, and several
        symbols may qualify: Michaelis-Menten's first direction holds `t` at
        :math:`+1` and both `k_2` and `k_m1` at :math:`-1`, so naming it after a rate
        constant would negate the row and write every dimension in `1/[k_2]`.
        :meth:`_dimension_names` settles it -- the independent variable if it is a
        candidate at all, then weight :math:`+1`, then symbol order -- and this method
        follows that choice exactly, because :meth:`dimensions_of` already has.  So
        the arbitrariness here is the one already in the names, and none of it is new.

        Args:
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.

        Returns:
            tuple: ``(names, matrix)``, the names in row order.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> names, matrix = system.dimension_matrix()
        >>> names
        [[t], [e_0]]
        >>> system.symbols
        (e_0, k_1, k_2, k_m1, t, c, s)
        >>> matrix
        Matrix([
        [0, -1, -1, -1, 1, 0, 0],
        [1, -1,  0,  0, 0, 1, 1]])

        The column of `k_1` is :math:`(-1, -1)`, which says :math:`1/([e_0][t])`:

        >>> system.dimensions_of()[sympy.Symbol('k_1')]
        1/([e_0]*[t])

        Here every name sits at :math:`+1` and the matrix is the scaling matrix
        unchanged, which is why reading a scaling matrix as dimensions usually
        appears to work:

        >>> matrix == system.maximal_scaling_matrix()
        True

        Hubert & Labahn 6.6 is an illustrative example.  The only symbol at weight
        :math:`\\pm 1` is :math:`z_1`, at :math:`-1`, so its row is negated:

        >>> hl = ODESystem.from_equations(
        ...     ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...      'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> hl.maximal_scaling_matrix()
        Matrix([[3, -1, 5]])
        >>> names, matrix = hl.dimension_matrix()
        >>> names
        [[z_1]]
        >>> matrix
        Matrix([[-3, 1, -5]])

        >>> hl.symbols
        (t, z_1, z_2)
        >>> hl.dimensions_of()[sympy.Symbol('t')]
        [z_1]**(-3)
        '''
        if scaling_matrix is None:
            scaling_matrix = self.maximal_scaling_matrix()
        names = self._dimension_names(scaling_matrix)

        rows = [[sign * scaling_matrix[row, column]
                 for column in range(scaling_matrix.shape[1])]
                for row, (_, sign) in enumerate(names)]
        return [name for name, _ in names], sympy.Matrix(rows)


    def set_dimension(self, symbol, dimension):
        """
        Declare the **physical** dimension of a symbol: time, concentration, length.

        A dimension, not a scale: molar rather than millimolar, metres rather than
        nanometres.  Choosing scales is what a reduction does, and :meth:`dimensions_of`
        gives the structural dimensions.

        Declaring a dimension changes nothing else -- not the scaling matrix, the
        multiplier, the structural dimensions, or the reduction.  It adds a reading, in
        which :meth:`~desr.ode_translation.ODETranslator.dimension_table` names the units a
        reduction coins and
        :meth:`~desr.ode_translation.ODETranslator.num_units_and_dimensions` says how many
        dimensions those units measure.

        Args:
            symbol (str or sympy.Symbol): One of this system's symbols.
            dimension: A dimension name, or a Laurent monomial in dimension names --
                ``'concentration'``, ``'1/time'``, ``'mass/length**3'``.

        Raises:
            ValueError: if `symbol` is not a symbol of this system, or `dimension` is not
                a monomial.  A sum is not a dimension.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> system.set_dimension('t', 'time')
        >>> system.set_dimension('e_0', 'concentration')
        >>> system.physical_dimensions[sympy.Symbol('t')]
        time

        Two declarations are enough here, and the rest follow:

        >>> physical = system.physical_dimensions_of()
        >>> physical[sympy.Symbol('k_1')]
        1/(concentration*time)
        >>> physical[sympy.Symbol('s')]
        concentration
        """
        symbol = to_symbol(symbol) if isinstance(symbol, str) else symbol
        if symbol not in self.symbols:
            raise ValueError(
                '{} is not a symbol of this system.  Expected one of: {}.'.format(
                    symbol, ', '.join(map(str, self.symbols))))

        dimension = sympify_expression(dimension)
        powers = dimension.as_powers_dict()
        if dimension.free_symbols and not all(
                power.is_integer and base.is_Symbol
                for base, power in powers.items()):
            raise ValueError(
                '{} is not a dimension.  A dimension is a product of dimension names '
                'with whole-number powers -- concentration, 1/time, mass/length**3 -- '
                'because dimensions multiply and nothing else.  A sum is not a '
                'dimension.'.format(dimension))

        self._physical_dimensions[symbol] = dimension

    def set_dimensions(self, mapping):
        """
        :meth:`set_dimension` for several at once, from ``{symbol: dimension}``.
        """
        for symbol, dimension in dict(mapping).items():
            self.set_dimension(symbol, dimension)

    @property
    def physical_dimensions(self):
        """
        The physical dimensions that were **declared**, by :meth:`set_dimension`.

        :meth:`physical_dimensions_of` is the derived answer for every symbol.

        Returns:
            dict: ``{symbol: dimension}``, empty when nothing has been declared.
        """
        return dict(self._physical_dimensions)

    def _physical_map(self, scaling_matrix):
        """
        The map taking a structural dimension to a physical one, as one row per
        physical dimension name.

        A physical change of unit is a scaling the equations admit, so the physical
        action is the structural one composed with a homomorphism, and on dimensions that
        is a linear map ``phi`` with ``phi(weight(s)) == declared(s)`` for everything
        declared.  Solved one physical name at a time: each is an independent row.

        The declared weights need not span every structural direction.  Where they do
        not, the solve leaves free parameters and this sets them to zero -- a choice,
        not a derivation, so :meth:`physical_dimensions_of` throws that half away and
        reports those symbols as having no dimension.  Every choice of the free
        parameters agrees on the span, and that half stands.

        Returns:
            dict: ``{dimension name: row vector over the structural directions}``.

        Raises:
            ValueError: if no such map exists.  That happens when the declarations give
                a dimension to some combination of symbols that the scaling leaves
                unchanged.  Invariants cannot carry a dimension, because a change of unit
                is one of the scalings they are invariant under.
        """
        declared = self._physical_dimensions
        if not declared:
            return {}

        names = sorted(
            {base for dimension in declared.values()
             for base in dimension.free_symbols}, key=str)
        weights = self._declared_weights(scaling_matrix)

        solved = {}
        for name in names:
            wanted = sympy.Matrix(
                [[dimension.as_powers_dict().get(name, 0)]
                 for dimension in declared.values()])
            try:
                row, free = weights.gauss_jordan_solve(wanted)
            except ValueError:
                raise ValueError(self._dimension_conflict(name))
            solved[name] = row.subs({parameter: 0 for parameter in free}).T
        return solved

    def _declared_weights(self, scaling_matrix):
        """
        The weight vector of each declared symbol, one per row.

        These rows span the directions the declarations speak for.  A symbol whose
        weight lies in that span has a physical dimension; a symbol whose weight points
        out of it has none, until a further declaration widens the span.

        Returns:
            sympy.Matrix: ``len(physical_dimensions)`` rows, one column per structural
            direction.
        """
        symbols = list(self.symbols)
        rows = scaling_matrix.shape[0]
        columns = [symbols.index(symbol) for symbol in self._physical_dimensions]
        return sympy.Matrix(
            [[scaling_matrix[row, column] for row in range(rows)]
             for column in columns])

    def _dimension_conflict(self, name):
        """Say which declarations cannot hold at once, and why."""
        declared = ', '.join('[{}] = {}'.format(symbol, dimension)
                             for symbol, dimension in
                             self._physical_dimensions.items())
        return (
            'These declarations cannot all hold: {}.  No assignment of {} is consistent '
            'with the scaling symmetries of this system, which means some combination of '
            'these symbols is left unchanged by every scaling the equations admit while '
            'being declared to carry a dimension.  Such a combination is dimensionless '
            'whatever the units, since a change of unit is one of those scalings.  Either '
            'a declaration is wrong, or the equations are not dimensionally '
            'consistent.'.format(declared, name))

    def physical_dimensions_of(self, scaling_matrix=None):
        """
        The dimension of every symbol, in the names declared where they reach, and in
        desr's own names where they do not.

        Every symbol has a dimension whether or not anyone named it:
        :meth:`dimensions_of` writes it in structural names such as ``[t]`` and
        ``[e_0]``.  A declaration names some of those directions.  This writes each
        symbol's dimension in a basis made of the declared symbols' dimensions and, to
        fill the rest, as many of the structural generators as it takes.  Where the
        declarations reach, only declared names appear; where they do not, a structural
        name stays, and says exactly how far the declarations went.  Nothing is reported
        as dimensionless that was not declared or derived so.

        With nothing declared this is :meth:`dimensions_of`.  Declaring changes no
        matrix: it renames.

        A few declarations determine many symbols, because the structural weights
        already fix the relations between them: Michaelis-Menten needs two of its seven.
        Symbols differing only along a direction a declaration merges come out with the
        same dimension, though their structural dimensions differ: the enzyme chain's
        `e`, `f` and `x` have three structural dimensions, and declaring all three to be
        concentration identifies those directions.

        Args:
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.

        Returns:
            dict: ``{symbol: dimension}``, one entry per symbol.

        Raises:
            ValueError: if the declarations are inconsistent; see :meth:`_physical_map`.

        Two declarations reach every direction Michaelis-Menten has, so every symbol
        follows:

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> system.set_dimensions({'t': 'time', 'e_0': 'concentration'})
        >>> sorted(system.physical_dimensions_of().values(), key=str)
        [1/(concentration*time), 1/time, 1/time, concentration, concentration, concentration, time]

        Declaring only time leaves the other direction in desr's name for it:

        >>> partial = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> partial.set_dimension('t', 'time')
        >>> partial.physical_dimensions_of()
        {e_0: [e_0], k_1: 1/([e_0]*time), k_2: 1/time, k_m1: 1/time, t: time, c: [e_0], s: [e_0]}
        """
        if scaling_matrix is None:
            scaling_matrix = self.maximal_scaling_matrix()
        rows, columns = scaling_matrix.shape
        symbols = list(self.symbols)

        # The basis, as (weight vector, its dimension).  The declared symbols first --
        # skipping any whose weight the earlier ones already span, which _physical_map has
        # checked is consistent -- then desr's own generators, named ones before the
        # fallback [dimension_i], until the basis spans every direction.
        basis = []

        def spans(weight):
            matrix = sympy.Matrix([vector for vector, _ in basis] + [weight])
            return matrix.rank() == len(basis) + 1

        if self._physical_dimensions:
            self._physical_map(scaling_matrix)
            for symbol, dimension in self._physical_dimensions.items():
                column = symbols.index(symbol)
                weight = [scaling_matrix[row, column] for row in range(rows)]
                if spans(weight):
                    basis.append((weight, dimension))
        generators = [(name, sign, row) for row, (name, sign)
                      in enumerate(self._dimension_names(scaling_matrix))]
        generators.sort(key=lambda each: str(each[0]).startswith('[dimension_'))
        for name, sign, row in generators:
            weight = [sign if index == row else 0 for index in range(rows)]
            if len(basis) < rows and spans(weight):
                basis.append((weight, name))
        assert len(basis) == rows, 'the generators did not span the directions'

        inverse = sympy.Matrix([vector for vector, _ in basis]).inv()
        dimensions = [dimension for _, dimension in basis]
        physical = {}
        for column, symbol in enumerate(symbols):
            weight = sympy.Matrix([[scaling_matrix[row, column] for row in range(rows)]])
            coefficients = weight * inverse
            monomial = sympy.Integer(1)
            for dimension, power in zip(dimensions, coefficients):
                monomial *= dimension ** power
            physical[symbol] = sympy.powsimp(sympy.simplify(monomial))
        return physical

    def _dimensions_against(self, scaling_matrix):
        '''
        Each symbol's dimension relative to `scaling_matrix`, which is a reduction's.

        In the names :meth:`set_dimension` declared when `scaling_matrix` is this system's
        whole scaling: the same row space as :meth:`maximal_scaling_matrix`.  In desr's
        structural names when it is only part of it.  A declared name names a direction of
        the whole scaling, which a part may not have: a declaration ``[t] = time`` cannot
        hold under a scaling that leaves `t` alone.

        :rtype: dict
        '''
        maximal = self.maximal_scaling_matrix()
        whole = (scaling_matrix.rank() == maximal.rank()
                 == maximal.col_join(scaling_matrix).rank())
        if whole:
            return self.physical_dimensions_of(scaling_matrix)
        return self.dimensions_of(scaling_matrix)

    def scaling_symmetries(self, scaling_matrix=None, factor='lambda'):
        """
        The scaling symmetries themselves, written out as substitutions.

        A row of the scaling matrix is a one-parameter group: multiply every symbol by
        the matching power of one factor and the equations are unchanged.  The row holds
        the powers; this puts the factor back, because a weight of :math:`-1` means
        *divided by* and reading that off a matrix is a step to make nobody take.

        The rows are in the same order as :meth:`dimensions_of`'s names, so the
        :math:`i`-th symmetry is the change of unit of the :math:`i`-th dimension.

        Args:
            scaling_matrix (sympy.Matrix, optional): As for :meth:`dimensions_of`.
            factor (str or sympy.Symbol): the name of the scaling factor, typeset as
                :math:`\\lambda` by default.  Where there is more than one scaling the name is
                subscripted, because the rows are independent one-parameter groups and
                one name across all of them would say they were a single group.

        Returns:
            list of dict: one per symmetry, in row order, mapping each symbol the
            symmetry moves to its image.  Symbols it fixes are left out.

        >>> system = ODESystem.from_equations(
        ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
        >>> for symmetry in system.scaling_symmetries():
        ...     print(',  '.join('{} -> {}'.format(symbol, image)
        ...                      for symbol, image in symmetry.items()))
        k_1 -> k_1/lambda_1,  k_2 -> k_2/lambda_1,  k_m1 -> k_m1/lambda_1,  t -> lambda_1*t
        e_0 -> e_0*lambda_2,  k_1 -> k_1/lambda_2,  c -> c*lambda_2,  s -> lambda_2*s

        A system with one scaling keeps the bare name:

        >>> hl = ODESystem.from_equations(
        ...     ['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
        ...      'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
        >>> hl.scaling_symmetries()[0][sympy.Symbol('z_1')]
        z_1/lambda

        The first is a change of the unit of time, the second of concentration, which is
        what :meth:`dimensions_of` names those directions after.
        """
        if scaling_matrix is None:
            scaling_matrix = self.maximal_scaling_matrix()
        rows = scaling_matrix.shape[0]
        name = str(factor)

        symmetries = []
        for row in range(rows):
            # One row is one group and gets the bare name; several are several
            # groups, and sharing a name between them would make them look like one.
            lamda = to_symbol(name if rows == 1 else '{}_{}'.format(name, row + 1))
            moved = {}
            for column, symbol in enumerate(self.symbols):
                power = scaling_matrix[row, column]
                if power:
                    moved[symbol] = lamda ** power * symbol
            symmetries.append(moved)
        return symmetries

    def reorder_symbols(self, symbols):
        '''
        Put the symbols in a new order, and the equations with them.

        The order within the parameters is the one that changes the answer.  It is the
        column order of the scaling matrix; the Hermite form and its multiplier are computed
        in that order, and the normalised auxiliaries are read from the multiplier, so a new
        order can change which parameters they are made of.  The parameters **first** in the
        order tend to be among them, but that is how the Hermite form comes out, not a rule:
        desr does not aim at any parameter, and one early in the order may be left while a
        later one is normalised.  :meth:`~desr.ode_translation.ODETranslator.substitutions`
        shows which were.

        Args:
            symbols (str, iter):
                Every symbol of the system, in the new order.

        >>> eqns = ['dz_1/dt = z_1*z_3', 'dz_2/dt = z_1*z_2 / (z_3 ** 2)']
        >>> system = ODESystem.from_equations('\\n'.join(eqns))
        >>> system.symbols
        (z_3, t, z_1, z_2)

        `z_3` is a parameter, so it comes first, has no equation, and its entry is
        :const:`None`.  The classification travels with the symbol through a reordering.

        >>> system.derivatives
        (None, 1, z_1*z_3, z_1*z_2/z_3**2)

        >>> system.reorder_symbols(['z_2', 'z_3', 't', 'z_1'])
        >>> system.symbols
        (z_2, z_3, t, z_1)
        >>> system.derivatives
        (z_1*z_2/z_3**2, None, 1, z_1*z_3)
        >>> system.parameters
        (z_3,)
        '''
        if isinstance(symbols, str):
            if ' ' in symbols:
                symbols = symbols.split(' ')
            else:
                symbols = tuple(symbols)

        symbols = [sympy.Symbol(v) if isinstance(v, str) else v for v in symbols]

        if set(symbols) != set(self.symbols):
            raise ValueError('Mismatching symbols:\n{} vs\n{}'.format(sorted(self.symbols, key=str), sorted(symbols, key=str)))

        var_to_index = {var: i for i, var in enumerate(self.symbols)}
        column_shuffle = [var_to_index[new_var] for new_var in symbols]

        self._variables = tuple( [self._variables[i] for i in column_shuffle])
        self._derivatives = tuple( [self._derivatives[i] for i in column_shuffle])

    def _describe_variable(self, variable):
        '''
        What kind of variable this is, as a phrase for an error message.
        '''
        if variable == self.independent_variable:
            return 'the independent variable'
        if variable in self.parameters:
            return 'a parameter'
        if variable in self.dependents:
            return 'a dependent variable'
        return 'not a symbol of this system'

    def _block_reorder(self, order, current, what):
        '''
        Work out the new order of one block of variables from a partial list.

        The named ones lead, in the order given; the rest follow in the order they are in
        now.  That is the useful default, because the reason to name a variable at all is to
        move it towards the front.

        Args:
            order (str, iter): The variables to bring to the front of the block.  May be
                partial, and may be empty.
            current (tuple): The block as it stands.
            what (str): What this block is, for error messages.

        Returns:
            list: The whole block, reordered.
        '''
        if isinstance(order, str):
            order = order.split(' ') if ' ' in order else (order,)

        named = [sympy.Symbol(v) if isinstance(v, str) else v for v in order]

        seen = set()
        for var in named:
            if var in seen:
                raise ValueError('{} is named twice in the {} order.'.format(var, what))
            seen.add(var)
            if var not in current:
                if var in self.symbols:
                    raise ValueError(
                        '{} is not one of the {}; it is {}.  Use reorder_symbols to move a '
                        'symbol between blocks, or make_parameter to change what it '
                        'is.'.format(var, what, self._describe_variable(var)))
                raise ValueError('{} is not a symbol of this system.  The {} are {}.'.format(
                    var, what, ', '.join(map(str, current))))

        return named + [var for var in current if var not in seen]

    def reorder_parameters(self, order):
        '''
        Reorder the parameters, leaving everything else where it is.

        The order within the parameters is the one that changes the answer, and this is the
        way to set it without having to write out the independent variable and the
        dependents as well.  See :meth:`reorder_symbols` for what the order does.

        The list may be partial.  The parameters named come first, in the order given, and
        the rest follow in the order they are already in, so naming one parameter is enough
        to move it to the front.

        Args:
            order (str, iter): The parameters to bring to the front.

        The layout is left canonical: parameters, independent variable, dependents.  A
        system deliberately put in some other order by :meth:`reorder_symbols` is
        canonicalised by this call, which is the point of it -- say what is meaningful, and
        let the library place the blocks.

        >>> eqns = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...         'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.parameters
        (e_0, k_1, k_2, k_m1)

        Name one, and it moves to the front; the others keep their order.

        >>> system.reorder_parameters('k_2')
        >>> system.symbols
        (k_2, e_0, k_1, k_m1, t, c, s)

        Name several, and they lead in the order given.

        >>> system.reorder_parameters(['k_m1', 'e_0'])
        >>> system.parameters
        (k_m1, e_0, k_2, k_1)

        A dependent variable is refused, and the message says what to use instead:

        >>> system.reorder_parameters('s')
        Traceback (most recent call last):
            ...
        ValueError: s is not one of the parameters; it is a dependent variable.  Use reorder_symbols to move a symbol between blocks, or make_parameter to change what it is.
        '''
        parameters = self._block_reorder(order, self.parameters, 'parameters')
        self.reorder_symbols(parameters + [self.independent_variable]
                               + list(self.dependents))

    def reorder_dependents(self, order):
        '''
        Reorder the dependent variables, leaving everything else where it is.

        This sets which dependent gets which name in the reduced system -- the `nu`
        numbering, or whatever :data:`~desr.ode_translation.NAMING_SCHEME_KEYS` says -- and
        the order the reduced equations are printed in.  It does not change which parameters
        are normalised; that is :meth:`reorder_parameters`.

        The list may be partial, with the named ones leading.

        Args:
            order (str, iter): The dependent variables to bring to the front.

        >>> eqns = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
        ...         'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
        >>> system = ODESystem.from_equations(eqns)
        >>> system.dependents
        (c, s)
        >>> system.reorder_dependents('s')
        >>> system.symbols
        (e_0, k_1, k_2, k_m1, t, s, c)

        The independent variable is not a dependent variable, and saying so is more use
        than a mismatched-variables error:

        >>> system.reorder_dependents('t')
        Traceback (most recent call last):
            ...
        ValueError: t is not one of the dependent variables; it is the independent variable.  Use reorder_symbols to move a symbol between blocks, or make_parameter to change what it is.
        '''
        dependents = self._block_reorder(order, self.dependents,
                                         'dependent variables')
        self.reorder_symbols(list(self.parameters) + [self.independent_variable] + dependents)

    def default_order_symbols(self):
        '''
        Put the symbols in the order (parameters, independent variable, dependent variables),
        which is the order the parameter scheme of translation requires.
        Symbols of the same kind are sorted by their string representations.

        A conserved variable is a dependent variable, so it sorts with the dependents rather
        than with the parameters.

        This is Hubert & Labahn's ordering: they write the system as :math:`F(c, t, z)` with
        :math:`p` parameters, the one independent variable, and :math:`q` dependent
        variables, so :math:`n = p + 1 + q`.  It goes with the Hermite normal form
        convention -- see :data:`desr.matrix_normal_forms._CONVENTION` -- rather than being
        a free choice beside it: the identity block of :math:`V_n` sits on the **last**
        :math:`1 + q` rows, and only this order puts :math:`t` and the dependent variables
        there.  Order the parameters last instead and the identity lands on *parameters*,
        which satisfies the block conditions while giving each parameter its own invariant
        and smearing the independent variable across several -- not a parameter reduction
        at all.

        Historical note: desr *used to* order these as (independent, dependent, parameters), alongside the
        mirrored normal form.  But switching to match HL significantly improved
        the library's ability to match their paper, and often produces better nondimensionalizations.


        >>> eqns = ['dz_1/dt = z_1*z_3', 'dz_2/dt = z_1*z_2 / (z_3 ** 2)']
        >>> system = ODESystem.from_equations('\\n'.join(eqns))
        >>> system.symbols
        (z_3, t, z_1, z_2)

        >>> system.reorder_symbols(['z_2', 'z_3', 't', 'z_1'])
        >>> system.symbols
        (z_2, z_3, t, z_1)

        >>> system.default_order_symbols()
        >>> system.symbols
        (z_3, t, z_1, z_2)
        '''
        dep_var = sorted(self.dependents, key=str)
        parameters = sorted(self.parameters, key=str)

        # Order the symbols as parameters, independent, dependent
        symbols = parameters + [self.independent_variable] + dep_var
        assert len(symbols) == len(set(symbols)) # assures no duplicates
        self.reorder_symbols(symbols)

def parse_de(diff_eq, indep_var='t'):
    ''' Parse a first order ordinary differential equation and return (variable of derivative, rational function

        >>> parse_de('dn/dt = n( r(1 - n/K) - kp/(n+d) )')
        (n, n(-kp/(d + n) + r(1 - n/K)))

        >>> parse_de('dp/dt==sp(1 - hp / n)')
        (p, sp(-hp/n + 1))
    '''
    diff_eq = diff_eq.strip()
    match = _DERIVATIVE_LINE.match(diff_eq)
    if match is None:
        raise ValueError("Invalid differential equation: {}".format(diff_eq))
    if match.group(2) != indep_var:
        raise ValueError('We only work in ordinary DEs in {}'.format(indep_var))
    # Read every name as a symbol, so that a species called S, E, I, beta or pi is an
    # ordinary symbol rather than one of sympy's own objects.
    return to_symbol(match.group(1)), sympify_expression(match.group(3))

def rational_expr_to_exponent_matrix(expr, variables):
    '''
    Take a rational expression and determine the power matrix wrt an ordering on the symbols, as on page 497 of
    Hubert-Labahn.

    >>> exprs = list(map(sympy.sympify, "n*( r*(1 - n/K) - k*p/(n+d) );s*p*(1 - h*p / n)".split(';')))
    >>> variables = sorted(expressions_to_variables(exprs), key=str)
    >>> variables
    [K, d, h, k, n, p, r, s]
    >>> rational_expr_to_exponent_matrix(exprs[0], variables)
    Matrix([
    [0, -1, -1, 0, 0,  0],
    [0,  1,  0, 1, 0,  1],
    [0,  0,  0, 0, 0,  0],
    [1,  0,  0, 0, 0,  0],
    [0,  1,  2, 0, 1, -1],
    [1,  0,  0, 0, 0,  0],
    [0,  1,  1, 1, 1,  0],
    [0,  0,  0, 0, 0,  0]])

    >>> rational_expr_to_exponent_matrix(exprs[1], variables)
    Matrix([
    [ 0, 0],
    [ 0, 0],
    [ 1, 0],
    [ 0, 0],
    [-1, 0],
    [ 2, 1],
    [ 0, 0],
    [ 1, 1]])

    A zero expression -- the equation of a conserved variable, such as a catalyst in a
    reaction network -- has no monomials, and so constrains no scaling.  It contributes a
    column of zeros, one entry per symbol, rather than nothing at all:

    >>> rational_expr_to_exponent_matrix(sympy.sympify(0), variables).T
    Matrix([[0, 0, 0, 0, 0, 0, 0, 0]])
    '''
    expr = expr.cancel()
    num, denom = expr.as_numer_denom()
    num_const, num_terms = num.as_coeff_add()
    denom_const, denom_terms = denom.as_coeff_add()
    num_terms = sorted(num_terms, key=str)
    denom_terms = sorted(denom_terms, key=str)

    if denom_const != 0:
        ref_power = 1
        # If we have another constant in the numerator, add it onto the terms for processing.
        if num_const != 0:
            num_terms = list(num_terms)
            num_terms.append(num_const)
    else:
        if num_const != 0:
            ref_power = 1
        else:
            denom_terms = list(denom_terms)

            # Find the lowest power
            ref_power = min(denom_terms, key=lambda x: list(map(abs, monomial_to_powers(x, variables))))

            denom_terms.remove(ref_power)  # Use the last term of the denominator as our reference power

    powers = []
    for mon in itertools.chain(num_terms, denom_terms):
        powers.append(monomial_to_powers(mon / ref_power, variables))

    if not powers:
        # A zero expression has no monomials.  It constrains no scaling, so the honest
        # answer is a column of zeros.  Building a matrix from the empty list instead would
        # give a 0x0 one, which ignores `variables` and cannot be glued to the others:
        # sympy's hstack absorbs a zero-row block on the left but raises on the right, so
        # whether a system reduced at all would depend on where its conserved variables
        # fell in the ordering -- that is, on what they were named.
        return sympy.zeros(len(variables), 1)

    powers = sympy.Matrix(powers).T
    return powers

def maximal_scaling_matrix(exprs, variables=None):
    ''' Determine the maximal scaling matrix leaving this system invariant, in row Hermite normal form.

    Args:
        exprs (iter): Iterable of sympy.Expressions.
        variables: An ordering on the symbols. If None, sort according to the string representation.
    Returns:
        sympy.Matrix

    >>> exprs = ['z_1*z_3', 'z_1*z_2 / (z_3 ** 2)']
    >>> exprs = list(map(sympy.sympify, exprs))
    >>> maximal_scaling_matrix(exprs)
    Matrix([[-1, 3, 1]])

    >>> exprs = ['(z_1 + z_2**2) / z_3']
    >>> exprs = list(map(sympy.sympify, exprs))
    >>> maximal_scaling_matrix(exprs)
    Matrix([[2, 1, 2]])

    The matrix always has full row rank, by Hubert & Labahn's Proposition 5.1.  When no
    scaling leaves the expressions invariant it has no rows, and still one column per
    symbol:

    >>> maximal_scaling_matrix([sympy.sympify('z_1 + z_2 + 1')])
    Matrix(0, 2, [])
    '''
    if variables is None:
        variables = sorted(expressions_to_variables(exprs), key=str)
    matrices = [rational_expr_to_exponent_matrix(expr, variables) for expr in exprs]
    exponent_matrix = sympy.Matrix.hstack(*matrices)
    assert exponent_matrix.shape[0] == len(variables)

    hermite_rform, multiplier_rform = hnf_row(exponent_matrix)

    # Hubert & Labahn, Proposition 5.1: with U*K in row Hermite normal form "having
    # exactly r zero rows", the maximal scaling matrix is the last r rows of U.
    num_zero_rows = sum(1 for row in hermite_rform.tolist() if not any(row))
    num_rows = multiplier_rform.shape[0]
    # They all come at the end.  Sliced from the front, because `[-0:]` is the whole
    # matrix and not the last none of it.
    assert hermite_rform[num_rows - num_zero_rows:, :].is_zero_matrix
    assert multiplier_rform.shape[1] == len(variables)

    if num_zero_rows == 0:
        # No scaling leaves these expressions invariant, so the matrix has no rows.  Not
        # a row of zeros: that would be one scaling parameter that scales nothing, which
        # is a different statement, and one with rank 0 where the proposition's (i) says
        # the matrix found is always of full row rank.
        return sympy.zeros(0, len(variables))

    return hnf_row(multiplier_rform[num_rows - num_zero_rows:, :])[0]

__all__ = ['ODESystem', 'ConflictingParameterValues', 'parse_de',
           'rational_expr_to_exponent_matrix', 'maximal_scaling_matrix']

if __name__ == '__main__':
    import doctest
    doctest.testmod()
