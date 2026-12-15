r"""
Reading and writing the LaTeX that papers are written in.

Created on Wed Aug 12 01:37:16 2015

Author: Richard Tanburn (richard.tanburn@gmail.com)

The reading half is a **convenience**, not a LaTeX implementation: it exists because
pasting a system out of a paper's source is easier than typing it out in sympy by hand.
So it covers the notation that papers actually use -- text-mode species names,
concentration brackets, ``\left(``, the Leibniz ``\frac{d}{dt}x``, primes, multi-character
subscripts -- and raises :class:`TexParseError` on anything it cannot read or could read
two ways.  It will not cover every paper, and a raise is the right answer when it does
not: the alternative is a system that is quietly not the one that was written down.

General LaTeX math parsers were considered and do not fit.  :func:`sympy.parsing.latex.parse_latex`
fails outright on ``\textrm``, square brackets, ``&`` alignment and single primes; keeps
the braces inside symbol names, so ``k_a`` arrives as ``k_{a}`` and collides with the
``k_{-1}`` / ``k_m1`` convention here; returns an ambiguity tree rather than an error for
``k_3 (x - y)``; and needs antlr4 or lark as a hard dependency.  None of them classify the
lines of a system, which is the part that matters most.
"""

import re
import sympy

from desr.sympy_helper import sympify_expression, to_symbol

VAR_RE = r'[A-Za-z*][\d_]*'

def matrix_to_tex(matrix_):
    '''
    Given a matrix, write out the TeX.

    Args:
        matrix_ (sympy.Matrix): Matrix to turn into TeX
    Returns:
        str

    Printing is the correct way to use this function, but the docstring looks a bit odd.
    >>> print(matrix_to_tex(sympy.eye(2)))
    1 & 0 \\\\
    0 & 1 \\\\
    '''
    lines = []
    for line in matrix_.tolist():
        lines.append(' & '.join(map(str, line)) + ' \\\\')
    return '\n'.join(lines)


def var_to_tex(var):
    """
    Given a sympy symbol, write out the TeX.

    Args:
        var (sympy.Symbol): Symbol to turn into TeX
    Returns:
        str

    >>> print(list(map(var_to_tex, sympy.symbols('x y_1 Kw_3 z_{3} k_m1'))))
    ['x', 'y_{1}', 'Kw_{3}', 'z_{3}', 'k_{-1}']
    """
    return expr_to_tex(var)

#: The name suffixes typeset as an accent on the symbol, and the accent each one is:
#: narrow over one glyph, wide over more.
_ACCENT_SUFFIXES = {'_tilde': ('\\tilde', '\\widetilde'),
                    '_hat': ('\\hat', '\\widehat'),
                    '_bar': ('\\bar', '\\overline')}


def _accent_of(name):
    '''The suffix of `name` that is typeset as an accent, or None.'''
    for suffix in _ACCENT_SUFFIXES:
        if name.endswith(suffix) and len(name) > len(suffix):
            return suffix
    return None


#: The first part of a name -- up to its first ``_`` or ``^`` -- when it is letters followed
#: by digits.  sympy sets those digits as a subscript
#: (:func:`sympy.printing.conventions.split_super_sub`), so it would typeset ``x1`` as
#: :math:`x_{1}`, the same as ``x_1``.
_DIGITS_SYMPY_SUBSCRIPTS = re.compile(r'\A[^\W\d_]+\d+(?=\Z|[_^])')


def _name_tex(name, digits_as_subscripts=False):
    '''
    TeX for a name, which reads back as that name.

    A name whose first part ends in digits, such as ``x1`` or ``totalCdc25``, is written in
    text mode, ``\\mathrm{x1}``: the digits are part of the name, where sympy would set them
    as a subscript and make ``x1`` look like ``x_1``.  Anything after the first part is
    typeset as usual.  Every other name is typeset by sympy.

    With `digits_as_subscripts`, sympy typesets every name, so ``x1`` is ``x_{1}``.  It
    reads back as ``x1`` only when read with ``subscripts_as_digits``; see
    :func:`tex_to_sympy_one_line`.
    '''
    head = None if digits_as_subscripts else _DIGITS_SYMPY_SUBSCRIPTS.match(name)
    if head is None:
        return sympy.latex(sympy.Symbol(name))
    head = head.group(0)
    # sympy typesets whatever follows the head, on a one-letter stand-in for it.
    return '\\mathrm{{{}}}{}'.format(head, sympy.latex(sympy.Symbol('x' + name[len(head):]))[1:])


def _symbol_tex(symbol, digits_as_subscripts=False):
    '''
    TeX for a symbol.  A name ending in an accent suffix has the accent over the name, and
    any subscript after it, so ``k_25_tilde`` is :math:`\\tilde{k}_{25}` rather than an
    accent on the subscript.  Over a name of more than one glyph the accent is the wide
    one, so ``Cdk_tilde`` is :math:`\\widetilde{Cdk}`; a Greek letter is one glyph.
    '''
    suffix = _accent_of(symbol.name)
    if suffix is None:
        return _name_tex(symbol.name, digits_as_subscripts)
    base = _name_tex(symbol.name[:-len(suffix)], digits_as_subscripts)
    head, underscore, subscript = base.partition('_')
    one_glyph = len(head) == 1 or re.fullmatch(r'\\[A-Za-z]+', head) is not None
    narrow, wide = _ACCENT_SUFFIXES[suffix]
    return '{}{{{}}}{}{}'.format(narrow if one_glyph else wide, head, underscore, subscript)


def expr_to_tex(expr, digits_as_subscripts=False):
    """
    Given a sympy expression, write out the TeX.

    Args:
        expr (sympy.Expression): Expression to turn into TeX
        digits_as_subscripts (bool): Typeset the digits that end the first part of a name
            as a subscript, as sympy does, so ``x1`` is :math:`x_1`.  Off by default,
            because ``x1`` then looks like ``x_1``; see :func:`_name_tex`.
    Returns:
        str

    >>> print(list(map(expr_to_tex, map(lambda x: sympy.sympify(x,rational=True), ['(x + y - 1.5)**2', '(x + y_m1)**1', 'k_m1*t']))))
    ['\\\\left(x + y - \\\\frac{3}{2}\\\\right)^{2}', 'x + y_{-1}', 'k_{-1} t']

    A name ending in ``_tilde``, ``_hat`` or ``_bar`` -- how a reduction names an
    abbreviation in its own units -- carries the accent on the symbol, over the name
    rather than its subscript, and wide over a name of more than one letter:

    >>> print(expr_to_tex(sympy.sympify('1 - Cdk_tilde + k_25_tilde*x')))
    - \\widetilde{Cdk} + \\tilde{k}_{25} x + 1

    A name is written so that it reads back as itself.  ``x_1`` has a subscript; ``x1``,
    whose digits are part of the name, is written in text mode:

    >>> print(expr_to_tex(sympy.sympify('x_1 + x1 + totalCdc25')))
    \\mathrm{totalCdc25} + \\mathrm{x1} + x_{1}

    Asked for, the digits are a subscript, as sympy writes them:

    >>> print(expr_to_tex(sympy.sympify('z1*z2 + k25'), digits_as_subscripts=True))
    k_{25} + z_{1} z_{2}
    """
    names = {symbol: _symbol_tex(symbol, digits_as_subscripts)
             for symbol in getattr(expr, 'free_symbols', ())
             if isinstance(symbol, sympy.Symbol)}
    tex = sympy.latex(expr, symbol_names=names)
    # Substitute _{m...} for _{-...}
    tex = re.sub(r'\_\{?m([^\}]+)\}?', r'_{-\1}', tex)
    return tex

def display_tex(tex):
    """
    The same TeX, with its fractions set at display size.

    For a figure, where an inline fraction comes out half height with its subscripts
    smaller again.  `\\dfrac` one fraction at a time rather than `\\displaystyle` over
    the lot, because :mod:`matplotlib`'s mathtext has the first and not the second.

    Args:
        tex (str): As :func:`expr_to_tex` or :func:`dimension_to_tex` returns it.

    Returns:
        str

    >>> print(display_tex(expr_to_tex(sympy.sympify('1/k_m1'))))
    \\dfrac{1}{k_{-1}}
    >>> print(display_tex('k_{2} x_{0}'))
    k_{2} x_{0}
    """
    return tex.replace('\\frac', '\\dfrac')


#: What goes between two dimension names being multiplied.
_TIMES = ' \\cdot '


def dimension_to_tex(dimension):
    """
    Given a dimension, write out the TeX.

    A structural dimension is named ``[t]``, after the symbol whose dimension it is.
    sympy's printer reads that name as a base and a subscript and splits it at the
    underscore, so ``[e_0]`` comes out as ``[e_{0]}`` with the brackets interleaved.
    This writes the monomial itself and hands only the inner symbol to
    :func:`expr_to_tex`.

    Args:
        dimension (sympy.Expr): A Laurent monomial in dimension names, as
            :meth:`~desr.ode_system.ODESystem.dimensions_of` returns.

    Returns:
        str

    >>> print(dimension_to_tex(sympy.Symbol('[e_0]')))
    \\left[e_{0}\\right]
    >>> print(dimension_to_tex(sympy.Integer(1)))
    1
    >>> print(dimension_to_tex(1 / (sympy.Symbol('[e_0]') * sympy.Symbol('[t]'))))
    \\frac{1}{\\left[e_{0}\\right] \\cdot \\left[t\\right]}
    >>> print(dimension_to_tex(sympy.Symbol('concentration') / sympy.Symbol('time')))
    \\frac{concentration}{time}
    """
    above, below = [], []
    for base, power in sorted(dimension.as_powers_dict().items(), key=str):
        if base == 1 or power == 0:
            continue
        name = _dimension_name_to_tex(base)
        size = abs(power)
        factor = name if size == 1 else '{}^{{{}}}'.format(name, size)
        (below if power < 0 else above).append(factor)

    # A dot between the factors.  A space is whitespace in maths mode and vanishes,
    # which runs `concentration` and `time` into one word, and a dimension name is a
    # word rather than a letter, so juxtaposition does not read as multiplication.
    if not above and not below:
        return '1'
    if not below:
        return _TIMES.join(above)
    return '\\frac{{{}}}{{{}}}'.format(_TIMES.join(above) or '1', _TIMES.join(below))


def _dimension_name_to_tex(name):
    """
    TeX for one dimension name: ``[t]`` bracketed, anything else as it stands.
    """
    text = str(name)
    if text.startswith('[') and text.endswith(']'):
        inner = text[1:-1]
        if ' ' in inner:
            return '\\left[\\text{{{}}}\\right]'.format(inner)
        return '\\left[{}\\right]'.format(expr_to_tex(sympy.Symbol(inner)))
    return expr_to_tex(name)


def eqn_to_tex(eqn):
    eqn = str(eqn).replace(' ', '')

    expr1, expr2 = eqn.split('==')

    tex = '{} &= {}'.format(expr_to_tex(expr1), expr_to_tex(expr2))
    return tex


def eqns_to_tex(eqns):
    ''' To convert to array environment, copy the output into a lyx LaTeX cell,
        then copy this entire cell into an eqnarray of sufficient size
    '''
    return '\\\\'.join(map(eqn_to_tex, eqns))

class TexParseError(ValueError):
    '''
    The tex could not be read, or could be read in more than one way.

    A subclass of :class:`ValueError`, so ``except ValueError`` still catches it.
    '''


#: The commands whose contents are a literal name rather than mathematics.  Inside one of
#: these a space is part of the name, which is the only reason ``[total Cdc25]`` can be
#: read at all -- everywhere else in the tex, a space between names means multiplication.
TEXT_MODE_COMMANDS = ('textrm', 'text', 'mathrm')

_NAME = re.compile(r'[A-Za-z_][A-Za-z0-9_]*\Z')

_TEXT_MODE = re.compile(r'\\(?:' + '|'.join(TEXT_MODE_COMMANDS) + r')\s*\{([^{}]*)\}')

_LEIBNIZ = re.compile(r'\\frac\s*\{\s*d\s*\}\s*\{\s*d\s*([A-Za-z][A-Za-z0-9_]*)\s*\}'
                      r'\s*(?:\{\s*([A-Za-z][A-Za-z0-9_]*)\s*\}|([A-Za-z][A-Za-z0-9_]*))')

_BRACKETED = re.compile(r'\[([^\[\]]*)\]')

_SUBSCRIPT = re.compile(r'_\{([^{}]*)\}')

#: Anything that makes bracket contents mathematics rather than a name.
_NOT_A_NAME = re.compile(r'[-+*/^()\\]')

#: One side of an equation that is a variable evaluated at zero -- ``C(0)``, which is how a
#: paper and :meth:`desr.ode_system.ODESystem.to_tex` both write an initial condition.
#: Matched on a whole side, and only for the literal ``0``, so the rule that a name against
#: a parenthesis is multiplication still holds for everything else: ``k_3(x - y)`` is a
#: product and ``C(t)`` is not an initial condition.
_AT_ZERO = re.compile(r'\s*([A-Za-z_][A-Za-z0-9_]*)\s*\(\s*0\s*\)\s*\Z')


def variable_at_zero(text):
    '''
    The name of the variable in ``C(0)``, or :const:`None` if that is not what `text` is.

    One place decides what an initial condition looks like written down, because two would
    drift: this reads the tex ``C\\left(0\\right)`` once ``\\left``/``\\right`` have been
    stripped, and equally the plain ``C(0)`` that
    :meth:`desr.ode_system.ODESystem.update_initial_conditions` accepts.

    Args:
        text (str): One side of an equation, or a dict key.

    Returns:
        str, None

    >>> variable_at_zero('C(0)')
    'C'
    >>> variable_at_zero(' ES ( 0 ) ')
    'ES'
    >>> variable_at_zero('C') is None
    True
    >>> variable_at_zero('C(t)') is None
    True
    >>> variable_at_zero('k_3(x - y)') is None
    True
    '''
    match = _AT_ZERO.match(text)
    return match.group(1) if match else None

#: The independent variable assumed when a prime is read as a derivative.  ``x'`` does not
#: say what it is differentiated with respect to, so there is nothing to infer.
PRIME_INDEP_VAR = 't'


def _as_name(text, source):
    '''Close up the spaces in a text-mode or bracketed group and insist it is a name.'''
    name = re.sub(r'\s+', '', text.strip())
    if not name or not _NAME.match(name):
        raise TexParseError(
            '{!r} does not name a symbol, so {!r} cannot be read.  A name starts with a '
            'letter or underscore and continues with letters, digits or '
            'underscores.'.format(name, source.strip()))
    return name


def _resolve_text_mode(tex):
    r'''
    Replace every text-mode group by the name it holds.

    Concentration brackets inside the group are part of the notation, not the name, so
    ``\textrm{[total Cdc25]}`` is the symbol ``totalCdc25``.  Runs to a fixed point, so a
    text-mode group inside a subscript -- ``k_{\textrm{wee}}`` -- is resolved too.
    '''
    def replace(match):
        content = match.group(1).strip()
        if content.startswith('[') and content.endswith(']'):
            content = content[1:-1]
        return _as_name(content, match.group(0))

    previous = None
    while previous != tex:
        previous = tex
        tex = _TEXT_MODE.sub(replace, tex)
    return tex


def _resolve_brackets(tex):
    '''
    Decide what each remaining ``[...]`` means.

    Square brackets are usually a grouping paren and occasionally a concentration.  The
    contents say which: anything with an operator in it is mathematics, a single token is a
    name (and is the same expression read either way).  Several bare names separated by
    spaces could be one species or a product, and that is refused rather than guessed --
    :data:`TEXT_MODE_COMMANDS` is how to say which was meant.
    '''
    def replace(match):
        content = match.group(1).strip()
        if _NOT_A_NAME.search(content):
            return '({})'.format(content)
        if len(content.split()) > 1:
            raise TexParseError(
                '{!r} is ambiguous: it could be the single name {!r} or the product of '
                '{}.  Write it as \\textrm{{{}}} if a name was meant.'.format(
                    match.group(0), re.sub(r'\s+', '', content),
                    ' and '.join(repr(part) for part in content.split()), content))
        return _as_name(content, match.group(0))

    previous = None
    while previous != tex:
        previous = tex
        tex = _BRACKETED.sub(replace, tex)
    return tex


def _resolve_subscripts(tex):
    '''
    Flatten ``_{...}`` to ``_...``, mapping a minus to an ``m`` on the way.

    The minus has to be dealt with here rather than afterwards: ``k_{-1}`` is the symbol
    ``k_m1``, and flattening first would give ``k_-1``, which is not a name at all.
    '''
    def replace(match):
        return '_' + re.sub(r'\s+', '', match.group(1)).replace('-', 'm')

    previous = None
    while previous != tex:
        previous = tex
        tex = _SUBSCRIPT.sub(replace, tex)
    return tex


#: A name followed by a subscript of digits and nothing else, once subscripts are flattened:
#: ``z_1``, ``k_25``, ``\alpha_1``, and ``dz_1`` inside a derivative.  ``k_m1`` and
#: ``x_1_a`` are not.
_DIGIT_SUBSCRIPT = re.compile(r'(?<![\w\\])(\\?[A-Za-z]+)_(\d+)(?![\w])')


def _normalise_tex(tex, subscripts_as_digits=False):
    r'''
    Turn the tex a paper is written in into the tex the parser can read.

    The order matters, and each step depends on the ones before it:

    1. text-mode groups become names, so that later steps see ``Cyclin`` and not
       ``\textrm{[Cyclin]}``;
    2. ``\left`` and ``\right`` go, being pure noise -- and they must go before the
       brackets are judged, so that ``\left[ x + y \right]`` is seen as ``[x + y]``;
       and ``\dfrac``, ``\tfrac`` and ``\cfrac`` become ``\frac``, which they are at
       another size;
    3. ``\frac{d}{dt}X`` becomes ``\frac{dX}{dt}``, which needs step 1 to have turned a
       text-mode variable into a plain name;
    4. square brackets are resolved;
    5. subscripts are flattened;
    6. with `subscripts_as_digits`, a subscript of digits alone joins the name: ``z_{1}``
       is ``z1``, as :func:`expr_to_tex` writes ``z1`` with ``digits_as_subscripts``.

    Everything after this point may safely discard backslashes, which is what the rest of
    the pipeline does.
    '''
    tex = _resolve_text_mode(tex)
    tex = re.sub(r'\\(?:left|right)\s*', '', tex)
    # \dfrac, \tfrac and \cfrac set the same fraction as \frac at another size.  Before
    # the Leibniz form is looked for, since it may be written with any of them.
    tex = re.sub(r'\\[dtc]frac(?![A-Za-z])', r'\\frac', tex)
    tex = _LEIBNIZ.sub(lambda m: r'\frac{{d{}}}{{d{}}}'.format(m.group(2) or m.group(3),
                                                               m.group(1)), tex)
    tex = _resolve_brackets(tex)
    tex = _resolve_subscripts(tex)
    if subscripts_as_digits:
        tex = _DIGIT_SUBSCRIPT.sub(r'\1\2', tex)
    return tex


def tex_to_sympy(tex, primes='name', subscripts_as_digits=False):
    """
    Given some possibly multi-line TeX, turn it into sympy expressions and equations.
    Each line is parsed seperately.

    Lines may be separated by newlines, by the TeX line break ``\\\\``, or both, since a
    paper's tex is one long string broken by ``\\\\``.

    Args:
        tex (str): LaTeX
        primes (str): ``'name'`` (the default) reads a prime as part of the symbol's
            name; ``'derivative'`` reads one on the left of an equation as a derivative.
            See :func:`tex_to_sympy_one_line`.
        subscripts_as_digits (bool): As :func:`tex_to_sympy_one_line`.

    Returns:
        list

    >>> lines = [r'\\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\',
    ... r'\\frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\',
    ... r'\\frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\',
    ... r'\\frac{dP}{dt} &= k_2 C']
    >>> sym = tex_to_sympy('\\n'.join(lines))
    >>> for s in sym: print(s)
    Eq(Derivative(E, t), C*k_2 + C*k_m1 - E*S*k_1)
    Eq(Derivative(S, t), C*k_m1 - E*S*k_1)
    Eq(Derivative(C, t), -C*k_2 - C*k_m1 + E*S*k_1)
    Eq(Derivative(P, t), C*k_2)


    >>> print(tex_to_sympy('k_2 &= V_2d ( APCT - APCs ) + V_2dd APCs'))
    [Eq(k_2, APCs*V_2dd + V_2d*(APCT - APCs))]
    """
    # Parse each line individually.  A paper's tex is one long string broken by `\\`, which
    # may or may not coincide with newlines.
    lines = re.split(r'\\\\|\n', tex)
    return [tex_to_sympy_one_line(line, primes=primes,
                                  subscripts_as_digits=subscripts_as_digits)
            for line in lines if line.strip()]


def tex_to_sympy_one_line(tex, primes='name', subscripts_as_digits=False):
    r"""
    Process just one line of tex.

    Args:
        tex (str): LaTeX, just ONE line of it
        primes (str): How to read a prime.

            ``'name'``, the default, makes it part of the symbol's name, so ``V_{25}'``
            is the symbol ``V_25prime``.  Papers use primes this way for two forms of the
            same quantity, and it is the reading that cannot be wrong by accident.

            ``'derivative'`` reads a prime on the **left** of an equation as a derivative
            with respect to :data:`PRIME_INDEP_VAR`.  A prime anywhere else raises, because
            there is no way to represent it; so does a double prime, which is a second
            derivative and outside what this library describes.
        subscripts_as_digits (bool): Read a subscript of digits alone as part of the name,
            so ``z_{1}`` is the symbol ``z1``, which is how :func:`expr_to_tex` typesets
            ``z1`` with ``digits_as_subscripts``.  Off by default, because ``z_{1}`` is
            then never ``z_1``, and the names a reduction makes, ``nu_0``, read back as
            ``nu0``.

    Returns:
        sympyfication of that line of code

    Raises:
        TexParseError: If the line cannot be read, or could be read two ways.

    >>> tex_to_sympy_one_line(r'\frac{d}{dt}\textrm{[total Cdc25]}')
    Derivative(totalCdc25, t)
    >>> tex_to_sympy_one_line(r"V_{25}'")
    V_25prime
    >>> tex_to_sympy_one_line(r'\frac{dz_{1}}{dt} = z_{1} z_{2} - k_{-1} \alpha_{2}',
    ...                       subscripts_as_digits=True)
    Eq(Derivative(z1, t), -alpha2*k_m1 + z1*z2)
    """
    if primes not in ('name', 'derivative'):
        raise ValueError("primes must be 'name' or 'derivative', not {!r}".format(primes))

    return _parse_normalised(_normalise_tex(tex, subscripts_as_digits), primes)


def _parse_normalised(tex, primes):
    '''Parse tex that :func:`_normalise_tex` has already been over.'''
    # Remove alignment characters
    tex = tex.strip().replace('&', '')

    sides = tex.split('=')
    if len(sides) == 2:
        lhs, rhs = sides

        # An initial condition, before implicit multiplication gets a chance to read
        # `C(0)` as `C*0`.  It comes back the way a derivative line does -- as the sympy
        # object for the notation, here an applied undefined function -- so that the
        # caller classifies the line by what it is rather than by where it sat.
        initial_condition = _as_initial_condition(lhs, rhs, primes, tex)
        if initial_condition is not None:
            return initial_condition

        if primes == 'derivative':
            return _parse_prime_equation(lhs, rhs)
        return _equation(_parse_side(lhs, primes, derivative=True),
                         _parse_side(rhs, primes), tex)
    if len(sides) != 1:
        raise TexParseError('Too many = in {}.'.format(tex))

    return _parse_side(tex, primes, derivative=True)


def _as_initial_condition(lhs, rhs, primes, tex):
    '''
    Read an equation that states an initial condition, or return :const:`None`.

    ``C(0) = C_0`` is how a paper writes one, and how
    :meth:`desr.ode_system.ODESystem.to_tex` writes one, but it cannot go through
    :func:`_parse_side`: a name against a parenthesis is multiplication there -- desr has
    no function-valued symbols -- so ``C(0)`` would become ``C*0`` and the line would
    collapse.  So the side is recognised before that, and only when it is *entirely*
    ``name(0)``, which leaves `k_3(x - y)` a product and `C(t)` not an initial condition.

    Either side may be the one at zero, since a paper may write ``C_0 = C(0)``.

    Returns:
        sympy.Eq, None: ``Eq(C(0), rhs)`` with `C` an applied undefined function, the way
        a derivative line comes back as a :class:`sympy.Derivative`.  :const:`None` when
        neither side is a variable at zero, leaving the line to be read as usual.

    Raises:
        TexParseError: If both sides are, which says nothing about any system.
    '''
    at_zero, other = variable_at_zero(lhs), variable_at_zero(rhs)

    if at_zero and other:
        raise TexParseError(
            '{!r} has a variable at zero on both sides, so it does not say what either '
            'of them starts at.'.format(tex.strip()))

    if at_zero is None and other is None:
        return None

    if other is not None:
        at_zero, rhs = other, lhs

    return sympy.Eq(sympy.Function(to_symbol(at_zero).name)(0), _parse_side(rhs, primes))


def _equation(lhs, rhs, tex):
    '''
    Build an equation, refusing one that has already collapsed to a boolean.

    :func:`sympy.Eq` evaluates when it can, so a line whose two sides came out identical
    is :data:`sympy.true` and not an equation at all.  Such a line says nothing about the
    system, and in practice it means the line was not read the way it was written -- a
    name against a parenthesis is multiplication here, so ``x(0) = 0`` arrives as
    ``x*0 = 0``.  Handing the boolean back loses the line, and the caller then asks a
    boolean for its ``lhs``.
    '''
    equation = sympy.Eq(lhs, rhs)
    if isinstance(equation, sympy.Eq):
        return equation

    # Eq evaluated, so the line is true or false on its own and states nothing about any
    # system.  Say what it was read as, because the reading is the surprising part.
    complaint = ('is true whatever the symbols stand for, so it says nothing about the '
                 'system' if equation else
                 'is false whatever the symbols stand for, so no system satisfies it')
    raise TexParseError(
        '{!r} was read as `{} = {}`, which {}.  A name against a parenthesis is '
        'multiplication -- desr has no function-valued symbols -- so `x(0)` reads as '
        '`x*0`.  An initial condition is set with '
        'ODESystem.update_initial_conditions.'.format(tex.strip(), lhs, rhs, complaint))


def _parse_prime_equation(lhs, rhs):
    '''An equation under ``primes='derivative'``, where a prime may only be on the left.'''
    if "'" in rhs:
        raise TexParseError(
            "primes='derivative' found a prime on the right of {!r}, where there is no "
            "way to represent it.  Use primes='name' if the prime is part of a symbol's "
            "name.".format('='.join((lhs, rhs)).strip()))

    match = re.match(r"\s*([A-Za-z_][A-Za-z0-9_]*)\s*('+)\s*\Z", lhs)
    if match is None:
        if "'" in lhs:
            raise TexParseError(
                "primes='derivative' can only read a prime on a bare variable, not in "
                "{!r}.".format(lhs.strip()))
        return _equation(_parse_side(lhs, 'derivative', derivative=True),
                         _parse_side(rhs, 'derivative'), '='.join((lhs, rhs)))

    name, marks = match.groups()
    if len(marks) > 1:
        raise TexParseError(
            "{}{} is a second derivative, and desr describes first-order systems only.  "
            "If the primes are part of the symbol's name, parse with "
            "primes='name'.".format(name, marks))

    return _equation(sympy.Derivative(to_symbol(name), to_symbol(PRIME_INDEP_VAR)),
                     _parse_side(rhs, 'derivative'), '='.join((lhs, rhs)))


#: ``\frac{d<name>}{d<name>}`` and nothing else: a derivative, when it is the whole of a
#: left-hand side.  Matched before the backslashes are dropped, so that the ``d`` is a
#: letter d and not the start of ``\delta``.  The form feed is what ``'\f'`` becomes in a
#: string that was not written raw, and it is white space, so stripping a line leaves a
#: bare ``rac``.
_DERIVATIVE = re.compile(
    r'\s*(?:\\f|\f)?rac\s*\{\s*d\s*(\\?[A-Za-z_][A-Za-z0-9_]*)\s*\}\s*'
    r'\{\s*d\s*(\\?[A-Za-z_][A-Za-z0-9_]*)\s*\}\s*\Z')


def _parse_side(tex, primes, derivative=False):
    '''
    One side of an equation, or a whole line that is not one.

    Args:
        tex (str): The side, normalised.
        primes (str): How a prime is read.
        derivative (bool): Whether the side may be a derivative, ``\\frac{dx}{dt}``.  Only
            a left-hand side, or a line that is not an equation, may; and it is one only
            if the fraction is the whole of it.  Anywhere else a ``\\frac`` is a fraction,
            so on a right-hand side ``\\frac{da}{db}`` is the ratio of the symbols `da`
            and `db`.
    '''
    if primes == 'name':
        tex = tex.replace("'", 'prime')
    elif "'" in tex:
        raise TexParseError(
            "primes='derivative' found a prime in {!r}, where it can only mean a "
            "derivative on the left of an equation.".format(tex.strip()))

    if derivative:
        whole = _DERIVATIVE.match(tex)
        if whole:
            return sympy.Derivative(*[to_symbol(name.lstrip('\\')) for name in whole.groups()])

    # Past normalisation, the only backslashes left belong to \frac, whose name the
    # patterns below match with or without it.
    tex = tex.replace('\\', '')

    # Turn \frac into ratios. Consume the shortest amount possible
    tex = re.sub(r'[\\f\ff]?rac{(.*?)}{(.*?)}', '((\\1) / (\\2))', tex)

    # Turn spaces between symbols into *. Do this by matching anything that isn't an operation
    # Use a lookahead assertion to get overlapping instances.
    tex = re.sub(r'([^+\-*\s/(]+)\s+(?=[^+\-*\s/)]+)', '\\1 * ', tex)

    # A name butted against a parenthesis is multiplication: desr has no function-valued
    # symbols, so `k_3(x - y)` can only be a product.
    tex = re.sub(r'([A-Za-z0-9_]+)\s*\(', '\\1*(', tex)

    # Read every name as a symbol: a species called S, E, I, beta or pi is an ordinary
    # symbol, not one of sympy's own objects.
    return sympify_expression(tex)

if __name__ == '__main__':
    import doctest
    doctest.testmod()