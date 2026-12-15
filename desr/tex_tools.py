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


#: The first part of a name -- before its first ``_`` -- when it is letters followed by
#: digits, as the letters and the digits.
_HEAD_WITH_DIGITS = re.compile(r'([^\W\d_]+)(\d+)')


def _letter_tex(text):
    '''A name's part as TeX: the command for a letter TeX has one for, else as written.'''
    return '\\' + text if text in TEX_LETTERS else text


def _subscript_tex(text):
    '''One subscript as TeX: ``m`` before digits is a minus, ``m1`` is ``-1``.'''
    return re.sub(r'\Am(?=\d+\Z)', '-', _letter_tex(text))


def _name_tex(name, digits_as_subscripts=False):
    '''
    TeX for a name, which :func:`tex_to_sympy_one_line` reads back as that name.

    desr writes a name itself rather than through sympy's printer, which styles some names:
    it would set ``xdot`` as :math:`\\dot{x}` and ``Alpha`` as :math:`\\mathrm{A}`.

    - The part before the first underscore is the name; a Greek or other letter TeX has a
      command for is that command (:data:`TEX_LETTERS`).
    - A name whose first part ends in digits, such as ``x1`` or ``totalCdc25``, is written
      in text mode, ``\\mathrm{x1}``: the digits are part of the name, and as a subscript
      ``x1`` would look like ``x_1``.
    - Each part after an underscore is a subscript, and several are separated by commas:
      ``k_0_1`` is :math:`k_{0,1}`.  ``m`` before digits is a minus: ``k_m1`` is
      :math:`k_{-1}`.
    - A name ending in ``prime`` ends in a prime: ``V_25prime`` is :math:`V_{25}'`.

    With `digits_as_subscripts`, the digits that end the first part are the first
    subscript, ``x1`` is ``x_{1}``, which reads back as ``x1`` only with
    ``subscripts_as_digits``.
    '''
    # A `prime` that follows an underscore is a subscript, as in `x_prime`, not a mark.
    primes = 0
    while (name.endswith('prime') and len(name) > len('prime')
           and not name.endswith('_prime')):
        name, primes = name[:-len('prime')], primes + 1
    head, *subscripts = name.split('_')
    if not head or '' in subscripts or not re.fullmatch(r'[A-Za-z0-9_]+', name):
        # A shape no name desr reads has, such as z_{3} or x__2: leave it to sympy.
        return sympy.latex(sympy.Symbol(name)) + "'" * primes

    with_digits = _HEAD_WITH_DIGITS.fullmatch(head)
    if with_digits and digits_as_subscripts:
        head_tex = _letter_tex(with_digits.group(1))
        subscripts = [with_digits.group(2)] + subscripts
    elif with_digits:
        head_tex = '\\mathrm{{{}}}'.format(head)
    else:
        head_tex = _letter_tex(head)
    if subscripts:
        head_tex += '_{{{}}}'.format(','.join(map(_subscript_tex, subscripts)))
    return head_tex + "'" * primes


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

    desr writes the names, not sympy's printer, so a name that sympy would decorate is
    written as it is, several subscripts are separated by commas, and a prime is a prime:

    >>> print(expr_to_tex(sympy.sympify('xdot + Alpha + k_0_1 + k_max + V_25prime')))
    Alpha + V_{25}' + k_{0,1} + k_{max} + xdot
    """
    names = {symbol: _symbol_tex(symbol, digits_as_subscripts)
             for symbol in getattr(expr, 'free_symbols', ())
             if isinstance(symbol, sympy.Symbol)}
    return sympy.latex(expr, symbol_names=names)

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

    This reads the plain ``C(0)`` that
    :meth:`desr.ode_system.ODESystem.update_initial_conditions` and
    :meth:`desr.ode_system.ODESystem.from_equations` accept.  In TeX, where a name may be
    ``\\nu_{0}`` or carry an accent, the lexer reads the name and ``_at_zero`` the rest.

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
    text-mode group inside a subscript -- ``k_{\textrm{wee}}`` -- is resolved too.  The name
    stands apart from what is around it, so ``k\textrm{ATP}`` is a product, as it is shown.
    '''
    def replace(match):
        content = match.group(1).strip()
        if content.startswith('[') and content.endswith(']'):
            content = content[1:-1]
        return ' {} '.format(_as_name(content, match.group(0)))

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
    :data:`TEXT_MODE_COMMANDS` is how to say which was meant.  A name stands apart from what
    is around it, so ``k[ATP]`` is the product of ``k`` and ``ATP``.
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
        return ' {} '.format(_as_name(content, match.group(0)))

    previous = None
    while previous != tex:
        previous = tex
        tex = _BRACKETED.sub(replace, tex)
    return tex


def _normalise_tex(tex):
    r'''
    Turn the tex a paper is written in into the tex the lexer reads.

    The order matters, and each step depends on the ones before it:

    1. text-mode groups become names, so that later steps see ``Cyclin`` and not
       ``\textrm{[Cyclin]}``;
    2. ``\left`` and ``\right`` go, being pure noise -- and they must go before the
       brackets are judged, so that ``\left[ x + y \right]`` is seen as ``[x + y]``;
       and ``\dfrac``, ``\tfrac`` and ``\cfrac`` become ``\frac``, which they are at
       another size;
    3. ``\frac{d}{dt}X`` becomes ``\frac{dX}{dt}``, which needs step 1 to have turned a
       text-mode variable into a plain name;
    4. square brackets are resolved.

    A form feed is what ``'\f'`` becomes in a string that was not written raw, so it is
    read as the ``\f`` of ``\frac`` first; another escape that has eaten a command's
    backslash is refused (:func:`_refuse_lost_backslashes`).  A name made from a text-mode
    group or brackets stands apart from its neighbours, and a space before a subscript or a
    prime, which TeX ignores, goes.  Everything else -- names with their subscripts, accents
    and primes, commands, groups and fractions -- is the lexer's.
    '''
    _refuse_lost_backslashes(tex)
    tex = tex.replace('\f', '\\f')
    tex = _resolve_text_mode(tex)
    tex = re.sub(r'\\(?:left|right)\s*', '', tex)
    # \dfrac, \tfrac and \cfrac set the same fraction as \frac at another size.  Before
    # the Leibniz form is looked for, since it may be written with any of them.
    tex = re.sub(r'\\[dtc]frac(?![A-Za-z])', r'\\frac', tex)
    tex = _LEIBNIZ.sub(lambda m: r'\frac{{d{}}}{{d{}}}'.format(m.group(2) or m.group(3),
                                                               m.group(1)), tex)
    tex = _resolve_brackets(tex)
    return re.sub(r"(?<!\\)\s+(?=[_'])", '', tex)


#: The control characters a Python string makes of a backslash and a letter, when the
#: string is not written raw: ``'\tau'`` is a tab followed by ``au``.  ``\n`` is left out,
#: since a newline is also how lines are separated, and ``\f`` is repaired instead.
_ESCAPES = {'\a': ('a', 'bell'), '\b': ('b', 'backspace'), '\t': ('t', 'tab'),
            '\v': ('v', 'vertical tab'), '\r': ('r', 'carriage return')}
_LOST_BACKSLASH = re.compile('([{}])([A-Za-z]+)'.format(''.join(_ESCAPES)))


def _refuse_lost_backslashes(tex):
    '''
    Refuse a control character whose letters after it complete a command desr reads: in a
    string that was not written raw, ``'\\tau'`` is a tab followed by ``au``, and would be
    read as the symbol ``au``.  A tab before anything else is space, and a carriage return
    before a newline is a line ending.
    '''
    commands = (TEX_LETTERS | set(_ACCENTS) | set(_DOTS) | set(TEXT_MODE_COMMANDS)
                | set(_TIMES_COMMANDS) | {'frac', 'dfrac', 'tfrac', 'cfrac', 'quad',
                                          'qquad', 'left', 'right', 'prime'})
    for match in _LOST_BACKSLASH.finditer(tex):
        letter, description = _ESCAPES[match.group(1)]
        command = letter + match.group(2)
        if command in commands:
            raise TexParseError(
                'A {} stands where the backslash of \\{} would be: in a Python string that '
                'is not written raw, \'\\{}\' is a {} followed by {!r}.  Write the string '
                "as r'...'.".format(description, command, command, description,
                                    match.group(2)))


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
    return _read_tex_line(tex, primes, subscripts_as_digits)[0]


def _read_tex_line(tex, primes='name', subscripts_as_digits=False):
    '''
    One line of tex, as :func:`tex_to_sympy_one_line` reads it, and whether a derivative
    in it names the variable it is taken in: ``\\frac{dx}{ds}`` does, ``\\dot{x}`` and a
    prime do not.  :meth:`desr.ode_system.ODESystem.from_tex` needs both.
    '''
    if primes not in ('name', 'derivative'):
        raise ValueError("primes must be 'name' or 'derivative', not {!r}".format(primes))

    return _parse_normalised(_normalise_tex(tex), primes, subscripts_as_digits)


#: The commands that are letters.  Each is read as the name it spells, ``\alpha`` as
#: ``alpha``, and a name that is one of these is written as the command.  Greek letters by
#: their TeX names, the variant forms, the capitals TeX has, and a few other letters.
TEX_LETTERS = frozenset('''
    alpha beta gamma delta epsilon zeta eta theta iota kappa lambda mu nu xi pi rho sigma
    tau upsilon phi chi psi omega
    varepsilon vartheta varkappa varpi varrho varsigma varphi
    Gamma Delta Theta Lambda Xi Pi Sigma Upsilon Phi Psi Omega
    ell hbar aleph beth gimel imath jmath wp
'''.split())

#: Each accent command, narrow and wide, and the name suffix it stands for: the reading of
#: :data:`_ACCENT_SUFFIXES`.
_ACCENTS = {command.lstrip('\\'): suffix
            for suffix, commands in _ACCENT_SUFFIXES.items() for command in commands}

#: Commands that are a multiplication sign, and commands that are space.
_TIMES_COMMANDS = ('cdot', 'times')
_SPACE_COMMANDS = (',', ';', ':', '!', ' ', 'quad', 'qquad')

#: The dot accents, which mark a derivative, by the order of the derivative.
_DOTS = {'dot': 1, 'ddot': 2, 'dddot': 3}


_COMMAND = re.compile(r'\\([A-Za-z]+|.)', re.DOTALL)
_PLAIN_NAME = re.compile(r'[A-Za-z][A-Za-z0-9]*')
_NUMBER = re.compile(r'\d+(?:\.\d+)?|\.\d+')
_SUBSCRIPT_RUN = re.compile(r'[A-Za-z0-9]+')
_PRIME_SUPERSCRIPT = re.compile(r'\^\s*(?:\\prime(?![A-Za-z])|\{\s*((?:\\prime\s*)+)\})')


class _Token(object):
    '''
    One token of a side.  `kind` is one of ``name``, ``number``, ``op``, ``open``,
    ``close``, ``frac``, ``sup`` or ``dot``.

    A name carries the letters it began with (`head`) and whether they were plain letters
    (`plain`), which is what makes the ``d`` of ``\\frac{dx}{dt}`` a ``d`` and not the start
    of ``\\delta``, and how many primes followed it (`primes`).
    '''

    def __init__(self, kind, value, plain=False, primes=0, head=''):
        self.kind, self.value, self.plain, self.primes, self.head = (
            kind, value, plain, primes, head)

    def __repr__(self):
        return '_Token({!r}, {!r})'.format(self.kind, self.value)


class _Context(object):
    '''
    What a line is read with: its own text, for messages, and the options.  Under
    ``primes='derivative'`` it also keeps every primed name the lexer meets, with the side
    of the line it was on, so that one check can refuse each prime that is not a
    derivative.
    '''

    def __init__(self, source, primes, subscripts_as_digits):
        self.source, self.primes = source, primes
        self.subscripts_as_digits = subscripts_as_digits
        self.side, self.primed = 'only', []

    def refuse(self, message):
        raise TexParseError('{}  In {!r}.'.format(message, self.source))

    def tokens(self, tex):
        return _Lexer(tex, self).tokens()

    def parse(self, tex):
        return _Parser(self.tokens(tex), self).whole()


class _Lexer(object):
    '''
    Split one side of a line into tokens.

    A name is read whole, with everything TeX attaches to it: its subscripts, an accent,
    its primes.  ``\\tilde{k}_{25}'`` is one name, ``k_25_tildeprime``.  Every command is
    either one this knows or refused by name, so that nothing becomes a symbol by having
    its backslash dropped.
    '''

    def __init__(self, tex, context):
        self.tex, self.pos, self.context = tex, 0, context

    def refuse(self, message):
        self.context.refuse(message)

    def peek(self, offset=0):
        at = self.pos + offset
        return self.tex[at] if at < len(self.tex) else ''

    def skip_space(self):
        while self.peek().isspace():
            self.pos += 1

    def command(self):
        '''The command at the current position, without its backslash, consumed.'''
        match = _COMMAND.match(self.tex, self.pos)
        if match is None:
            self.refuse('A backslash ends the line.')
        self.pos = match.end()
        return match.group(1)

    def group(self):
        '''The contents of the brace group at the current position, consumed.'''
        self.skip_space()
        if self.peek() != '{':
            self.refuse('Expected a group in braces at {!r}.'.format(self.tex[self.pos:]))
        depth, start = 0, self.pos
        while self.pos < len(self.tex):
            char = self.tex[self.pos]
            depth += {'{': 1, '}': -1}.get(char, 0)
            self.pos += 1
            if depth == 0:
                return self.tex[start + 1:self.pos - 1]
        self.refuse('A brace is not closed.')

    def tokens(self):
        found = []
        while True:
            self.skip_space()
            char = self.peek()
            if not char:
                break
            if not char.isascii():
                self.refuse('{!r} cannot be read.  A Greek letter is written as its command, '
                            'such as \\alpha.'.format(char))
            if char.isalpha():
                found.append(self.name())
            elif char.isdigit() or char == '.':
                found.append(self.number())
            elif char in '+-*/':
                self.pos += 1
                found.append(_Token('op', char))
            elif char in '({':
                self.pos += 1
                found.append(_Token('open', char))
            elif char in ')}':
                self.pos += 1
                found.append(_Token('close', char))
            elif char == '^':
                found.append(_Token('sup', self.superscript()))
            elif char == '\\':
                token = self.command_token()
                if token is not None:
                    found.append(token)
            elif char in '[]':
                # Square brackets that pair up are resolved before this; one left is not.
                self.refuse('[ is not closed.' if char == '[' else '] closes nothing.')
            else:
                self.refuse('{!r} cannot be read.'.format(char))
        # TeX ignores space between digits, so 2 3 is shown as 23.
        for first, second in zip(found, found[1:]):
            if first.kind == second.kind == 'number':
                self.refuse('{0} {1} is two numbers side by side, which TeX shows as {0}{1}.  '
                            'Write a product with \\cdot.'.format(first.value, second.value))
        return found

    def number(self):
        start = self.pos
        match = _NUMBER.match(self.tex, self.pos)
        if match is None:
            self.refuse('{!r} cannot be read.'.format(self.tex[self.pos:]))
        self.pos = match.end()
        if self.peek() == '.' or self.peek().isdigit():
            self.refuse('{} is not a number.'.format(
                re.match(r'[\d.]*', self.tex[start:]).group()))
        return _Token('number', match.group())

    def command_token(self):
        '''The token a command begins, or None for a command that is space.'''
        start = self.pos
        name = self.command()
        if name in TEX_LETTERS or name in _ACCENTS:
            self.pos = start
            return self.name()
        if name == 'frac':
            return _Token('frac', (self.group(), self.group()))
        if name in _TIMES_COMMANDS:
            return _Token('op', '*')
        if name in _SPACE_COMMANDS:
            return None
        if name in _DOTS:
            return _Token('dot', (_DOTS[name], self.one_name('\\' + name)))
        self.refuse('\\{} is not a command desr reads.  It reads Greek and other letters, '
                    '\\frac, \\cdot, \\times, the accents \\tilde, \\hat, \\bar and their '
                    'wide forms, \\dot, and spacing.'.format(name))

    def one_name(self, command):
        '''The one name an accent or a dot is over: a group holding it, or the name next.'''
        self.skip_space()
        char = self.peek()
        if char == '{':
            inner = _Lexer(self.group(), self.context).tokens()
        elif char.isascii() and (char.isalpha() or char == '\\'):
            inner = [self.name()]
        else:
            inner = []
        if len(inner) != 1 or inner[0].kind != 'name':
            self.refuse('{} is not over one name.'.format(command))
        return inner[0]

    def name(self):
        '''A name with its accent, subscripts and primes, consumed.'''
        plain = self.peek() != '\\'
        suffix = ''
        if plain:
            match = _PLAIN_NAME.match(self.tex, self.pos)
            if match is None:
                self.refuse('A name was expected at {!r}.'.format(self.tex[self.pos:]))
            head = match.group()
            self.pos = match.end()
        else:
            command = self.command()
            if command in _ACCENTS:
                suffix = _ACCENTS[command]
                head = self.one_name('\\' + command).value
            elif command in TEX_LETTERS:
                head = command
            else:
                self.refuse('\\{} is not a name.'.format(command))
        letters = head

        subscripts = []
        while self.peek() == '_':
            self.pos += 1
            subscripts.extend(self.subscript())
        if (self.context.subscripts_as_digits and subscripts and subscripts[0].isdigit()
                and head.isalpha()):
            head += subscripts.pop(0)

        primes = self.prime_marks()
        name = '_'.join([head] + subscripts) + suffix
        if primes and self.context.primes == 'name':
            name += 'prime' * primes
        token = _Token('name', name, plain=plain, primes=primes, head=letters)
        if primes and self.context.primes == 'derivative':
            self.context.primed.append((self.context.side, token))
        return token

    def subscript(self):
        '''A subscript after its underscore, as the parts it adds to a name.'''
        self.skip_space()
        if self.peek() == '{':
            content = self.group()
        elif self.peek() == '\\':
            content = '\\' + self.command()
        else:
            match = _SUBSCRIPT_RUN.match(self.tex, self.pos)
            if match is None:
                self.refuse('An underscore is not followed by a subscript.')
            self.pos = match.end()
            content = match.group()
        return _subscript_parts(content, self.refuse)

    def prime_marks(self):
        '''How many primes follow, written ``'`` or as ``^{\\prime}``, consumed.'''
        count = 0
        while True:
            if self.peek() == "'":
                self.pos += 1
                count += 1
                continue
            match = _PRIME_SUPERSCRIPT.match(self.tex, self.pos)
            if match is None:
                return count
            self.pos = match.end()
            count += match.group(1).count('\\prime') if match.group(1) else 1

    def superscript(self):
        '''The text of an exponent after ``^``, consumed.  One character, or a group.'''
        self.pos += 1
        self.skip_space()
        if self.peek() == '{':
            return self.group()
        if self.peek() == '\\':
            start = self.pos
            command = self.command()
            if command not in TEX_LETTERS:
                self.refuse('\\{} cannot be an exponent.'.format(command))
            return self.tex[start:self.pos]
        char = self.peek()
        if not (char.isascii() and char.isalnum()):
            self.refuse('^{} is not an exponent: TeX sets only one character after ^.  '
                        'Write ^{{...}}.'.format(char))
        self.pos += 1
        if self.peek().isascii() and self.peek().isalnum():
            self.refuse('^{0}{1} is read by TeX as ^{0} followed by {1}, which is not what '
                        'it looks like.  Write ^{{{0}{1}...}} for a longer exponent, or '
                        'put a space after ^{0}.'.format(char, self.peek()))
        return char


def _subscript_parts(content, refuse):
    '''
    The parts a subscript adds to a name.  Space goes, a minus is ``m`` -- ``k_{-1}`` is
    ``k_m1`` -- a comma separates subscripts -- ``k_{0,1}`` is ``k_0_1`` -- and a letter
    command is its name.
    '''
    def letter(match):
        if match.group(1) not in TEX_LETTERS:
            refuse('\\{} cannot be part of a subscript.'.format(match.group(1)))
        return match.group(1)

    text = re.sub(r'\\([A-Za-z]+)', letter, content)
    parts = re.sub(r'\s+', '', text).replace('-', 'm').replace(',', '_').split('_')
    if not all(re.fullmatch(r'[A-Za-z0-9]+', part) for part in parts):
        refuse('The subscript {{{}}} cannot be part of a name.'.format(content))
    return parts


class _Parser(object):
    '''
    A side of a line, from its tokens to a sympy expression.

    Sums of terms, terms of factors, a factor signed or raised to a power.  Two operands
    side by side are a product: ``k x``, ``2 x``, ``k(x - y)``, ``\\frac{a}{b}x``.  A
    product directly after a division, ``a/b c``, is refused: it could be (a/b) c or
    a/(b c).  A name is a symbol made directly, so a name sympy or Python would read
    otherwise -- ``E``, ``lambda``, ``Lambda`` -- is a symbol like any other.
    '''

    def __init__(self, tokens, context):
        self.tokens, self.at, self.context = tokens, 0, context

    def refuse(self, message):
        self.context.refuse(message)

    def peek(self):
        return self.tokens[self.at] if self.at < len(self.tokens) else None

    def take(self):
        token = self.peek()
        self.at += 1
        return token

    def whole(self):
        if not self.tokens:
            self.refuse('A side of the line is empty.')
        expression = self.expression()
        if self.peek() is not None:
            self.refuse('{!r} is left over.'.format(self.peek().value))
        return expression

    def expression(self):
        result = self.term()
        while self.peek() is not None and self.peek().kind == 'op' and self.peek().value in '+-':
            sign = self.take().value
            result = result + self.term() if sign == '+' else result - self.term()
        return result

    def term(self):
        result, divided = self.factor(), False
        while True:
            token = self.peek()
            if token is None:
                return result
            if token.kind == 'op' and token.value in '*/':
                self.take()
                operand = self.factor()
                result = result * operand if token.value == '*' else result / operand
                divided = token.value == '/'
            elif token.kind in ('name', 'number', 'frac', 'dot', 'open'):
                if divided:
                    self.refuse('A product directly after a division, as in a/b c, could be '
                                '(a/b) c or a/(b c).  Write \\frac{a}{b} c, or put the '
                                'division in parentheses.')
                result = result * self.factor()
            else:
                return result

    def factor(self):
        token = self.peek()
        if token is not None and token.kind == 'op' and token.value in '+-':
            self.take()
            operand = self.factor()
            return operand if token.value == '+' else -operand
        return self.power()

    def power(self):
        base = self.atom()
        token = self.peek()
        if token is not None and token.kind == 'sup':
            self.take()
            return base ** self.context.parse(token.value)
        return base

    def atom(self):
        token = self.take()
        if token is None:
            self.refuse('The line ends where a value was expected.')
        if token.kind == 'number':
            return sympy.sympify(token.value)
        if token.kind == 'name':
            return sympy.Symbol(token.value)
        if token.kind == 'open':
            inner = self.expression()
            closing = self.take()
            if closing is None or closing.kind != 'close' or (
                    '({'.index(token.value) != ')}'.index(closing.value)):
                self.refuse('{} is not closed.'.format(token.value))
            return inner
        if token.kind == 'frac':
            numerator, denominator = token.value
            return self.context.parse(numerator) / self.context.parse(denominator)
        if token.kind == 'dot':
            self.refuse('\\dot{{{}}} is a derivative, which can only be the whole left-hand '
                        'side of an equation: a rate cannot contain one.'.format(
                            token.value[1].value))
        self.refuse('{!r} is not where a value can be.'.format(token.value))


def _derivative_of(tokens, context):
    '''
    The derivative a whole side states, and whether it names the variable it is taken in,
    or None.

    ``\\frac{dx}{dt}`` names it, when the fraction is the whole side and both of its parts
    are a plain ``d`` and a name.  ``\\dot{x}``, and ``x'`` under ``primes='derivative'``,
    do not.  A dot or a prime of a higher order is refused, as a second derivative.
    '''
    if len(tokens) != 1:
        return None
    token = tokens[0]
    if token.kind == 'frac':
        names = [_differential(context.tokens(part)) for part in token.value]
        if None in names:
            return None
        return sympy.Derivative(sympy.Symbol(names[0]), sympy.Symbol(names[1])), True
    if token.kind == 'dot':
        order, name = token.value
        if order > 1:
            context.refuse('\\{}dot{{{}}} is a derivative of order {}, and desr describes '
                           'first-order systems only.'.format('d' * (order - 1), name.value,
                                                              order))
        return sympy.Derivative(sympy.Symbol(name.value), sympy.Symbol(PRIME_INDEP_VAR)), False
    if token.kind == 'name' and token.primes and context.primes == 'derivative':
        if token.primes > 1:
            raise TexParseError(
                "{}{} is a second derivative, and desr describes first-order systems only.  "
                "If the primes are part of the symbol's name, parse with "
                "primes='name'.".format(token.value, "'" * token.primes))
        return sympy.Derivative(sympy.Symbol(token.value), sympy.Symbol(PRIME_INDEP_VAR)), False
    return None


def _differential(tokens):
    '''The name in ``dx``, or ``d \\nu``: a plain ``d`` and a name, and nothing else.'''
    if len(tokens) == 1 and tokens[0].kind == 'name' and tokens[0].plain:
        head = tokens[0].head
        if head.startswith('d') and head[1:2].isalpha():
            return tokens[0].value[1:]
        return None
    if (len(tokens) == 2 and all(t.kind == 'name' for t in tokens)
            and tokens[0].plain and tokens[0].value == 'd'):
        return tokens[1].value
    return None


def _at_zero(tokens):
    '''The name in ``C(0)``, when that is the whole side, or None.'''
    shape = [(t.kind, t.value) for t in tokens]
    if (len(tokens) == 4 and tokens[0].kind == 'name'
            and shape[1:] == [('open', '('), ('number', '0'), ('close', ')')]):
        return tokens[0].value
    return None


def _refuse_stray_primes(context, allowed, lhs_text):
    '''
    Under ``primes='derivative'``, refuse every primed name except `allowed`, the bare
    left-hand side that is the derivative.  A prime anywhere else -- on the right, inside a
    fraction, under a dot, in an initial condition -- has no meaning that can be kept.
    '''
    stray = [(side, token) for side, token in context.primed if token is not allowed]
    sides = {side for side, token in stray}
    if 'rhs' in sides:
        raise TexParseError(
            "primes='derivative' found a prime on the right of {!r}, where there is no "
            "way to represent it.  Use primes='name' if the prime is part of a symbol's "
            "name.".format(context.source))
    if 'lhs' in sides:
        raise TexParseError(
            "primes='derivative' can only read a prime on a bare variable, not in "
            "{!r}.".format(lhs_text.strip()))
    if 'only' in sides:
        raise TexParseError(
            "primes='derivative' found a prime in {!r}, where it can only mean a "
            "derivative on the left of an equation.".format(context.source))


def _parse_normalised(tex, primes, subscripts_as_digits=False):
    '''
    Parse tex that :func:`_normalise_tex` has already been over.

    Returns:
        tuple: What the line states -- an equation, a derivative, an initial condition or
        an expression -- and whether a derivative in it names the variable it is taken in.
    '''
    context = _Context(tex.strip(), primes, subscripts_as_digits)
    # Remove alignment characters.  The line is not stripped, so that a space command at
    # its end, `x\ `, keeps its space.
    sides = tex.replace('&', '').split('=')
    if len(sides) > 2:
        raise TexParseError('Too many = in {}.'.format(context.source))

    if len(sides) == 1:
        tokens = context.tokens(sides[0])
        found = _derivative_of(tokens, context)
        result, names_clock = found if found else (_Parser(tokens, context).whole(), True)
        _refuse_stray_primes(context, tokens[0] if found and not names_clock else None, '')
        return result, names_clock

    context.side = 'lhs'
    lhs = context.tokens(sides[0])
    context.side = 'rhs'
    rhs = context.tokens(sides[1])

    # An initial condition, before implicit multiplication gets a chance to read `C(0)` as
    # `C*0`.  It comes back the way a derivative line does -- as the sympy object for the
    # notation, here an applied undefined function -- so that the caller classifies the
    # line by what it is rather than by where it sat.
    at_zero, other = _at_zero(lhs), _at_zero(rhs)
    if at_zero and other:
        raise TexParseError(
            '{!r} has a variable at zero on both sides, so it does not say what either '
            'of them starts at.'.format(context.source))
    if at_zero or other:
        name, value, context.side = (at_zero, rhs, 'rhs') if at_zero else (other, lhs, 'lhs')
        result = sympy.Eq(sympy.Function(name)(0), _Parser(value, context).whole())
        _refuse_stray_primes(context, None, sides[0])
        return result, True

    context.side = 'lhs'
    found = _derivative_of(lhs, context)
    left, names_clock = found if found else (_Parser(lhs, context).whole(), True)
    context.side = 'rhs'
    right = _Parser(rhs, context).whole()
    _refuse_stray_primes(context, lhs[0] if found and lhs[0].kind == 'name' else None,
                         sides[0])
    return _equation(left, right, context.source), names_clock


def _equation(lhs, rhs, tex):
    '''
    Build an equation, refusing one that has already collapsed to a boolean.

    :func:`sympy.Eq` evaluates when it can, so a line whose two sides came out identical
    is :data:`sympy.true` and not an equation at all.  Such a line says nothing about the
    system, and in practice it means the line was not read the way it was written -- a
    name against a parenthesis is multiplication here, so ``x(1) = x`` arrives as
    ``x*1 = x``.  Handing the boolean back loses the line, and the caller then asks a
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
        'multiplication -- desr has no function-valued symbols -- so `x(1)` reads as '
        '`x*1`.  An initial condition is written `x(0) = ...`, or set with '
        'ODESystem.update_initial_conditions.'.format(tex.strip(), lhs, rhs, complaint))


if __name__ == '__main__':
    import doctest
    doctest.testmod()
