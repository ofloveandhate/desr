.. _names:

Naming symbols
==============

`desr` keeps every name as it is written.  A name is a symbol, and two names are two
symbols: ``x1`` and ``x_1`` are different symbols, as ``k`` and ``K`` are.  This page
describes how a name is typeset, which names a reduction makes, and what to take care
over when naming the symbols of a system.


How a name is typeset
---------------------

:meth:`~desr.ode_system.ODESystem.to_tex` writes each name so that
:meth:`~desr.ode_system.ODESystem.from_tex` reads it back as the same name.

- An underscore begins a subscript: ``x_1`` is :math:`x_1`, and ``k_25`` is
  :math:`k_{25}`.  Several underscores are several subscripts, separated by commas:
  ``k_0_1`` is :math:`k_{0,1}`, as a chemical reaction network names its rate constants.
  An ``m`` before the digits of a subscript is a minus sign, so ``k_m1`` is
  :math:`k_{-1}`; ``k_max`` is :math:`k_{max}`.
- Digits written without an underscore are part of the name.  A name whose first part --
  everything before an underscore -- ends in digits, such as ``x1``, ``totalCdc25`` or
  ``CO2``, is written upright, as a word, so that it is not mistaken for a symbol with a
  subscript.  Digits inside a name, as in ``Cdc25P``, are typeset as written.
- The name of a Greek letter is that letter: ``alpha`` is :math:`\alpha`, in a subscript
  too, ``x_alpha`` is :math:`x_\alpha`.  ``alpha1`` is a name with digits, and is written
  as the word alpha1.
- A name ending in ``_tilde``, ``_hat`` or ``_bar`` has that accent, and a name ending in
  ``prime`` has a prime: ``V_25prime`` is :math:`V_{25}'`.  After an underscore, ``prime``
  is a subscript like any other: ``x_prime`` is :math:`x_{prime}`.  Any other name is written as
  it is spelled, so ``xdot`` is the word xdot and not :math:`\dot{x}`, which would be a
  derivative.

A system with both ``x1`` and ``x_1`` has two dependent variables, and its TeX keeps them
apart:

    >>> system = ODESystem({'x1': '-k*x_1', 'x_1': 'k*x1'})
    >>> print(system.to_tex())
    \frac{dt}{dt} &= 1 \\
    \frac{d\mathrm{x1}}{dt} &= - k x_{1} \\
    \frac{dx_{1}}{dt} &= k \mathrm{x1}
    >>> ODESystem.from_tex(system.to_tex()) == system
    True


Square brackets and text in TeX
-------------------------------

:meth:`~desr.ode_system.ODESystem.from_tex` reads square brackets by what is inside them.
With an operator inside, they group, as parentheses do:

    >>> tex_to_sympy_one_line(r'k [x + y]')
    k*(x + y)

One name inside is that name: a concentration written ``[ATP]`` is the symbol ``ATP``.  It
stands apart from what is around it, so ``k[ATP]`` is the product of ``k`` and ``ATP``:

    >>> tex_to_sympy_one_line(r'k[ATP]')
    ATP*k

Several names separated by spaces could be one species or a product, and are refused.  A
name of several words is written in text mode, with ``\textrm``, ``\text`` or ``\mathrm``,
which holds one name; its spaces and its brackets are dropped:

    >>> tex_to_sympy_one_line(r'[total Cdc25]')
    Traceback (most recent call last):
        ...
    desr.tex_tools.TexParseError: '[total Cdc25]' is ambiguous: it could be the single name 'totalCdc25' or the product of 'total' and 'Cdc25'.  Write it as \textrm{total Cdc25} if a name was meant.
    >>> tex_to_sympy_one_line(r'\textrm{[total Cdc25]}')
    totalCdc25

A name in text mode stands apart from what is around it too, so ``k\textrm{ATP}`` is a
product.


Names a reduction makes
-----------------------

A reduction names the symbols it introduces with an index as a subscript, so that the
reduced equations typeset as they would be written by hand.  The parameter scheme uses
``tau`` for the rescaled time, ``nu_0, nu_1, ...`` for the dependent variables and
``kappa_0, kappa_1, ...`` for the parameters.  The general and dependent-variable schemes
follow Hubert & Labahn :cite:`Hubert2013c`, with auxiliaries ``x_0, x_1, ...`` and
invariants ``y_0, y_1, ...``.

    >>> enzyme = ODESystem(equations=['dx/dt = -k_1*x*y + k_2*y', 'dy/dt = k_1*x*y - k_2*y'])
    >>> reduced = ODETranslator(enzyme).translate()
    >>> reduced
    dtau/dtau = 1
    dnu_0/dtau = -nu_0*nu_1 + nu_1
    dnu_1/dtau = nu_0*nu_1 - nu_1
    >>> print(reduced.to_tex())
    \frac{d\tau}{d\tau} &= 1 \\
    \frac{d\nu_{0}}{d\tau} &= - \nu_{0} \nu_{1} + \nu_{1} \\
    \frac{d\nu_{1}}{d\tau} &= \nu_{0} \nu_{1} - \nu_{1}

A naming scheme gives each kind of symbol a pattern of its own, and the index follows the
pattern after an underscore:

    >>> ODETranslator(enzyme, naming_scheme={'dependents': 'u'}).translate()
    dtau/dtau = 1
    du_0/dtau = -u_0*u_1 + u_1
    du_1/dtau = u_0*u_1 - u_1


Taking care over names
----------------------

**Write the underscore for a subscript.**  ``z_1`` is typeset :math:`z_1`; ``z1`` is
typeset as the word z1.  The examples from Hubert & Labahn in this documentation are
written ``z_1`` and ``z_2``, as the paper writes them.

**Or ask for the digits as subscripts.**  A system written ``z1``, ``z2`` throughout is
typeset with subscripts by ``to_tex(digits_as_subscripts=True)``, and that TeX reads back
with ``from_tex(subscripts_as_digits=True)``, which joins a subscript of digits to the
name:

    >>> hl = ODESystem(equations=['dz1/dt = z1*(1+z1*z2)', 'dz2/dt = z2*(1/t - z1*z2)'])
    >>> print(hl.to_tex(digits_as_subscripts=True))
    \frac{dt}{dt} &= 1 \\
    \frac{dz_{1}}{dt} &= z_{1} \left(z_{1} z_{2} + 1\right) \\
    \frac{dz_{2}}{dt} &= z_{2} \left(- z_{1} z_{2} + \frac{1}{t}\right)
    >>> ODESystem.from_tex(hl.to_tex(digits_as_subscripts=True), subscripts_as_digits=True) == hl
    True

Use the two together, and only for a system whose names do not also use subscripts of
digits: with them ``x1`` and ``x_1`` are typeset alike, and the names a reduction makes,
``nu_0``, read back as ``nu0``.

**Write TeX in a raw string.**  In a Python string that is not raw, ``'\tau'`` is a tab
followed by ``au``.  :meth:`~desr.ode_system.ODESystem.from_tex` refuses a control
character that stands where a command's backslash would be, and ``r'\tau'`` is the way to
write it.

**Look a symbol up by the name it has.**  A sympy symbol is the name it was made with,
so to find a reduced symbol in a dict that `desr` returns, use its full name:

    >>> reduced.derivative_dict[sympy.Symbol('nu_0')]
    -nu_0*nu_1 + nu_1
    >>> sympy.Symbol('nu0') in reduced.derivative_dict
    False

**Leave a reduction's names to the reduction.**  A symbol that a reduction leaves
unchanged keeps its name.  If a system's own symbol has a name the reduction generates
for something else, such as a parameter called ``kappa_0``, the reduced system would use
one name for two quantities, and the reduction is refused.  A naming scheme with another
pattern is the way out:

    >>> own = ODESystem(equations=['dx/dt = a*x - a*kappa_0*x - b*x*y', 'dy/dt = b*x*y - c*y'])
    >>> ODETranslator(own).translate()
    Traceback (most recent call last):
        ...
    ValueError: The reduced system would use the name kappa_0 twice: once for a symbol the reduction leaves unchanged, which keeps its name, and once as a generated name.  Pass a naming_scheme whose patterns avoid kappa_0.
    >>> ODETranslator(own, naming_scheme={'parameters': 'theta'}).translate().parameters
    (kappa_0, theta_0)

**Give each symbol one equation.**  A second equation for the same symbol is refused,
rather than replacing the first:

    >>> ODESystem(equations=['dx/dt = -x', 'dx/dt = -2*x'])
    Traceback (most recent call last):
        ...
    ValueError: x is given two equations, dx/dt = -x and dx/dt = -2*x.

**Keep a name to letters, digits and single underscores.**  A name with any other
character, or with two underscores together, such as ``x__2``, is typeset by sympy, and
:meth:`~desr.ode_system.ODESystem.from_tex` does not read it back as the same name.
