.. _names:


.. _default-names:

Names of symbols in translated systems
===========================================

The names a reduction gives the symbols it makes follow the two questions of this page.
Whether the scaling moves a column decides between an auxiliary and an invariant, and
whether its monomial involves a variable decides between the two kinds of each:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * -
     - in the parameters alone
     - involves a variable
   * - invariant
     - :math:`\kappa_1, \kappa_2, \ldots`
     - :math:`\nu_1, \nu_2, \ldots`
   * - auxiliary
     - :math:`\mu_1, \mu_2, \ldots`
     - :math:`\xi_1, \xi_2, \ldots`

The clock is :math:`t` while it is the system's own, and :math:`\tau` when the reduction
rescales it.  A reduced abbreviation takes its own name with ``_tilde`` added, so
``Cdk`` becomes :math:`\widetilde{Cdk}`.

**The names are the same under every reduction scheme.**  A column operation can move a
system from one scheme to another, and a name that depended on the scheme would change
for every symbol, whatever the operation did to it.  Here one operation takes a model
of a harvested population from the parameter scheme to the general one:

    >>> harvested = ODESystem.from_equations(['dx/dt = a - b*x - c*x**2'])
    >>> operated = ODETranslator(harvested)
    >>> operated.translate().named_symbols
    {kappa_1: a*c/b**2, tau: b*t, nu_1: b*x/a}
    >>> operated.multiplier_add_columns(operated.column_of('a*c/b**2'),
    ...                                 operated.column_of('b*t'))
    >>> operated.scheme()
    ReductionScheme.GENERAL
    >>> operated.translate().named_symbols
    {tau: a*c*t/b, nu_1: b*t, nu_2: b*x/a}

The operation changed what two columns are.  The parameter invariant became
:math:`a c t / b`, a rescaled time, and the reduction takes it as its clock; :math:`b t`
is no longer the clock but a variable of the reduced system.  Their names follow what
they now are.  :math:`b x / a` is untouched and is still a :math:`\nu`, but it is now
the second of them, so it is :math:`\nu_2`.

**Greek, because every one of them is a quantity of the reduced system** and none is a
quantity of the original.  The Latin letters belong to the model being reduced.  The
letter :math:`x` in particular is left alone: `desr` names the initial value of a symbol
:math:`x` as :math:`x_0`, so a reduction that called its own symbols :math:`x_i` would
clash with every model written in :math:`x` that has an initial condition.

How the names are counted
******************************

**Each kind is counted on its own, from 1**, as a paper counts and as
:cite:`Hubert2013c` count :math:`z_1, z_2`.  An index of 0 is left to initial values:
`desr` writes the value of :math:`x` at the start as :math:`x_0`, so a name a reduction
makes never meets one.  ``new_indices_start_at`` chooses another first index.

**An index is a count within a kind, not a column number.**  :math:`\nu_2` is the second
invariant that involves a variable, wherever its column sits in the multiplier.  To find
the column, which is what the ``multiplier_*`` operations take, ask for it.  Here for the
enzyme-catalysed chain of :ref:`symbol-kinds`:

    >>> chain = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> transl = ODETranslator(chain)
    >>> transl.column_of('nu_2')
    6

**A column is counted by what it is in the default reduction** -- parameter
auxiliaries normalised, the clock rescaled.  An option that keeps a column the default
reduction drops keeps the name the default reduction gives it: the auxiliaries kept by
``normalise_parameters=False`` are the :math:`\mu_i` the default reduction set to 1, and
the column kept by ``rescale_clock=False`` is the :math:`\tau` it took as its clock.  The
column taken as the clock uses up no number, and neither does an invariant that is one of
the original symbols, which keeps that symbol's name.  So the numbers have no gaps: a
reduced system with :math:`\nu_4` in it has :math:`\nu_1` to :math:`\nu_3` as well.

A column equal to :math:`t` is taken as the clock under every option.
``dz/dt = c*z**3`` has such an auxiliary,
and with ``rescale_clock=False`` too its reduced system is :math:`t`, :math:`\xi_1 = z` and
:math:`\nu_1`.

**A column operation can change the count.**  The count runs in column order, so an
operation that changes what a column is renumbers the columns of its kind that come after
it.  The harvested population above is such a case: :math:`b x / a` is untouched by the
operation, and moves from :math:`\nu_1` to :math:`\nu_2` because :math:`b t` became a
:math:`\nu` ahead of it.  An option does not do this, since it leaves the columns as they
are; only an operation on the multiplier changes them.

That is also what makes reducing a reduced system change nothing, as
:ref:`idempotent` shows.  Rebuilt from its equations, a default reduction's symbols are
each their own invariant or their own auxiliary, and a symbol's kind and its place among
its kind give it the name it already has.

**The parameter auxiliaries are the units.**  A default reduction normalises them, so they
are not symbols of the reduced system.  Every scale-invariant column is measured in them:

    >>> for row in transl.dimension_table()[:3]:
    ...     print(row['symbol'], row['monomial'], row['is_auxiliary'])
    mu_1 1/k_2_3 True
    mu_2 k_2_3/k_0_1 True
    mu_3 k_2_3/k_4_5 True

A naming scheme changes any of the names, with the keys ``parameters``, ``dependents``,
``parameter_auxiliaries``, ``auxiliaries``, ``independent`` and ``definitions``; see
:class:`~desr.ode_translation.ODETranslator`.  Two kinds counted from 1 under one pattern
would both make its first name, so a pattern given to two of them is refused:

    >>> ODETranslator(harvested, naming_scheme={'auxiliaries': 'kappa'})
    Traceback (most recent call last):
        ...
    ValueError: The naming scheme gives the pattern 'kappa' to both 'parameters' and 'auxiliaries', so both would be numbered kappa_1, kappa_2, ...  Give each its own pattern.


Naming symbols when constructing systems
=============================================

`desr` keeps every name as it is written.  A name is a symbol, and two names are two
symbols: ``x1`` and ``x_1`` are different symbols, as ``k`` and ``K`` are.  This page
describes how a name is typeset, which names a reduction makes, and what to take care
over when naming the symbols of a system.

Silviana tried to go down the road of making ``x1`` be the same as ``x_1``,
or to typeset ``x1`` into Tex using a subscript. But it was a path of madness, and
she stopped.  So now, names are literal.
But, see also ``digits_as_subscripts`` and ``subscripts_as_digits``, to
help you not get lost in a sea of underscores.

Typesetting of symbols into TeX
*******************************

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
*******************************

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


Names of reduced symbols
************************

A reduction names the symbols it introduces with an index as a subscript, so that the
reduced equations typeset as they would be written by hand.  Every scheme uses the same
names: ``tau`` for a rescaled time, ``nu_1, nu_2, ...`` for the invariants that involve a
variable, ``kappa_1, kappa_2, ...`` for those in the parameters alone, and ``xi_1, ...``
and ``mu_1, ...`` for the auxiliaries split the same way.  :ref:`default-names` says why.

    >>> enzyme = ODESystem(equations=['dx/dt = -k_1*x*y + k_2*y', 'dy/dt = k_1*x*y - k_2*y'])
    >>> reduced = ODETranslator(enzyme).translate()
    >>> reduced
    dtau/dtau = 1
    dnu_1/dtau = -nu_1*nu_2 + nu_2
    dnu_2/dtau = nu_1*nu_2 - nu_2
    >>> print(reduced.to_tex())
    \frac{d\tau}{d\tau} &= 1 \\
    \frac{d\nu_{1}}{d\tau} &= - \nu_{1} \nu_{2} + \nu_{2} \\
    \frac{d\nu_{2}}{d\tau} &= \nu_{1} \nu_{2} - \nu_{2}

A naming scheme gives each kind of symbol a pattern of its own, and the index follows the
pattern after an underscore:

    >>> ODETranslator(enzyme, naming_scheme={'dependents': 'u'}).translate()
    dtau/dtau = 1
    du_1/dtau = -u_1*u_2 + u_2
    du_2/dtau = u_1*u_2 - u_2


Advice for symbol names and parsing systems
*******************************************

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
``nu_1``, read back as ``nu1``.

**Write TeX in a raw string.**  In a Python string that is not raw, ``'\tau'`` is a tab
followed by ``au``.  :meth:`~desr.ode_system.ODESystem.from_tex` refuses a control
character that stands where a command's backslash would be, and ``r'\tau'`` is the way to
write it.

**Look a symbol up by the name it has.**  A sympy symbol is the name it was made with,
so to find a reduced symbol in a dict that `desr` returns, use its full name:

    >>> reduced.derivative_dict[sympy.Symbol('nu_1')]
    -nu_1*nu_2 + nu_2
    >>> sympy.Symbol('nu1') in reduced.derivative_dict
    False

**Leave a reduction's names to the reduction.**  A symbol that a reduction leaves
unchanged keeps its name.  If a system's own symbol has a name the reduction generates
for something else, such as a parameter called ``kappa_1``, the reduced system would use
one name for two quantities, and the reduction is refused.  A naming scheme with another
pattern is the way out:

    >>> own = ODESystem(equations=['dx/dt = a*x - a*kappa_1*x - b*x*y', 'dy/dt = b*x*y - c*y'])
    >>> ODETranslator(own).translate()
    Traceback (most recent call last):
        ...
    ValueError: The reduced system would use the name kappa_1 for two of its symbols.  A symbol the reduction leaves unchanged keeps its name, and the naming scheme gives the others theirs; pass a naming_scheme that avoids kappa_1.
    >>> ODETranslator(own, naming_scheme={'parameters': 'theta'}).translate().parameters
    (kappa_1, theta_1)

**Give each symbol one equation.**  A second equation for the same symbol is refused,
rather than replacing the first:

    >>> ODESystem(equations=['dx/dt = -x', 'dx/dt = -2*x'])
    Traceback (most recent call last):
        ...
    ValueError: x is given two equations, dx/dt = -x and dx/dt = -2*x.

**Keep a name to letters, digits and single underscores.**  A name with any other
character, or with two underscores together, such as ``x__2``, is typeset by sympy, and
:meth:`~desr.ode_system.ODESystem.from_tex` does not read it back as the same name.
