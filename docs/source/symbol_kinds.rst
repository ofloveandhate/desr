.. _symbol-kinds:

Symbol kinds in desr
===================================


Desr has adopted the name `symbol` to be able to clarify between parameter and variable,
because Silviana found the software difficult to reason and write about when everything
was just called a "variable".  Symbol.  And a symbol can have a variety of attributes.

Two questions can be asked of any symbol, and they are independent of each other:

1. **Does it get a differential equation?**  A parameter sits still, a dependent variable moves, and exactly one
   symbol is the independent variable everything is integrated against.  This one is subtle, as
   you *are* actually allowed to have constant-variables (for example, I wanted to let you
   model the catalysts in a chemical reaction network).
2. **Does the scaling move it?**  The symmetry rescales some quantities and leaves others
   alone.  The ones it leaves alone are the invariants; the ones it moves are, on the
   reduced side, the auxiliaries.

Neither answer implies the other.  Keeping them apart is what lets a reduction be
described exactly.  Running them together is what makes auxiliaries confusing.


Does the symbol evolve?
----------------------------

The symbols partition into three groups, and `desr` names the collective as well as the
parts:

    >>> system = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
    ...                                    'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
    >>> system.symbols
    (e_0, k_1, k_2, k_m1, t, c, s)
    >>> system.parameters
    (e_0, k_1, k_2, k_m1)
    >>> system.variables
    (t, c, s)
    >>> system.independent_variable
    t
    >>> system.dependents
    (c, s)

A parameter is a symbol with no equation.  A dependent is a symbol with one, **including
when that equation says zero** -- a conserved quantity is a dependent variable whose rate
happens to vanish, not a parameter.


Does the scaling move it?
----------------------------

The reduction splits the columns of the Hermite multiplier in two.  The invariants are the
monomials the scaling leaves fixed; the auxiliaries are the directions it moves along, and
there are :math:`r` of them, one per scaling symmetry.

    >>> translator = ODETranslator(system)
    >>> translator.auxiliary_monomials()
    Matrix([[1/(e_0*k_1), e_0]])
    >>> translator.invariant_monomials()
    Matrix([[k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0]])

This says nothing about whether a symbol evolves.  :math:`1/(e_0 k_1)` is moved by the
scaling and is also perfectly constant in time, because :math:`e_0` and :math:`k_1` are.

The question can be asked of an original symbol too; and there it is whether that symbol's
column of the scaling matrix is zero.  A zero column means the symbol is already
dimensionless: the scaling leaves it exactly where it is, and it survives the reduction as
itself rather than as part of some combination.

    >>> already = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K)',
    ...                                     'dp/dt = p*(q - 1)'])
    >>> untouched = ODETranslator(already)
    >>> [symbol for index, symbol in enumerate(already.symbols)
    ...  if untouched.scaling_matrix[:, index].is_zero_matrix]
    [q, r, t]
    >>> untouched.invariant_monomials()
    Matrix([[q, r, t, n/K]])

:math:`q` is added to a pure number, so the equations give it no room to be rescaled, and
the reduction cannot remove it -- it is a parameter of the reduced system for the same
reason it was dimensionless to begin with.  Most models have no such symbol, and then
every original symbol is moved by the scaling.


Thinking of it as a table
---------------------------

A symbol is a point in the product of the two, not a value of a single attribute.  Laying
the reduced symbols out on both axes shows which combinations actually occur.

For Michaelis-Menten, where the parameter scheme applies:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * -
     - moved by the scaling
     - fixed by it
   * - parameter
     - :math:`1/(e_0 k_1)`, :math:`e_0`
     - :math:`\kappa_1`, :math:`\kappa_2`
   * - dependent
     - *empty*
     - :math:`\nu_1`, :math:`\nu_2`
   * - independent
     - *empty*
     - :math:`\tau`

The two empty cells are the whole of what the parameter scheme is.  Every auxiliary is a
monomial in the parameters alone, so every auxiliary is constant, so all :math:`r` of them
can be set to 1 once and discarded:

    >>> translator.substitutions()
    {e_0: 1, k_1: 1, k_2: kappa_1, k_m1: kappa_2, t: tau, c: nu_1, s: nu_2}
    >>> translator.translate()
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2

The reduced system keeps no auxiliaries at all, which is why there are no names for them
to have:

    >>> translator.auxiliary_names()
    ()


When the cell is not empty
******************************

Fill in that cell and the reduction behaves differently.  An enzyme-catalysed chain, built
from its reaction network:

    >>> enzyme = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> enzyme.parameters
    (k_0_1, k_2_3, k_4_5)
    >>> enzyme.dependents
    (e, f, x, y, z)

Its four auxiliaries do not agree with each other.  Three are monomials in rate constants;
the fourth is a chemical species:

    >>> transl = ODETranslator(enzyme)
    >>> transl.scheme()
    ReductionScheme.GENERAL
    >>> transl.auxiliary_monomials()
    Matrix([[1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5, x]])

So the table has an occupant where Michaelis-Menten had a hole:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * -
     - moved by the scaling
     - fixed by it
   * - parameter
     - :math:`\mu_1`, :math:`\mu_2`, :math:`\mu_3`
     - *empty*
   * - dependent
     - :math:`\xi_1`
     - :math:`\nu_1 \ldots \nu_4`
   * - independent
     - *empty*
     - :math:`\tau`

and a reduction told to keep every auxiliary sorts them the same way, three into the
parameters and one into the dependents:

    >>> reduced = transl.translate_general(normalise_parameters=False)
    >>> reduced.auxiliary_names
    (mu_1, mu_2, mu_3, xi_1)
    >>> reduced.parameters
    (mu_1, mu_2, mu_3)
    >>> reduced.dependents
    (xi_1, nu_1, nu_2, nu_3, nu_4)

:math:`\xi_1` is the one with an equation, and it is the only auxiliary that has one:

    >>> reduced.derivative_dict[sympy.Symbol('xi_1')]
    -nu_1*xi_1 + nu_2*nu_4*xi_1

The independent variable's row has an occupant on the fixed side: the invariant
:math:`k_{23} t` is the clock times a parameter, so the reduction takes it as its clock
and calls it :math:`\tau`.  The system's own :math:`t` is moved by the scaling and is
not in the reduced system.

    >>> reduced.independent_variable
    tau
    >>> reduced.named_symbols[reduced.independent_variable]
    k_2_3*t


Parameter auxiliaries can be normalised
----------------------------------------------------------

The table is not only bookkeeping.  The three auxiliaries in the **parameter** row are
constant, so a reduction can set each to 1 and be done with it; :math:`\xi_1` is in the
dependent row, moves, and cannot be.  That is what a reduction does by default, so the one
above had to be asked not to:

    >>> reduced = transl.translate()
    >>> reduced.auxiliary_names
    (xi_1,)
    >>> reduced.normalisations
    {k_0_1: 1, k_2_3: 1, k_4_5: 1}

**So an auxiliary a reduced system still carries is always one that moves**, and the
parameter row of the table is always empty in a default reduction -- not because such
auxiliaries do not arise, but because they are exactly the ones that are normalised away.
Both kinds exist; only one is kept.  To see the other, ask as above.

What that buys is a smaller reduced system.  :math:`\xi_1`'s equation is the same as the
one above, and the three constant auxiliaries have left the parameters, which are now
none at all:

    >>> reduced.derivative_dict[sympy.Symbol('xi_1')]
    -nu_1*xi_1 + nu_2*nu_4*xi_1
    >>> reduced.parameters
    ()


Constant, or quadrature?
---------------------------

A major difference between the two examples above is between recovering the original
system with constants (mere substitution or evaluation) and having to recover it with integrals.

:cite:`Hubert2013c` writes the auxiliary system as :math:`\frac{dx}{dt} = x \star
F(y^{W_d}) \cdot V_i` and calls it a quadrature: once the reduced system is solved,
each auxiliary follows by one integration.  The integrand is built from the logarithmic
derivatives of the original symbols, and **a parameter contributes zero to it**, having no
derivative at all.

So an auxiliary that is a monomial in the parameters alone has :math:`d(\log x)/dt = 0`.
It is constant, and it supplies a constant of integration rather than an integral.  When
every auxiliary is of that kind -- the two empty cells above -- the whole recovery needs
only :math:`r` constants, and the reduction can normalise the auxiliaries to 1 and forget
them.  When an auxiliary is not a parameter, as with :math:`\xi_1`, it has to be integrated and the reduced
system has to carry it.

This is why the distinction is worth emphasising: it decides whether a
reduction gives back the original system for the price of :math:`r` arbitrary constants,
or for the price of some integrals.


Reading it off a figure
--------------------------

:meth:`~desr.ode_translation.ODETranslator.symbol_graph` carries both axes as separate
node attributes -- ``kind`` for the first and ``auxiliary`` for the second -- and
:func:`~desr.symbol_graph.draw_symbol_graph` gives each its own visual channel, so a
hatched square is an auxiliary that is a parameter and a hatched circle is one that must be
integrated.  There is a worked figure in :doc:`examples/mm_init_cond`.

    >>> graph = transl.symbol_graph()
    >>> sorted((str(data['symbol']), data['kind'])
    ...        for _, data in graph.nodes(data=True) if data['auxiliary'])
    [('mu_1', 'parameter'), ('mu_2', 'parameter'), ('mu_3', 'parameter'), ('xi_1', 'dependent')]


.. _default-names:

The names a reduction gives
-----------------------------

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
the column, which is what the ``multiplier_*`` operations take, ask for it:

    >>> transl.column_of('nu_2')
    6

**A column is counted by the role it has in the default reduction** -- parameter
auxiliaries normalised, the clock rescaled.  An option that keeps a column the default
reduction drops keeps the name the default reduction gives it: the auxiliaries kept by
``normalise_parameters=False`` are the :math:`\mu_i` the default reduction set to 1, and
the column kept by ``rescale_clock=False`` is the :math:`\tau` it took as its clock.  The
column taken as the clock uses up no number, and neither does an invariant that is one of
the original symbols, which keeps that symbol's name.  So the numbers have no gaps: a
reduced system with :math:`\nu_4` in it has :math:`\nu_1` to :math:`\nu_3` as well.

One case takes a new name.  When the clock column is :math:`t` itself, the default
reduction calls it :math:`t`, and an option that keeps it beside the clock cannot: it takes
the next number of its kind.  ``dz/dt = c*z**3`` has such an auxiliary, and kept by
``rescale_clock=False`` it is :math:`\xi_2`, after :math:`\xi_1 = z`.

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
are not symbols of the reduced system, but they are what every value is measured in:

    >>> for row in transl.unit_table()[:3]:
    ...     print(row['symbol'], row['denotes'], row['role'])
    mu_1 1/k_2_3 unit
    mu_2 k_2_3/k_0_1 unit
    mu_3 k_2_3/k_4_5 unit

A naming scheme changes any of the names, with the keys ``parameters``, ``dependents``,
``parameter_auxiliaries``, ``auxiliaries``, ``independent`` and ``definitions``; see
:class:`~desr.ode_translation.ODETranslator`.  Two kinds counted from 1 under one pattern
would both make its first name, so a pattern given to two of them is refused:

    >>> ODETranslator(system, naming_scheme={'auxiliaries': 'kappa'})
    Traceback (most recent call last):
        ...
    ValueError: The naming scheme gives the pattern 'kappa' to both 'parameters' and 'auxiliaries', so both would be numbered kappa_1, kappa_2, ...  Give each its own pattern.
