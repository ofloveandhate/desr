.. _symbol-kinds:

Symbols: kind, role and auxiliary
===================================


Desr has adopted the name `symbol` to be able to clarify between parameter and variable,
because Silviana found the software difficult to reason and write about when everything
was just called a "variable".  Symbol.  And a symbol can have a variety of attributes.

Three of them are about what the symbol is.  Each is relative to something different:

**Kind** is relative to a system.  A symbol is a parameter, the independent variable, or a
dependent variable, by what the system states about it.

**Role** is relative to a scaling.  A symbol, or a monomial, is *scaled* when the scaling
moves it and *scale-invariant* when it leaves it alone.

**Being an auxiliary** is relative to a reduction.  The auxiliaries are the reduction's
first :math:`r` coordinates: the directions it removes, one per scaling symmetry.

None of the three implies another.  :meth:`~desr.ode_system.ODESystem.symbol_table` gives
each its own column.


Kind: does the symbol have an equation?
-------------------------------------------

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
    >>> system.symbol_kinds
    {e_0: 'parameter', k_1: 'parameter', k_2: 'parameter', k_m1: 'parameter', t: 'independent', c: 'dependent', s: 'dependent'}

A parameter is a symbol with no equation.  A dependent is a symbol with one, **including
when that equation says zero**.  You *are* allowed to have a dependent whose rate is zero:
I wanted to let you model the catalysts in a chemical reaction network.  The table says
which dependents have rate zero.  For a parameter it says :const:`None`, since a parameter
has no rate at all:

    >>> catalysed = ODESystem.from_equations(['dx/dt = a*x - b*w', 'dw/dt = 0'])
    >>> catalysed.rate_zero_dependents
    (w,)
    >>> [(str(row['symbol']), row['is_rate_zero']) for row in catalysed.symbol_table()]
    [('a', None), ('b', None), ('t', False), ('w', True), ('x', False)]


Role: does the scaling move it?
----------------------------------

On a system that is not a reduction, the scaling is the system's own maximal one.  A
symbol is scale-invariant when its column of the scaling matrix is zero.  In
Michaelis-Menten every symbol is scaled:

    >>> system.scaled_symbols
    (e_0, k_1, k_2, k_m1, t, c, s)
    >>> system.scale_invariant_symbols
    ()

Most models have no scale-invariant symbol.  Here is one that has three:

    >>> already = ODESystem.from_equations(['dn/dt = r*n*(1 - n/K)',
    ...                                     'dp/dt = p*(q - 1)'])
    >>> already.scale_invariant_symbols
    (q, r, t)
    >>> ODETranslator(already).invariant_monomials()
    Matrix([[q, r, t, n/K]])

:math:`q` is added to a pure number, so the equations give it no room to be rescaled.  The
reduction cannot remove it.  It is a parameter of the reduced system for the same reason
it was scale-invariant to begin with.

A role says nothing about a kind.  :math:`1/(e_0 k_1)` is scaled, and it is constant in
time, because :math:`e_0` and :math:`k_1` are.


Auxiliary: is it one of the reduction's units?
------------------------------------------------

A reduction writes the system in new coordinates, one per column of the Hermite multiplier
:math:`V`.  The first :math:`r` columns are the auxiliaries.  The rest are the
scale-invariant monomials:

    >>> translator = ODETranslator(system)
    >>> translator.auxiliary_monomials()
    Matrix([[1/(e_0*k_1), e_0]])
    >>> translator.invariant_monomials()
    Matrix([[k_2/(e_0*k_1), k_m1/(e_0*k_1), e_0*k_1*t, c/e_0, s/e_0]])

Every auxiliary is scaled.  If :math:`A` is the scaling matrix, :math:`A V = [H \; 0]`,
with :math:`H` square and nonsingular, so no auxiliary column is sent to zero.  A scaled
symbol need not be an auxiliary, though.  Hubert & Labahn 6.6's general reduction keeps its
own clock :math:`t`.  The reduction's scaling moves :math:`t`, and :math:`t` is not one of
its columns:

    >>> hl66 = ODESystem.from_equations(['dz_1/dt = z_1*(z_1**5*z_2 - 2)/(3*t)',
    ...                                  'dz_2/dt = z_2*(10 - 2*z_1**5*z_2 + 3*z_1**2*z_2/t )/(3*t)'])
    >>> clock = ODETranslator(hl66).translate().symbol_table()[0]
    >>> clock['symbol'], clock['is_scale_invariant'], clock['is_auxiliary']
    (t, False, False)

An auxiliary is a parameter or a dependent like any other symbol.  The enzyme-catalysed
chain shows both.  Three of its auxiliaries are monomials in rate constants.  The fourth is
a chemical species:

    >>> enzyme = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> transl = ODETranslator(enzyme)
    >>> transl.scheme()
    ReductionScheme.GENERAL
    >>> transl.auxiliary_monomials()
    Matrix([[1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5, x]])
    >>> transl.auxiliary_kinds()
    {mu_1: 'parameter', mu_2: 'parameter', mu_3: 'parameter', xi_1: 'dependent'}


The symbol table
-------------------

:meth:`~desr.ode_system.ODESystem.symbol_table` gives one row per symbol, with a column for
each thing known about it.  Here are five of its columns for the enzyme chain, reduced
with every auxiliary kept:

    >>> reduced = transl.translate_general(normalise_parameters=False)
    >>> line = '{:<7} {:<14} {:<12} {!s:<18} {!s:<12} {}'
    >>> def print_table(system):
    ...     print(line.format('symbol', 'monomial', 'kind', 'is_scale_invariant',
    ...                       'is_auxiliary', 'dimension'))
    ...     for row in system.symbol_table():
    ...         kind = system.symbol_kinds[row['symbol']]
    ...         print(line.format(str(row['symbol']), str(row['monomial']), kind,
    ...                           row['is_scale_invariant'], row['is_auxiliary'],
    ...                           row['dimension']))
    >>> print_table(reduced)
    symbol  monomial       kind         is_scale_invariant is_auxiliary dimension
    tau     k_2_3*t        independent  True               False        1
    mu_1    1/k_2_3        parameter    False              True         [t]
    mu_2    k_2_3/k_0_1    parameter    False              True         [e]
    mu_3    k_2_3/k_4_5    parameter    False              True         [f]
    xi_1    x              dependent    False              True         [x]
    nu_1    e*k_0_1/k_2_3  dependent    True               False        1
    nu_2    f*k_4_5/k_2_3  dependent    True               False        1
    nu_3    y/x            dependent    True               False        1
    nu_4    z/x            dependent    True               False        1

The table also has ``is_parameter``, ``is_independent``, ``is_dependent``,
``is_rate_zero``, ``value``, ``initial_value``, ``initial_value_of`` and ``definition``.
A true-or-false column is named ``is_``.  Every row has the same keys in the same order, so
``pandas.DataFrame(reduced.symbol_table())`` takes it as it is.

The partitions are rules the table satisfies:

- every row has exactly one kind;
- an auxiliary is never scale-invariant;
- ``is_rate_zero`` is :const:`None` exactly for the parameters;
- ``dimension`` is 1 exactly when the symbol is scale-invariant.


Which combinations occur
---------------------------

Laying the coordinates of a reduction out by kind and role shows which combinations occur.
For Michaelis-Menten, where the parameter scheme applies:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * -
     - scaled
     - scale-invariant
   * - parameter
     - :math:`1/(e_0 k_1)`, :math:`e_0`
     - :math:`\kappa_1`, :math:`\kappa_2`
   * - dependent
     - *empty*
     - :math:`\nu_1`, :math:`\nu_2`
   * - independent
     - *empty*
     - :math:`\tau`

The two empty cells go with the parameter scheme.  In this scheme every auxiliary is a
monomial in the parameters alone, so every auxiliary is a parameter.  All :math:`r` of
them are normalised away:

    >>> translator.substitutions()
    {e_0: 1, k_1: 1, k_2: kappa_1, k_m1: kappa_2, t: tau, c: nu_1, s: nu_2}
    >>> translator.translate()
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2

A system reduced with the parameter scheme discards its auxiliaries by default, so there
are no names for them:

    >>> translator.auxiliary_names()
    ()

The enzyme chain fills a cell Michaelis-Menten leaves empty:

.. list-table::
   :header-rows: 1
   :widths: 24 38 38

   * -
     - scaled
     - scale-invariant
   * - parameter
     - :math:`\mu_1`, :math:`\mu_2`, :math:`\mu_3`
     - *empty*
   * - dependent
     - :math:`\xi_1`
     - :math:`\nu_1 \ldots \nu_4`
   * - independent
     - *empty*
     - :math:`\tau`

:math:`\xi_1` is the one auxiliary with an equation:

    >>> reduced.derivative_dict[sympy.Symbol('xi_1')]
    -nu_1*xi_1 + nu_2*nu_4*xi_1

The independent variable's row has an occupant on the scale-invariant side.  The
invariant :math:`k_{23} t` is the clock times a parameter, so the reduction uses it as the
clock and names it :math:`\tau`.  The system's own :math:`t` is scaled and is not in the
reduced system.

    >>> reduced.independent_variable
    tau
    >>> reduced.named_symbols[reduced.independent_variable]
    k_2_3*t


Parameter auxiliaries can be normalised
----------------------------------------------------------

The three auxiliaries in the **parameter** row are constant, so a reduction can set each
to 1.  :math:`\xi_1` moves with time.

    >>> reduced = transl.translate()
    >>> reduced.auxiliary_names
    (xi_1,)
    >>> reduced.normalisations
    {k_0_1: 1, k_2_3: 1, k_4_5: 1}

**A default reduction keeps the auxiliaries that move.**  The parameter row of the table is
empty in a default reduction.  Such auxiliaries arise, and they are normalised away.

Normalising buys a smaller reduced system.  :math:`\xi_1`'s equation is the same as above.
The three constant auxiliaries have left the parameters, which are now none at all:

    >>> reduced.derivative_dict[sympy.Symbol('xi_1')]
    -nu_1*xi_1 + nu_2*nu_4*xi_1
    >>> reduced.parameters
    ()

The difference between the two examples is between recovering the original system with
constants, by substitution, and recovering it with integrals.

:cite:`Hubert2013c` writes the auxiliary system as :math:`\frac{dx}{dt} = x \star
F(y^{W_d}) \cdot V_i` and calls it a quadrature: once the reduced system is solved,
each auxiliary follows by an integration.  The integrand is built from the logarithmic
derivatives of the original symbols.

An auxiliary that is a monomial in the parameters alone has :math:`d(\log x)/dt = 0`.
It is constant.  It supplies a constant of integration, not an integral.  When every
auxiliary is of that kind, as in the two empty cells above, the whole recovery needs only
:math:`r` constants.  The reduction can then normalise the auxiliaries to 1 and forget
them.  When an auxiliary is not a parameter, as with :math:`\xi_1`, it has to be
integrated.  The reduced system can keep it or discard it.


Against which scaling
------------------------

A reduced symbol's role is relative to the scaling the reduction used.  It is not relative
to the reduced system's own scaling.  The reduced system records that scaling as
:attr:`~desr.ode_system.ODESystem.reduction_scaling_matrix`, over the original symbols.
The table measures each symbol's monomial against it.  Its dimension is measured the same
way.

A reduced system has three scaling matrices within reach.  Each answers a different
question:

- ``reduced.reduction_scaling_matrix``: the scaling the reduction used, over the original
  symbols.  Its number of rows is the reduction's :math:`r`.
- ``reduced.maximal_scaling_matrix()``: the reduced system's own symmetries, over its own
  symbols.  :attr:`~desr.ode_system.ODESystem.num_scaling_symmetries` counts its rows.
- ``reduced.original_system.maximal_scaling_matrix()``: the original's symmetries.  It
  equals the first unless the translator was given a scaling of its own.

Hubert & Labahn 6.6's reduction removed one scaling.  The reduced system has two of its
own: :math:`t` alone and :math:`\xi_1` alone each scale it.

    >>> reduced_66 = ODETranslator(hl66).translate()
    >>> reduced_66.reduction_scaling_matrix.rows, reduced_66.num_scaling_symmetries
    (1, 2)

The first and third differ when a translator is given part of a system's scaling.
Michaelis-Menten reduced by its concentration scaling alone keeps :math:`k_2`,
:math:`k_{m1}` and :math:`t` as they were.  That scaling leaves them alone.  The
original's maximal scaling does not, since they carry time:

    >>> concentration = system.maximal_scaling_matrix()[1:, :]
    >>> partial = ODETranslator(system, scaling_matrix=concentration).translate()
    >>> partial.reduction_scaling_matrix
    Matrix([[1, -1, 0, 0, 0, 1, 1]])
    >>> partial.scale_invariant_symbols
    (k_2, k_m1, kappa_1, t, nu_1, nu_2)
    >>> system.scaled_symbols
    (e_0, k_1, k_2, k_m1, t, c, s)

Under part of a scaling, the dimensions are in desr's structural names, even where
dimensions were declared with :meth:`~desr.ode_system.ODESystem.set_dimension`.  A declared
name names a direction of the whole scaling.  The part may not have that direction: a
declaration :math:`[t] = \mathrm{time}` cannot hold under a scaling that leaves :math:`t`
alone.


Reading it off a figure
--------------------------

:meth:`~desr.ode_translation.ODETranslator.symbol_graph` carries kind and being an
auxiliary as separate node attributes, ``kind`` and ``is_auxiliary``.
:func:`~desr.symbol_graph.draw_symbol_graph` gives each its own visual channel.  A hatched
square is an auxiliary that is a parameter.  A hatched circle is one that must be
integrated.  There is a worked figure in :doc:`/examples/mm_init_cond`.

    >>> graph = transl.symbol_graph()
    >>> sorted((str(data['symbol']), data['kind'])
    ...        for _, data in graph.nodes(data=True) if data['is_auxiliary'])
    [('mu_1', 'parameter'), ('mu_2', 'parameter'), ('mu_3', 'parameter'), ('xi_1', 'dependent')]
