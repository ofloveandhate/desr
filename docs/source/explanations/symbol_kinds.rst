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


A table of symbol kinds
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

The two empty cells go with the parameter scheme. In this scheme, every auxiliary is a
monomial in the parameters alone, so every auxiliary is itself a parameter.  Thus, all :math:`r` of them
are "normalized" away:

    >>> translator.substitutions()
    {e_0: 1, k_1: 1, k_2: kappa_1, k_m1: kappa_2, t: tau, c: nu_1, s: nu_2}
    >>> translator.translate()
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2

A system reduced with the parameter scheme discards its auxiliaries by default; hence, there are no names for them

    >>> translator.auxiliary_names()
    ()


When a translated system DOES have symbols of a kind
******************************************************

Reduction behaves differently depending on whether cells in the symbol kind table are empty.  Check out this enzyme-catalysed chain, built
from its reaction network:

    >>> enzyme = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> enzyme.parameters
    (k_0_1, k_2_3, k_4_5)
    >>> enzyme.dependents
    (e, f, x, y, z)

Not all auxiliaries are of the same kind: three are monomials in rate constants;
the fourth is a chemical species:

    >>> transl = ODETranslator(enzyme)
    >>> transl.scheme()
    ReductionScheme.GENERAL
    >>> transl.auxiliary_monomials()
    Matrix([[1/k_2_3, k_2_3/k_0_1, k_2_3/k_4_5, x]])

So the table has an occupant where Michaelis-Menten had an empty cell:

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

Telling the translation algorithm to keep every auxiliary sorts them similarly; three into the
parameters, and one into the dependents:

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
:math:`k_{23} t` is the clock times a parameter, so the reduction uses it as the clock
and names it :math:`\tau`.  The system's own :math:`t` is moved by the scaling action and is
not in the reduced system.

    >>> reduced.independent_variable
    tau
    >>> reduced.named_symbols[reduced.independent_variable]
    k_2_3*t


Parameter auxiliaries can be normalised
----------------------------------------------------------

The table is not only bookkeeping.  The three auxiliaries in the **parameter** row are
constant, so a reduction can set each to 1; In contrast, :math:`\xi_1` moves with time.

    >>> reduced = transl.translate()
    >>> reduced.auxiliary_names
    (xi_1,)
    >>> reduced.normalisations
    {k_0_1: 1, k_2_3: 1, k_4_5: 1}

**A reduced system always keeps auxiliaries that move**.  The
parameter row of the table is empty in a default-settings reduction -- not because such
auxiliaries do not arise, but because they are normalised away.

Discarding moving auxiliaries buys a smaller reduced system.  :math:`\xi_1`'s equation is the same as the
one above, and the three constant auxiliaries have left the parameters, which are now
none at all:

    >>> reduced.derivative_dict[sympy.Symbol('xi_1')]
    -nu_1*xi_1 + nu_2*nu_4*xi_1
    >>> reduced.parameters
    ()


A major difference between the two examples above is between recovering the original
system with constants (mere substitution or evaluation) and having to recover it with integrals.

:cite:`Hubert2013c` writes the auxiliary system as :math:`\frac{dx}{dt} = x \star
F(y^{W_d}) \cdot V_i` and calls it a quadrature: once the reduced system is solved,
each auxiliary follows by an integration.  The integrand is built from the logarithmic
derivatives of the original symbols.

An auxiliary that is a monomial in the parameters alone has :math:`d(\log x)/dt = 0`.
It is thus constant, and it supplies a constant of integration rather than an integral.  When
every auxiliary is of that kind -- the two empty cells above -- the whole recovery needs
only :math:`r` constants, and the reduction can normalise the auxiliaries to 1 and forget
them.  When an auxiliary is not a parameter, as with :math:`\xi_1`, it has to be integrated and the reduced
system can choose to keep or discard it.


Reading it off a figure
--------------------------

:meth:`~desr.ode_translation.ODETranslator.symbol_graph` carries both axes as separate
node attributes -- ``kind`` for the first and ``is_auxiliary`` for the second -- and
:func:`~desr.symbol_graph.draw_symbol_graph` gives each its own visual channel, so a
hatched square is an auxiliary that is a parameter and a hatched circle is one that must be
integrated.  There is a worked figure in :doc:`/examples/mm_init_cond`.

    >>> graph = transl.symbol_graph()
    >>> sorted((str(data['symbol']), data['kind'])
    ...        for _, data in graph.nodes(data=True) if data['is_auxiliary'])
    [('mu_1', 'parameter'), ('mu_2', 'parameter'), ('mu_3', 'parameter'), ('xi_1', 'dependent')]


