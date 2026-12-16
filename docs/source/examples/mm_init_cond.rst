Michaelis-Menten with initial conditions and a constant
=============================================================

We derive the analysis of the Michaelis-Menten equations found in :cite:`Segel1989` in a systematic manner.



Michaelis-Menten model, two variables
-----------------------------------------

There are two chemical species :math:`E` and :math:`S`, which reversibly combine to form :math:`ES`, which decomposes into :math:`E` and :math:`P`.

.. math::
    :nowrap:

    \[
    E+S\leftrightarrow ES \rightarrow E+P
    \]

After using the law of mass action, we are able to reduce to the two-variable ODE system

.. math::
    :nowrap:

    \begin{align}
    \frac{ds}{dt} &= - k_1 e_0 s + k_1 c s + k_{-1} c \\
    \frac{dc}{dt} &= k_1 e_0 s - k_1 c s - k_{-1} c - k_2 c \\
    s(0) &= s_0, & c(0) &= 0.
    \end{align}

Both initial conditions are part of the model.



Model reduction in `desr`
-----------------------------------

First we must create the system in Python.  We start with the same system, represented in a string in TeX.

    >>> system_tex = '''\frac{ds}{dt} &= - k_1 e_0 s + k_1 c s + k_{-1} c \\\\
    ...          \frac{dc}{dt} &= k_1 e_0 s - k_1 c s - k_{-1} c - k_2 c\\\\
    ...          s(0) &= s_0\\\\
    ...          c(0) &= 0'''
    >>> system = ODESystem.from_tex(system_tex)

Define the Michaelis-Menten constant :math:`K_m := (k_{-1} + k_2)/k_1`, :cite:`murray` (6.58).

    >>> system.add_definition('K_m := (k_m1 + k_2) / k_1')

To match the analysis in Murray, we need our initial conditions.  Both of them: the
substrate starts at :math:`s_0`, and the complex starts at nothing.  Note that initial
conditions are always symbol names.

    >>> system.initial_conditions
    {s: s_0, c: c_0}

A number still carries units in a system that has not been reduced -- a zero concentration
is a concentration -- so it is recorded as the *value* of a symbol, and the symbol is what
carries the units into the scaling.  The name is inferred from the variable:

    >>> system.initial_condition_values
    {c: 0}

Reading the two together: the name for :math:`c(0)` is :math:`c_0`, and :math:`c_0` has value zero.

Choose the symbol order.  :math:`c_0` goes towards the back, which is the end that is
*kept*: the front is the end that gets scaled by, and a quantity known to be zero must not
be scaled by, lest we are required to divide by zero.

    >>> system.reorder_symbols(['s_0', 'e_0', 'k_1', 'k_2', 'k_m1', 'K_m', 'c_0', 't', 's', 'c'])

Now the exponent matrix can be read against that order: one row per symbol, in the order
just chosen; one column per monomial appearing in the system.

    >>> system.exponent_matrix()
    Matrix([
    [0, 0,  0, 0, 0, 0,  0, -1,  0,  0,  0],
    [1, 0,  0, 0, 0, 0,  1,  0,  0,  0,  0],
    [1, 1,  0, 1, 0, 0,  1,  0,  0,  1,  0],
    [0, 0,  0, 0, 1, 0,  0,  0,  0,  0,  1],
    [0, 0,  1, 0, 0, 1,  0,  0,  0, -1, -1],
    [0, 0,  0, 0, 0, 0,  0,  0,  0,  1,  0],
    [0, 0,  0, 0, 0, 0,  0,  0, -1,  0,  0],
    [1, 1,  1, 1, 1, 1,  1,  0,  0,  0,  0],
    [0, 0, -1, 1, 0, 0,  1,  1,  0,  0,  0],
    [0, 1,  1, 0, 0, 0, -1,  0,  1,  0,  0]])

Compute the reduced system by making an ``ODETranslator`` from the original system.

Reduced parameters are named :math:`\kappa_i`.  Here :math:`c` is a dependent variable
and its initial value is :math:`c_0`, which a parameter named :math:`c_0` would be hard to
read beside.

    >>> translator = ODETranslator(system, naming_scheme={'parameters': 'kappa', 'independent': 't', 'dependents': ['s','c']})

Optionally, observe some properties.  First, the scaling matrix :math:`A`:

    >>> translator.scaling_matrix
    Matrix([
    [0, 0, -1, -1, -1, 0, 0, 1, 0, 0],
    [1, 1, -1,  0,  0, 1, 1, 0, 1, 1]])

The corresponding scaling invariants:

    >>> translator.invariant_monomials()
    Matrix([[e_0/s_0, k_2/(k_1*s_0), k_m1/(k_1*s_0), K_m/s_0, c_0/s_0, k_1*s_0*t, s/s_0, c/s_0]])

These don't match those from Murray, but they are very close.   We'll recover them next.

The reduction divides by these symbols, so none of them may be zero.  :math:`c_0` is not
among them.  (The forward part of this function's name indicates this is for those that
must not be 0 when translating in the forward direction -- the reverse has another
set of symbols that must not be 0.)

    >>> translator.symbols_that_must_not_be_zero('forward')
    (s_0, k_1)

Just for curiosity, here's what we get if we translate the system at this point:

    >>> translator.translate()
    dt/dt = 1
    dc/dt = -c*kappa_2 - c*kappa_3 - c*s + kappa_1*s
    ds/dt = c*kappa_3 + c*s - kappa_1*s
    c(0) = kappa_5
    s(0) = 1
    kappa_4 := kappa_2 + kappa_3
    parameters: kappa_1, kappa_2, kappa_3, kappa_4, kappa_5
    parameter values: kappa_5 = 0

:math:`\kappa_4` is :math:`c_0/s_0`, so it is zero as well: the complex starts at nothing
in the reduced system too.

Column operations to match the canonical system
*************************************************

Returning back to the original system with initial conditions,

    >>> system
    dt/dt = 1
    ds/dt = c*k_1*s + c*k_m1 - e_0*k_1*s
    dc/dt = -c*k_1*s - c*k_2 - c*k_m1 + e_0*k_1*s
    s(0) = s_0
    c(0) = c_0
    K_m := (k_2 + k_m1)/k_1
    parameters: s_0, e_0, k_1, k_2, k_m1, K_m, c_0
    parameter values: c_0 = 0
    >>> translator = ODETranslator(system, naming_scheme={'parameters': 'kappa', 'independent': 'tau', 'dependents': ['u','v']})

Let's do some column operations on the Hermite multiplier to manipulate the invariants.

Rather than writing the column numbers in directly, ask which column holds which invariant.
The numbers are the same, and still worth knowing -- but now they are derived on the page
instead of appearing from nowhere.

    >>> clock_col = translator.column_of('k_1*s_0*t')
    >>> scale_col = translator.column_of('e_0/s_0')
    >>> concentration_col = translator.column_of('c/s_0')
    >>> clock_col, scale_col, concentration_col
    (7, 2, 9)

    >>> translator.multiplier_add_columns(clock_col, scale_col)  # Scale time by e_0 not s_0.  Default power is 1.
    >>> translator.multiplier_add_columns(concentration_col, scale_col, power=-1)  # Scale c by e_0

Optionally, see the invariants and substitutions

    >>> translator.invariant_monomials()
    Matrix([[e_0/s_0, k_2/(k_1*s_0), k_m1/(k_1*s_0), K_m/s_0, c_0/s_0, e_0*k_1*t, s/s_0, c/e_0]])

We have substitutions to make.  Note that many get normalised to :math:`1`.

    >>> translator.substitutions()
    {s_0: 1, e_0: kappa_1, k_1: 1, k_2: kappa_2, k_m1: kappa_3, K_m: kappa_4, c_0: kappa_5, t: tau/kappa_1, s: u, c: kappa_1*v}

Once we're done manipulating the multiplier, we finally translate.

    >>> reduced_system = translator.translate()
    >>> reduced_system
    dtau/dtau = 1
    du/dtau = kappa_3*v + u*v - u
    dv/dtau = -kappa_2*v/kappa_1 - kappa_3*v/kappa_1 - u*v/kappa_1 + u/kappa_1
    u(0) = 1
    v(0) = kappa_5/kappa_1
    kappa_4 := kappa_2 + kappa_3
    parameters: kappa_1, kappa_2, kappa_3, kappa_4, kappa_5
    parameter values: kappa_5 = 0

The complex is now measured in units of the enzyme, so :math:`v(0)` is a ratio of two
reduced parameters.  It is zero for any :math:`\kappa_1`, since :math:`\kappa_5` is zero.
An initial condition can be read as its expression or as its value:

    >>> reduced_system.initial_condition_values
    {u: 1, v: 0}

Reading the reduction as a graph
*************************************************

The Hermite multiplier is the weighted biadjacency matrix of a bipartite graph: the
original symbols on one side, the reduced symbols on the other, and an edge carrying the
exponent with which its source appears in its target.  So the reduction can be drawn as
well as printed, and the initial condition's value of zero can be followed through it.

    >>> graph = translator.symbol_graph()
    >>> graph.number_of_nodes(), graph.number_of_edges()
    (20, 22)

:math:`c_0` has exactly one edge.  It is positive, and it runs to a (scale-) invariant symbol rather than
to an auxiliary.  Nothing divides by :math:`c_0`, so the invariant it feeds into is simply zero.  (Note that desr reports division by zero via an exception, not demonstrated here.)

    >>> list(graph.out_edges(('original', sympy.Symbol('c_0')), data='exponent'))
    [(('original', c_0), ('reduced', kappa_5), 1)]
    >>> graph.nodes[('reduced', sympy.Symbol('kappa_5'))]['monomial']
    c_0/s_0
    >>> graph.nodes[('reduced', sympy.Symbol('kappa_5'))]['value']
    0

The symbols the reduction *does* divide by are those with an edge into an auxiliary, which
is set to 1, or a negative edge into an invariant.  Coming back is a different question
over the other set of symbols, and gets a different answer:

    >>> translator.symbols_that_must_not_be_zero('forward')
    (s_0, e_0, k_1)
    >>> translator.symbols_that_must_not_be_zero('reverse')
    (mu_1, mu_2, kappa_1)

The zero returns the way it came.  Every node says what it equals in terms of the other
side, so the reverse graph gives :math:`c_0` as a monomial in the reduced symbols, with
:math:`\kappa_4` a factor of it:

    >>> back = translator.symbol_graph(direction='reverse')
    >>> back.nodes[('original', sympy.Symbol('c_0'))]['monomial']
    kappa_5*mu_2

Drawing it is one further call --
:meth:`~desr.ode_translation.ODETranslator.draw_symbol_graph` for a figure straight from
the translator, or :func:`desr.symbol_graph.draw_symbol_graph` on a graph you already
hold.  Drawing needs :mod:`matplotlib`, which `desr` does not install --
``pip install matplotlib``.

.. plot::
    :include-source:

    import matplotlib.pyplot as plt
    from desr import ODESystem, ODETranslator

    system = ODESystem.from_tex(
        r'\frac{ds}{dt} &= - k_1 e_0 s + k_1 c s + k_{-1} c \\'
        '\n'
        r'\frac{dc}{dt} &= k_1 e_0 s - k_1 c s - k_{-1} c - k_2 c')
    system.add_definition('K_m', '(k_m1 + k_2) / k_1')
    system.update_initial_conditions(['s(0) = s_0', 'c(0) = 0'])
    system.reorder_symbols(
        ['s_0', 'e_0', 'k_1', 'k_2', 'k_m1', 'K_m', 'c_0', 't', 's', 'c'])

    translator = ODETranslator(system,
        naming_scheme={'parameters': 'kappa', 'independent': 'tau',
                       'dependents': ['u', 'v']})

    # The same two column operations the narrative makes above, so the figure is of
    # the reduction this page arrives at rather than the one desr reaches first.
    translator.multiplier_add_columns(translator.column_of('k_1*s_0*t'),
                                      translator.column_of('e_0/s_0'))
    translator.multiplier_add_columns(translator.column_of('c/s_0'),
                                      translator.column_of('e_0/s_0'), power=-1)

    figure, (going_out, coming_back) = plt.subplots(1, 2, figsize=(16, 9))
    translator.draw_symbol_graph(ax=going_out, legend=False, font_size=12)
    going_out.set_title('forward', fontsize=14)
    translator.draw_symbol_graph(direction='reverse', ax=coming_back,
                                 font_size=12)
    coming_back.set_title('reverse', fontsize=14)
    figure.tight_layout()

What the figure says about this system:

- the reduction divides by :math:`s_0`, :math:`e_0` and :math:`k_1` -- the heavy
  borders, so they must not be 0.  but it does not divide by :math:`c_0`, which is why a zero initial condition
  is allowed in :math:`c_0`;
- :math:`c_0` has a single edge, positive, into an invariant rather than an auxiliary,
  so that invariant is simply zero: :math:`\kappa_4 = c_0/s_0 = 0`;
- in the reverse translation, :math:`c_0 = \kappa_4 \mu_1`, so the zero returns the way it came;
- the two auxiliaries are hatched.  Going out they are "normalised to 1", which is how
  :math:`s_0` and :math:`k_1` are absorbed; coming back they are the two values a
  reverse translation has to be told.

The source system is on the left in both panels, and the reduced column ends the first and
begins the second at the same heights, so the round trip
:math:`c_0 \rightarrow \kappa_4 \rightarrow c_0` reads as one path across the pair, composed as the forward and reverse translations.
The shape of a node indicates symbol kind, and a heavy border marks symbols that must not be zero.

The hatched shapes are the auxiliaries.  In the forward translation they are normalised to 1, which is how :math:`s_0` and
:math:`k_1` are "absorbed".  In the reverse translation they appear in the source system as unknowns:
recovering original parameter values
requires them supplied from somewhere, which is what
:class:`desr.numerics.InsufficientKnownValues` is raised about, discussed elsewhere in the documentation.


Matching the names in the literature
*************************************************

Now we have a system, but the names of symbols don't match.  We'll do substitutions.
Murray has no name for :math:`\kappa_4`, because he sets it to zero; we'll call it :math:`\gamma` until
we do the same.

    >>> to_sub =  {'kappa_1': 'epsilon', 'kappa_2': 'L', 'kappa_3':'K-L', 'kappa_4':'K', 'kappa_5': 'gamma'}
    >>> reduced_system = reduced_system.subs(to_sub).expanded()
    >>> reduced_system
    dtau/dtau = 1
    du/dtau = K*v - L*v + u*v - u
    dv/dtau = -K*v/epsilon - u*v/epsilon + u/epsilon
    u(0) = 1
    v(0) = gamma/epsilon
    parameters: epsilon, L, K, gamma
    parameter values: gamma = 0

Murray writes three groups, not four, because he sets the initial complex to zero.
Substituting the value the system holds for :math:`\gamma` does the same, and the group
evaporates out of the system with it.  Substituting any other value is refused, since it would contradict
:math:`c(0) = 0`.

    >>> reduced_system.subs({'gamma': 0})
    dtau/dtau = 1
    du/dtau = K*v - L*v + u*v - u
    dv/dtau = -K*v/epsilon - u*v/epsilon + u/epsilon
    u(0) = 1
    v(0) = 0
    parameters: epsilon, L, K

The only step that `desr` cannot currently do is multiply :math:`\frac{dv}{d\tau}` by :math:`\epsilon`.  That has to be done by hand. Finally we have the result from :cite:`murray` (6.13).

.. math::
    :nowrap:

    \begin{align*}
    \frac{du}{d\tau} & = -u + (u+K-\lambda)v & u(0)&=1 \\
    \epsilon \frac{dv}{d\tau} &= u - (u+K)v    &  v(0)&=0.
    \end{align*}


