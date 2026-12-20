Recovering auxiliaries by quadrature
====================================

One reason to do a scaling symmetry reduction is to produce a system with fewer symbols.  An application that solves a system thousands of times -- fitting parameters, say -- wants the smallest system it can get, and
:meth:`~desr.ode_translation.ODETranslator.translate_general` offers
``include_auxiliaries=False`` for exactly that: it returns the invariants and reduced equations, and throws
auxiliaries away.

This page discusses this reduction, and how to get the original system back afterwards.


What are auxiliaries?
------------------------------------

The general reduction produces two blocks of equations: invariants :math:`\nu`, which are
what the reduction is for, and the auxiliaries :math:`\xi`.  :cite:`Hubert2013c` write
them :math:`y` and :math:`x`.

Dropping the :math:`\xi` block is only legitimate if
the :math:`\nu` block does not depend on it.
Fortunately, it does not.  Every auxiliary satisfies an equation of the form

.. math::
    :nowrap:

    \begin{align}
    \frac{d\xi_j}{dt} &= \xi_j \, H_j
    \end{align}

where :math:`H_j` involves the invariants and the independent variable but never the
auxiliaries themselves.  The auxiliaries are therefore a *quadrature* alongside the
invariants.  A reduced system can be written without them.
So, solving the :math:`\nu` equations without the :math:`\xi` loses nothing that
cannot be recomputed.


Example
-----------------------------------------

Check out Example 6.6 of :cite:`Hubert2013c` (starts at the very bottom of page 503).  The system is originally given as

.. math::
    :nowrap:

    \begin{align}
    t \frac{dz_1}{dt} &= z_1 \left(-\frac{2}{3} + \frac{1}{3} z_1^5 z_2 \right) \\
    t \frac{dz_2}{dt} &= z_2 \left( \frac{10}{3} - \frac{2}{3} z_1^5 z_2 + \frac{z_1^2 z_2}{t} \right)
    \end{align}

But desr expects only the formal name of the derivative on the left hand side:

.. math::
    :nowrap:

    \begin{align}
    \frac{dz_1}{dt} &= \frac{z_1}{t} \left(-\frac{2}{3} + \frac{1}{3} z_1^5 z_2 \right) \\
    \frac{dz_2}{dt} &= \frac{z_2}{t} \left( \frac{10}{3} - \frac{2}{3} z_1^5 z_2 + \frac{z_1^2 z_2}{t} \right)
    \end{align}

Build the system in Python with desr.  I'll use the ``from_equations`` form, this time, which expects sympy-compatible strings.

    >>> import numpy as np
    >>> from scipy.integrate import solve_ivp

    >>> eq1 = 'dz_1/dt = z_1/t * (-2/3 + 1/3 *z_1**5 *z_2 )'
    >>> eq2 = 'dz_2/dt = z_2/t * ( 10/3 - 2/3 *z_1**5 *z_2 + z_1**2*z_2/t )'
    >>> eqns = [eq1, eq2]
    >>> system = ODESystem.from_equations(eqns)
    >>> system.reorder_symbols(['t', 'z_1', 'z_2'])

And nondimensionalise.

    >>> translator = ODETranslator(system)
    >>> translator.invariant_monomials()
    Matrix([[t*z_1**3, z_1**2*z_2/t]])
    >>> translator.auxiliary_monomials()
    Matrix([[t*z_1**2]])

Hubert-Labahn has :math:`y_1 = t z_1^3`, :math:`y_2 = z_1^2 z_2 / t` and the auxiliary
:math:`t z_1^2`, which is what desr computes, so everything below can be compared with
p. 504 directly.  Any other choice of basis would be a product of integer powers of these,
and equally valid; :meth:`~desr.ode_translation.ODETranslator.multiplier_add_columns` is how
one moves between such choices.

Reducing the usual way keeps the auxiliary :math:`\xi_1` as a variable of the reduced
system, and gives exactly HL's equations (6.6) for their :math:`x`, :math:`y_1` and
:math:`y_2`, which desr calls :math:`\xi_1`, :math:`\nu_1` and :math:`\nu_2`:

    >>> translator.translate_general()
    dt/dt = 1
    dxi_1/dt = xi_1*(2*nu_1*nu_2/3 - 1/3)/t
    dnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t
    dnu_2/dt = nu_2*(nu_2 + 1)/t

Notably for this page's teaching mission, :math:`\xi_1` appears nowhere but in its own equation -- it's an auxiliary.
Asking for the invariants alone drops it, leaving one fewer equation to integrate:

    >>> reduced_system = translator.translate_general(include_auxiliaries=False)
    >>> reduced_system
    dt/dt = 1
    dnu_1/dt = nu_1*(nu_1*nu_2 - 1)/t
    dnu_2/dt = nu_2*(nu_2 + 1)/t


Construct a ``NumericTranslator``
------------------------------------

:class:`~desr.numerics.NumericTranslator` is happy to work with a reduction with its auxiliaries
dropped.

    >>> numeric_translation = reduced_system.numeric_translator()
    >>> numeric_translation.scheme
    ReductionScheme.GENERAL
    >>> numeric_translation.carries_auxiliaries
    False
    >>> numeric_translation.r
    1

It can still say what the dropped equation was.  This is the :math:`H_j` from above,
and it mentions :math:`\nu_1`, :math:`\nu_2` and :math:`t` -- but no :math:`\xi`.

    >>> numeric_translation.auxiliary_growth_rates()
    [(2*nu_1*nu_2 - 1)/(3*t)]
    >>> numeric_translation.auxiliaries_are_constant
    False

Because such auxiliaries are not constant, they will have to be integrated.

An auxiliary that *is* constant -- a monomial in the original parameters alone -- never
reaches this stage.  A reduction normalises those to 1, which is a choice of units rather
than an assumption, so **every auxiliary a reduced system still carries is one that moves**
and so one that has to be integrated.  A reduction whose auxiliaries are *all* constant
therefore carries none at all, which is the parameter reduction scheme; this system is the
other extreme, with one auxiliary and nothing to normalise.  In between, a reduction can
normalise some and integrate the rest -- see
:meth:`~desr.ode_translation.ODETranslator.parameter_auxiliaries` and
:attr:`~desr.ode_system.ODESystem.normalisations`.


Exact solution
--------------------------

Hubert and Labahn solve the reduced system in closed form (p. 504).  In their notation,
with their :math:`\ln(t - c_1)` written as :math:`\ln(c_1 - t)` -- the same derivative,
and real for the constants used below --

.. math::
    :nowrap:

    \begin{align}
    x &= \frac{c_3}{t^{1/3} \, L^{2/3}}, \qquad
    y_1 = \frac{c_1}{t \, L}, \qquad
    y_2 = \frac{t}{c_1 - t}, \qquad
    L = \ln(c_1 - t) - \ln t + c_2 .
    \end{align}

Write these down and check that they satisfy the system desr produced, which is the most
direct confirmation that the two reductions are the same.

    >>> t, z_1, z_2 = system.symbols
    >>> y0, y1 = numeric_translation.invariant_names
    >>> with_aux = translator.translate_general()
    >>> x0 = with_aux.symbols[1]
    >>> c1, c2, c3 = sympy.symbols('c1 c2 c3')
    >>> L = sympy.log(c1 - t) - sympy.log(t) + c2
    >>> exact = {x0: c3 / (t**sympy.Rational(1, 3) * L**sympy.Rational(2, 3)),
    ...          y0: c1 / (t * L),
    ...          y1: t / (c1 - t)}
    >>> [sympy.simplify(sympy.diff(exact[v], t) - with_aux.derivative_dict[v].subs(exact)) == 0
    ...  for v in (x0, y0, y1)]
    [True, True, True]

Fix the constants by the starting point we will use, :math:`t = 1`, :math:`z_1 = 0.5`,
:math:`z_2 = 0.2`, whose reduced values are

    >>> initial_conditions = numeric_translation.forward({t: 1.0, z_1: 0.5, z_2: 0.2})
    >>> [float(initial_conditions[y]) for y in (y0, y1)]
    [0.125, 0.05]

and whose auxiliary is :math:`t z_1^2 = 0.25`.

    >>> constants = sympy.solve([exact[y1].subs(t, 1) - sympy.Rational(1, 20),
    ...                          exact[y0].subs(t, 1) - sympy.Rational(1, 8),
    ...                          exact[x0].subs(t, 1) - sympy.Rational(1, 4)],
    ...                         [c1, c2, c3], dict=True)[0]
    >>> constants
    {c1: 21, c2: 168 - log(20), c3: 21**(2/3)}

    >>> y0_exact = sympy.lambdify(t, exact[y0].subs(constants), modules='numpy')
    >>> y1_exact = sympy.lambdify(t, exact[y1].subs(constants), modules='numpy')

We do note that we cannot start time at :math:`t = 0`, because of the division by :math:`t` in the differential equations.  It is also why an initial condition does not always carry over to a general-scheme reduction: a reduced variable that involves :math:`t` together with a dependent variable has no value at :math:`t = 0` that depends on the initial condition, and :meth:`~desr.ode_translation.ODETranslator.translate_general` refuses such a case.

Solving the reduced system
--------------------------

Solve the two-equation system numerically.  We use sympy to turn the symbolic differential equations into numpy callables, so that scipy can integrate.

    >>> def as_function(a_system):
    ...     variables = list(a_system.dependents)
    ...     rhs = [a_system.derivative_dict[x] for x in variables]
    ...     return sympy.lambdify([a_system.indep_var, variables], rhs, modules='numpy')

Do the integration.

    >>> times = np.linspace(1.0, 2.0, 200)
    >>> solution = solve_ivp(as_function(reduced_system), (1.0, 2.0),
    ...                      [float(initial_conditions[y0]), float(initial_conditions[y1])],
    ...                      t_eval=times, rtol=1e-11, atol=1e-13, dense_output=True)


The numerical solution is very close to the exact:

    >>> bool(np.max(np.abs(solution.y[0] - y0_exact(times))) < 1e-9)
    True
    >>> bool(np.max(np.abs(solution.y[1] - y1_exact(times))) < 1e-9)
    True

Huzzah.

Reverse translation
---------------------

Translating a series back to original variables needs the auxiliary at its first sample, from which the auxiliary's own
differential equation carries it forward.  For a system with parameters, the known values that fix it
would be those parameter values.  This particular system has none -- its variables are :math:`t`, :math:`z_1` and
:math:`z_2`, and that is all -- so the only thing we can know is a *point* value: where the
solution started.

A point value of a dependent variable is not something a series can be told directly.  The
series already says how :math:`z_1` varies, so a single number for it mixes two different
kinds of statement, and :meth:`~desr.numerics.NumericTranslator.reverse` says so.

    >>> reduced_values = {reduced_system.indep_var: solution.t,
    ...                   y0: solution.y[0], y1: solution.y[1]}
    >>> numeric_translation.reverse(reduced_values, known_values={z_1: 0.5})
    Traceback (most recent call last):
        ...
    ValueError: z_1 is a function of time, but a series is being translated, and the series already says how z_1 varies.  A single value for it mixes point translation with series translation.  To use a value of it at one point, compute the auxiliaries there with auxiliaries_from() and pass them as auxiliaries=.

So reverse translation of a system like this is done in two steps.

First, at the one point where :math:`z_1 = 0.5` is known -- the start, whose reduced values are the
scalars in ``initial_conditions`` -- determine the auxiliary:

    >>> at_start = numeric_translation.auxiliaries_from(initial_conditions, known_values={z_1: 0.5})
    >>> [round(float(x), 6) for x in at_start]
    [0.25]

That value is :math:`t z_1^2` at :math:`t = 1`, as it should be.  Hand it to
:meth:`~desr.numerics.NumericTranslator.reverse`, which integrates it
along the solution.  (Passing the solver's dense output lets that integration evaluate the
invariants wherever it likes.)

    >>> recovered = numeric_translation.reverse(reduced_values, auxiliaries=at_start,
    ...                             invariants_at=solution.sol)

Desr's symbolic
:meth:`~desr.ode_translation.ODETranslator.reverse_translate_general` rebuilds :math:`z_1` and :math:`z_2` from :math:`\xi_1`, :math:`\nu_1` and
:math:`\nu_2`, then rescales time by a constant that the arbitrary :math:`c_i` leave free --
here :math:`c_3^3 / c_1^2`.  With the constants fixed by our starting point that factor is
exactly :math:`1`.

    >>> sympy.simplify(constants[c3]**3 / constants[c1]**2)
    1
    >>> z1_exact, z2_exact = translator.reverse_translate_general(
    ...     (t, exact[x0], exact[y0], exact[y1]))
    >>> z1_exact = sympy.lambdify(t, z1_exact.subs(constants), modules='numpy')
    >>> z2_exact = sympy.lambdify(t, z2_exact.subs(constants), modules='numpy')
    >>> [round(float(f(1.0)), 12) for f in (z1_exact, z2_exact)]
    [0.5, 0.2]

Internally the integration is done on :math:`\log |\xi_j|`, where the equation
:math:`d\xi_j/dt = \xi_j H_j` is exactly linear.  The auxiliaries are monomials and can span a
wide range of magnitudes, which logarithms handle comfortably.  Their sign cannot change,
since :math:`\xi_j = 0` is invariant, so it is read once from the starting value and only the
magnitude is integrated.


Visualisation
-------------------------

Plotting the numerical results:

.. plot:: examples/scripts/quadrature_recovery.py

The left panel depicts the numerical solution of the nondimensionalised system, sans auxiliaries.
The middle panel depicts the auxiliary, obtained by quadrature.  This curve is what
:meth:`~desr.numerics.NumericTranslator.recover_auxiliaries` produces by integrating their
equations along the invariants.  The circles are this example's exact values.

The right-hand panel is each original variable, obtained from reverse translation.


When is this necessary?
----------------------------------

The quadrature above is needed only when the general reduction scheme was needed and auxiliaries were omitted when computing the reduced system.  Auxiliaries only appear when the
scaling acts on the dependent variables.
