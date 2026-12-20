Extending invariants in four-variable Michaelis-Menten
=======================================================

Raw Michaelis-Menten Equation Analysis
---------------------------------------

We perform an example analysis of the Michaelis-Menten equations :cite:`Segel1989`:

.. math::
    :nowrap:

    \begin{align}
    \frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\
    \frac{dS}{dt} &= - k_1 E S + k_{-1} C \\
    \frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\
    \frac{dP}{dt} &= k_2 C
    \end{align}

First we initiate the system from LaTeX and find the maximal scaling matrix such that the system is invariant.
Note that negative subscripts are turned into 'm' so that they comply with :py:mod:`sympy`. The 'm's are turned back into
negatives when printing to LaTeX using :mod:`desr.tex_tools`.

    >>> import sympy
    >>> from desr import ODESystem, ODETranslator, scale_action
    >>> system_tex = '''\frac{dE}{dt} &= - k_1 E S + k_{-1} C + k_2 C \\\\
    ...                 \frac{dS}{dt} &= - k_1 E S + k_{-1} C \\\\
    ...                 \frac{dC}{dt} &= k_1 E S - k_{-1} C - k_2 C \\\\
    ...                 \frac{dP}{dt} &= k_2 C'''
    >>> original_system = ODESystem.from_tex(system_tex)
    >>> original_system.symbols
    (k_1, k_2, k_m1, t, C, E, P, S)
    >>> max_scal1 = ODETranslator(original_system, naming_scheme={'parameters': 'c', 'independent': 't', 'dependents': ['C','E','P','S']})
    >>> print('Variable order: ', max_scal1.symbols_domain)
    Variable order:  (k_1, k_2, k_m1, t, C, E, P, S)
    >>> print(f'Scaling Matrix:\n{max_scal1.scaling_matrix.__repr__()}')
    Scaling Matrix:
    Matrix([
    [-1, -1, -1, 1, 0, 0, 0, 0],
    [-1,  0,  0, 0, 1, 1, 1, 1]])

Inspect the scaling invariants:

    >>> print('Invariants: ', max_scal1.invariant_monomials())
    Invariants:  Matrix([[k_m1/k_2, k_2*t, C*k_1/k_2, E*k_1/k_2, P*k_1/k_2, S*k_1/k_2]])

Finding the reduced system is also easy.
Since the Hermite multiplier and inverse are compatible with the simplest parameter reduction scheme,
:meth:`~desr.ode_translation.ODETranslator.translate` will automatically perform this reduction.

    >>> print(f'Reduced system:\n{max_scal1.translate()}')
    Reduced system:
    dt/dt = 1
    dC/dt = -C*c_1 - C + E*S
    dE/dt = C*c_1 + C - E*S
    dP/dt = C
    dS/dt = C*c_1 - E*S
    parameters: c_1



Changing the symbol order
-------------------------

Parameters come first in the symbol order, and the order within them changes the matrices the
reduction is read from.  The parameters early in the order tend to be the ones normalised; the
Hermite form computed in that order decides.
In our previous example the parameter order was :math:`k_1, k_2, k_{-1}`, so :math:`k_1` and :math:`k_2` were
normalised and the one surviving parameter was the ratio :math:`k_{-1}/k_2`.
Instead, we can normalise by :math:`k_{-1}` and leave :math:`k_2` in the ratio, by swapping the last two parameters.
Note that we need to recalculate the :class:`~desr.ode_translation.ODETranslator` instance.

    >>> original_system_reorder = original_system.copy()
    >>> original_system_reorder.reorder_symbols(['k_1', 'k_m1', 'k_2', 't', 'C', 'E', 'P', 'S'])
    >>> original_system_reorder.symbols
    (k_1, k_m1, k_2, t, C, E, P, S)
    >>> max_scal1_reorder = ODETranslator(original_system_reorder, naming_scheme={'parameters': 'c', 'independent': 't', 'dependents': ['C','E','P','S']})
    >>> print('Invariants:', ', '.join(map(str, max_scal1_reorder.invariant_monomials())))
    Invariants: k_2/k_m1, k_m1*t, C*k_1/k_m1, E*k_1/k_m1, P*k_1/k_m1, S*k_1/k_m1

Now we can reduce to find another, equivalent system.

    >>> reduced_system = max_scal1_reorder.translate()
    >>> reduced_system
    dt/dt = 1
    dC/dt = -C*c_1 - C + E*S
    dE/dt = C*c_1 + C - E*S
    dP/dt = C*c_1
    dS/dt = C - E*S
    parameters: c_1

Extending a choice of invariants
--------------------------------

We return to our original symbol order: :math:`k_1, k_2, k_{-1}, t, C, E, P, S`.

Suppose we wish to study the invariants :math:`\frac{k_1}{k_{2}}C` and :math:`\frac{k_1}{k_{-1}}P`.
We say so by writing them down:

    >>> invariant_choice = ['C*k_1/k_2', 'P*k_1/k_m1']

Internally these become a matrix of exponents, one invariant per column, read against the
symbol order:

.. math::

    P = \left[\begin{matrix}1 & 1\\-1 & 0\\0 & -1\\0 & 0\\1 & 0\\0 & 0\\0 & 1\\0 & 0\end{matrix}\right].

That matrix may be passed instead, but it is not the thing to type: its *rows* are
positions in the symbol order, so reordering the symbols leaves the same matrix meaning
different monomials, and nothing in it records which invariants were intended.  Writing the
monomials says what is meant and survives a reordering.

    >>> scale_action(max_scal1.symbols_domain, sympy.Matrix([[1, -1, 0, 0, 1, 0, 0, 0],
    ...                                                      [1, 0, -1, 0, 0, 0, 1, 0]]).T)
    Matrix([[C*k_1/k_2, P*k_1/k_m1]])

:meth:`~desr.ode_translation.ODETranslator.extend_from_invariants` makes them part of
the translator's invariants, completing them to a full set.  It changes the translator it
is called on, so take a copy to keep the first one.  The copy has the first one's names
too, and those are four names for the parameter scheme's four dependents; this
reduction will have more, so the copy takes the default names:

    >>> max_scal2 = max_scal1.copy()
    >>> max_scal2.set_naming_scheme({})
    >>> max_scal2.extend_from_invariants(invariant_choice)
    >>> max_scal2
    A=
    Matrix([
    [-1, -1, -1, 1, 0, 0, 0, 0],
    [-1,  0,  0, 0, 1, 1, 1, 1]])
    V=
    Matrix([
    [ 0, -1, 0,  1,  1,  1,  1,  1],
    [-1,  1, 1, -1,  0, -1, -1, -1],
    [ 0,  0, 0,  0, -1,  0,  0,  0],
    [ 0,  0, 1,  0,  0,  0,  0,  0],
    [ 0,  0, 0,  1,  0,  0,  0,  0],
    [ 0,  0, 0,  0,  0,  1,  0,  0],
    [ 0,  0, 0,  0,  1,  0,  1,  0],
    [ 0,  0, 0,  0,  0,  0,  0,  1]])
    W=
    Matrix([
    [-1, -1, -1, 1, 0, 0, 0, 0],
    [-1,  0,  0, 0, 1, 1, 1, 1],
    [ 0,  0,  0, 1, 0, 0, 0, 0],
    [ 0,  0,  0, 0, 1, 0, 0, 0],
    [ 0,  0, -1, 0, 0, 0, 0, 0],
    [ 0,  0,  0, 0, 0, 1, 0, 0],
    [ 0,  0,  1, 0, 0, 0, 1, 0],
    [ 0,  0,  0, 0, 0, 0, 0, 1]])

Now, this transformation doesn't satisfy the conditions of the parameter reduction scheme, so if we try to reduce it
:meth:`~desr.ode_translation.ODETranslator.translate` will fall through to the general reduction scheme implemented in
:meth:`~desr.ode_translation.ODETranslator.translate_general`.  The scaling moves :math:`t`
-- the invariant below is :math:`k_2 t`, not :math:`t` -- so the dependent-variable scheme,
which applies only when the clock is left alone, does not fit either.

    >>> max_scal2.invariant_monomials()
    Matrix([[k_2*t, C*k_1/k_2, P*k_1/k_m1, E*k_1/k_2, P*k_1/k_2, S*k_1/k_2]])
    >>> max_scal2.translate()
    dtau/dtau = 1
    dnu_1/dtau = -nu_1 - nu_1*nu_4/nu_2 + nu_3*nu_5
    dnu_2/dtau = nu_1*nu_2/nu_4
    dnu_3/dtau = nu_1 + nu_1*nu_4/nu_2 - nu_3*nu_5
    dnu_4/dtau = nu_1
    dnu_5/dtau = nu_1*nu_4/nu_2 - nu_3*nu_5

The reduced system is autonomous and has no parameters at all.  Two things got it there,
and both can be turned off.

Both auxiliaries are monomials in the original parameters alone, so each is
constant and can be *normalised* -- set to 1, which is a choice of units rather than an
assumption, since an auxiliary is a unit and a unit measured in itself is 1.  The choice is
recorded in the caller's own symbols:

    >>> max_scal2.translate().normalisations
    {k_1: 1, k_2: 1}

With :math:`k_2` pinned to 1, the invariant :code:`tau = k_2*t` **is** :math:`t`, which the
reduced system already carries, and its equation :code:`dtau/dt = tau/t` reads
:math:`\frac{dt}{dt} = 1` -- which the system already has.  So the two are one quantity
under two names, one of them is kept, and every :math:`1/t` cancels.  That is what makes
the result autonomous.

The one that is kept is called :code:`tau`, because it is :math:`k_2 t` and not :math:`t`.
Pinning :math:`k_2` to 1 is a choice of time unit, so the reduced system's clock counts in
that unit; :attr:`~desr.ode_system.ODESystem.named_symbols` says which quantity each
reduced symbol stands for, and the clock is in there with the rest.

    >>> max_scal2.translate().named_symbols
    {tau: k_2*t, nu_1: C*k_1/k_2, nu_2: P*k_1/k_m1, nu_3: E*k_1/k_2, nu_4: P*k_1/k_2, nu_5: S*k_1/k_2}

The remaining variables :code:`(nu_1, nu_2, nu_3, nu_4, nu_5) = (C*k_1/k_2, P*k_1/k_m1, E*k_1/k_2, P*k_1/k_2, S*k_1/k_2)`
are our new dependent invariants; the first two are exactly the invariants we chose to study.
They come after :math:`k_2 t` because the columns are in the order the schemes read: the
invariant with the clock before those with a dependent variable.

To reproduce :cite:`Hubert2013c` exactly, ask for neither step.  The auxiliaries are then
carried, and reported as *parameters* because each is a monomial in the original parameters
alone and so cannot vary -- being auxiliaries is a separate fact, recorded in
:attr:`~desr.ode_system.ODESystem.auxiliary_names`.

    >>> max_scal2.translate(normalise_parameters=False,
    ...                     rescale_clock=False)
    dt/dt = 1
    dtau/dt = tau/t
    dnu_1/dt = nu_1*(-tau - nu_4*tau/nu_2 + nu_3*nu_5*tau/nu_1)/t
    dnu_2/dt = nu_1*nu_2*tau/(nu_4*t)
    dnu_3/dt = nu_3*(nu_1*tau/nu_3 + nu_1*nu_4*tau/(nu_2*nu_3) - nu_5*tau)/t
    dnu_4/dt = nu_1*tau/t
    dnu_5/dt = nu_5*(nu_1*nu_4*tau/(nu_2*nu_5) - nu_3*tau)/t
    parameters: mu_1, mu_2

The parameter scheme can be reached from here.  It needs a parameter invariant, and none
of the six above is a monomial in the parameters alone.  One column operation makes one:
dividing :math:`\frac{k_1}{k_{-1}} P` by :math:`\frac{k_1}{k_2} P` cancels the :math:`P`
and leaves :math:`k_2 / k_{-1}`.  The operation is told which columns are meant by the
invariants they hold, written in the system's own symbols:

    >>> max_scal3 = max_scal2.copy()
    >>> k_1, k_2, k_m1, t, C, E, P, S = original_system.symbols
    >>> max_scal3.multiplier_add_columns(P*k_1/k_m1, P*k_1/k_2, power=-1)
    >>> max_scal3.invariant_monomials()
    Matrix([[k_2*t, C*k_1/k_2, k_2/k_m1, E*k_1/k_2, P*k_1/k_2, S*k_1/k_2]])

The parameter scheme also wants the invariant columns in its order: the parameter
invariants first, then the one with the independent variable, then the dependent ones.
:meth:`~desr.ode_translation.ODETranslator.order_invariant_columns` puts them there, by
what each invariant is:

    >>> max_scal3.order_invariant_columns()
    >>> max_scal3.invariant_monomials()
    Matrix([[k_2/k_m1, k_2*t, C*k_1/k_2, E*k_1/k_2, P*k_1/k_2, S*k_1/k_2]])
    >>> max_scal3.scheme()
    ReductionScheme.PARAMETER

Named for the paper, and reduced:

    >>> max_scal3.set_naming_scheme({'parameters': 'c', 'independent': 't',
    ...                              'dependents': ['C', 'E', 'P', 'S']})
    >>> print(max_scal3.translate().subs({'c_1':'alpha'}))
    dt/dt = 1
    dC/dt = -C - C/alpha + E*S
    dE/dt = C + C/alpha - E*S
    dP/dt = C
    dS/dt = C/alpha - E*S
    parameters: alpha

So we have found a third different reparametrisation of the Michaelis-Menten equations.


Initial conditions, two of them zero
------------------------------------

The four-species form takes the initial conditions of :cite:`murray` (6.4) directly: all
the substrate and all the enzyme are present at the start, and none of the complex or the
product.

.. math::

    s(0) = s_0, \quad e(0) = e_0, \quad c(0) = 0, \quad p(0) = 0.

In `desr`:

    >>> system = ODESystem.from_tex(system_tex)
    >>> system.update_initial_conditions(['S(0) = S_0', 'E(0) = E_0', 'C(0) = 0', 'P(0) = 0'])
    >>> system.initial_conditions
    {S: S_0, E: E_0, C: C_0, P: P_0}

Each zero is recorded as the value of the symbol that carries the units, and the names are
inferred from the variables':

    >>> system.initial_condition_values
    {C: 0, P: 0}

:meth:`~desr.ode_system.ODESystem.reorder_parameters` moves only the parameter block, so
the layout the parameter scheme needs is preserved.  :math:`S_0` and :math:`k_1` go at the
front, which is the end that gets scaled by, and the two zero-valued symbols go at the
back, which is the end that is kept.

    >>> system.reorder_parameters(['S_0', 'k_1', 'k_2', 'k_m1', 'E_0', 'C_0', 'P_0'])
    >>> system.symbols
    (S_0, k_1, k_2, k_m1, E_0, C_0, P_0, t, C, E, P, S)

    >>> translator = ODETranslator(system)
    >>> translator.scheme()
    ReductionScheme.PARAMETER

The reduction divides by these symbols, so none of them may be zero.  Neither :math:`C_0`
nor :math:`P_0` is among them: each appears only in a numerator, so the invariant holding
it is zero.

    >>> translator.symbols_that_must_not_be_zero('forward')
    (S_0, k_1)

    >>> translator.invariant_monomials()
    Matrix([[k_2/(S_0*k_1), k_m1/(S_0*k_1), E_0/S_0, C_0/S_0, P_0/S_0, S_0*k_1*t, C/S_0, E/S_0, P/S_0, S/S_0]])

    >>> translator.translate()
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 + nu_2*nu_4
    dnu_2/dtau = kappa_1*nu_1 + kappa_2*nu_1 - nu_2*nu_4
    dnu_3/dtau = kappa_1*nu_1
    dnu_4/dtau = kappa_2*nu_1 - nu_2*nu_4
    nu_1(0) = kappa_4
    nu_2(0) = kappa_3
    nu_3(0) = kappa_5
    nu_4(0) = 1
    parameters: kappa_1, kappa_2, kappa_3, kappa_4, kappa_5
    parameter values: kappa_4 = 0, kappa_5 = 0

:math:`\kappa_4` is :math:`C_0/S_0` and :math:`\kappa_5` is :math:`P_0/S_0`, so both are
zero.  Read as values, the substrate starts at one and the complex and the product at
nothing:

    >>> translator.translate().initial_condition_values
    {nu_4: 1, nu_1: 0, nu_3: 0}

.. todo::

    Add a method to :class:`~desr.ode_translation.ODETranslator` that will try and re-order the last :math:`n-r` columns so
    that the parameter reduction scheme can be applied.
