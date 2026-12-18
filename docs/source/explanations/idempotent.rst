.. _idempotent:

Reducing a reduced system is idempotent
==========================================

A reduction removes the scaling symmetries a system has.  Applied a second time, to its
own output, it has nothing further to remove.
That is, reduction is an idempotent operation.

This page demonstrates idempotency on two examples.
In both, the reduced system is rebuilt from its symbols and equations alone before it
is reduced again.  A system that ``translate`` returns carries a record of the reduction
that made it; rebuilding it sets that record aside, so the second reduction sees only
the equations.  The point is, reducing a reduced system gives the same system back.
Reduced systems must be fixed points in the space of ODE systems
under the action of scaling symmetry reduction.


Example 1 - no auxiliaries
---------------------------

The parameter scheme normalises every auxiliary, so its reduced system contains only
invariants.  Michaelis-Menten is such a system:

    >>> system = ODESystem.from_equations(
    ...     ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
    ...      'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
    >>> result_first = ODETranslator(system).translate()
    >>> result_first
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2

Rebuilt as a plain system, it has no scaling symmetry.  Its exponent matrix has full
row rank, so its scaling matrix has no rows (see :ref:`no-symmetry`):

    >>> rebuilt_from_result = ODESystem(result_first.derivative_dict,
    ...                                 indep_var=result_first.independent_variable)
    >>> rebuilt_from_result.exponent_matrix().rank(), len(rebuilt_from_result.symbols)
    (5, 5)
    >>> rebuilt_from_result.maximal_scaling_matrix().shape
    (0, 5)

Reducing it returns the same system, under the same names:

    >>> result_second = ODETranslator(rebuilt_from_result).translate()
    >>> result_second
    dtau/dtau = 1
    dnu_1/dtau = -kappa_1*nu_1 - kappa_2*nu_1 - nu_1*nu_2 + nu_2
    dnu_2/dtau = kappa_2*nu_1 + nu_1*nu_2 - nu_2
    parameters: kappa_1, kappa_2
    >>> result_second.named_symbols
    {kappa_1: kappa_1, kappa_2: kappa_2, tau: tau, nu_1: nu_1, nu_2: nu_2}

Every symbol denotes itself.  An invariant that is one of the original symbols keeps its
name, and with no symmetry left that is all of them.


Example 2 - includes an auxiliary
----------------------------------

The general scheme can keep an auxiliary that the scaling moves,
particularly when the auxiliary is a variable.  The enzyme chain's
reduction keeps one, :math:`\xi_1`:

    >>> enzyme = ChemicalReactionNetwork.from_diagram(
    ...     'x + e -> y + e\ny -> z\nz + f -> x + f').to_ode_system()
    >>> reduction_first_enzyme = ODETranslator(enzyme).translate()
    >>> reduction_first_enzyme
    dtau/dtau = 1
    dxi_1/dtau = -nu_1*xi_1 + nu_2*nu_4*xi_1
    dnu_1/dtau = 0
    dnu_2/dtau = 0
    dnu_3/dtau = nu_1*nu_3 + nu_1 - nu_2*nu_3*nu_4 - nu_3
    dnu_4/dtau = nu_1*nu_4 - nu_2*nu_4**2 - nu_2*nu_4 + nu_3
    >>> reduction_first_enzyme.auxiliary_names
    (xi_1,)

This system does have a scaling symmetry left, and it is the auxiliary's own.  The
equation for :math:`\xi_1` has the form :math:`d\xi_1/d\tau = \xi_1\,H(\nu)`, which is
unchanged when :math:`\xi_1` is multiplied by a constant, and no other equation mentions
:math:`\xi_1`:

    >>> rebuilt_reduced_enzyme = ODESystem(reduction_first_enzyme.derivative_dict,
    ...                                    indep_var=reduction_first_enzyme.independent_variable)
    >>> rebuilt_reduced_enzyme.maximal_scaling_matrix()
    Matrix([[0, 0, 0, 0, 0, 1]])
    >>> rebuilt_reduced_enzyme.scaling_symmetries()
    [{xi_1: lambda*xi_1}]

That freedom is the constant of integration of the quadrature.  It is not a symmetry
the first reduction missed: the invariants :math:`\nu_1, \ldots, \nu_4` and the clock are
untouched by it.

Reducing a second time sees that one symmetry, with :math:`\xi_1` as its auxiliary:

    >>> second_result_enzyme = ODETranslator(rebuilt_reduced_enzyme).translate()
    >>> second_result_enzyme.named_symbols
    {tau: tau, xi_1: xi_1, nu_1: nu_1, nu_2: nu_2, nu_3: nu_3, nu_4: nu_4}
    >>> second_result_enzyme
    dtau/dtau = 1
    dxi_1/dtau = xi_1*(-nu_1 + nu_2*nu_4)
    dnu_1/dtau = 0
    dnu_2/dtau = 0
    dnu_3/dtau = nu_3*(nu_1 + nu_1/nu_3 - nu_2*nu_4 - 1)
    dnu_4/dtau = nu_4*(nu_1 - nu_2*nu_4 - nu_2 + nu_3/nu_4)

Every symbol denotes itself.  The clock and the four invariants are their own
invariants, so they keep their names.  The auxiliary is given a name, as an auxiliary
always is, and the name is the one it had: each kind of name is counted from 1, and the
first auxiliary that involves a variable is :math:`\xi_1` in either reduction.  The
equations are the same, factored differently.

Summary
---------

After one reduction a system has either no scaling symmetry, or only the symmetries
that rescale an auxiliary it still carries.  Either way a second reduction changes
nothing: every symbol keeps its name and denotes itself, and the equations are the same.

Both examples are reduced by default and carry no initial conditions.  An initial
condition is part of what a reduction uses: ``dz/dt = -k*z`` with ``z(0) = z_0`` reduces
to :math:`\nu_1 = z/z_0`, measured in units of its own starting value.  Rebuilt from the
equation :math:`d\nu_1/d\tau = -\nu_1` alone, without that starting value, nothing fixes
the scale of :math:`\nu_1` any more, so a second reduction finds it free and calls it an
auxiliary.
