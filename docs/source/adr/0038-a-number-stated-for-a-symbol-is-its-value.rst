0038: A number stated for a symbol is its value, and the scaling never sees the number
======================================================================================

:Status: Accepted
:Decided: 2026-11-02

Context
-------

A number stated for a symbol has the symbol's units: an initial concentration of 0 is a
concentration, and a rate constant of 2 is 2 per some unit of time.  Zero initial
conditions are common; in Michaelis–Menten the complex and the product both start at
nothing.  A number is stated for a symbol in two places: as an initial condition, and as
the value of a parameter.  The scaling symmetries act on symbols, and a number has no
column in the exponent matrix, so such a number has to reach the scaling as something that
does.

Decision
--------

- A number written in an equation is a coefficient: dimensionless, kept as written, and
  part of what the scaling symmetries must preserve.  ``dx/dt = -2*x*y + b``,
  ``dy/dt = 3*a*x - y/2`` reduces to ``dnu_1/dt = kappa_1 - 2*nu_1*y``,
  ``dy/dt = 3*nu_1 - y/2``.
- A number given as an initial condition of a system that has not been reduced becomes the
  value of a new symbol, named from the variable (``x`` gives ``x_0``) and recorded in
  ``parameter_values``.  The initial condition enters the exponent matrix as
  :math:`x / x_0`, which says that :math:`x` and :math:`x_0` have the same units whatever
  the value is.  The scaling matrix is the one for a symbolic :math:`x_0`, for 0 and for 5
  alike, and the reduction stays symbolic.
- The value of a parameter is recorded with ``update_parameter_values``, and the parameter
  stays a symbol.
- A reduced system's symbols are dimensionless, so a number there has no units to carry
  and stays a number: a reduction gives ``nu_1(0) = 1``.
- A scale cannot be zero, since the scalings act where every coordinate is nonzero.  A
  reduction that would divide by a symbol whose value is 0 is refused, and the message
  says that moving the symbol towards the back of the order can put it in numerators.
- Values are checked against the constraints and definitions in whichever order they
  arrive, and a conflict raises ``ConflictingParameterValues``: nothing says which of the
  two statements is wrong.
- ``subs`` may set a parameter to 0, which every scaling leaves at 0.  Any other number is
  refused there, with a message pointing to ``update_parameter_values``.

Substituting a number fixes a unit.  :math:`\dot x = -a x + b` has two scaling symmetries,

.. math::

   (t, x, a, b) \mapsto (\lambda t,\ \mu x,\ a/\lambda,\ \mu b/\lambda),

and :math:`\dot x = -2 x + b` has one, since :math:`a = 2` holds only at :math:`\lambda = 1`.

Rejected
--------

- Refusing a number as the initial condition of a system not yet reduced, with advice to
  substitute it after the reduction.  This was the behaviour of v1.0.0 and v1.1.0, and it
  meant a zero initial condition could not be stated.
- Leaving a literal 0 out of the exponent matrix, so that :math:`x/0` never arose.  On a
  four-variable Michaelis–Menten the scaling matrix went from two rows to one with no
  error, and the reduction kept four parameters where there should be three (e657555).
- Keeping one of two conflicting statements, a value and a constraint, and discarding the
  other.
- Replacing a parameter by its value through ``subs``, which loses the symmetry that
  rescales it.

Consequences
------------

A stated initial condition adds a symbol, so the reduced system has one more parameter.
Measuring a variable in a scale the system already has,
``require_same_dimension('x', 'b/k')``, adds none.  Values travel with the system through
``copy`` and ``subs``.

Enforced by
-----------

- ``tests/test_ode_system.py::TestNumericInitialConditions::test_a_number_becomes_a_symbol_with_that_value``
- ``tests/test_ode_system.py::TestNumericInitialConditions::test_zero_is_allowed_and_is_the_whole_point``
- ``tests/test_ode_system.py::TestNumericInitialConditions::test_the_symbol_enters_the_scaling_as_a_units_statement``
- ``tests/test_ode_system.py::TestTheTwoFacesOfAValue``
- ``tests/test_ode_system.py::TestParameterValuesAgainstConstraints``
- ``tests/test_substitution.py::TestNumbers::test_a_nonzero_number_is_refused``
- ``tests/test_substitution.py::TestNumbers::test_the_oracle_a_value_by_substitution_would_lose_a_symmetry``
- ``tests/test_substitution.py::TestNumbers::test_zero_is_allowed_for_a_parameter``
