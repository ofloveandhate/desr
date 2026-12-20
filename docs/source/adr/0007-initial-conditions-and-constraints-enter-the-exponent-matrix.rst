0007: Initial conditions and constraints enter the exponent matrix as rational functions the scaling must leave invariant
=========================================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A scaling that takes solutions of the equations to solutions need not respect a stated
initial condition or a relation among parameters.  Under :math:`x \mapsto \lambda^a x`
the statement :math:`x(0) = x_0` holds after scaling only if
:math:`x_0 \mapsto \lambda^a x_0`, that is, only if :math:`x / x_0` is invariant.

Decision
--------

The rational functions read into the exponent matrix
(:doc:`0001-the-reduction-is-hubert-and-labahns`) are, besides :math:`t f / x` for each
rate:

- :math:`x / e` for each initial condition :math:`x(0) = e`;
- :math:`\mathit{lhs} / \mathit{rhs}` for each constraint :math:`\mathit{lhs} =
  \mathit{rhs}` among parameters.

A numeric initial condition names a symbol for its value
(:doc:`0038-a-number-stated-for-a-symbol-is-its-value`), so it too gives
:math:`x / x_0`.  Defined parameters and same-dimension requirements enter the same way
(:doc:`0055-four-kinds-of-statement`,
:doc:`0061-a-same-dimension-requirement-is-one-relation`).

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

A constraint, or an initial condition in symbols the system already has, adds columns to
:math:`K` and no symbol, so the scalings left are among those there were; one the scaling
already respects removes none.  An initial condition in a new symbol adds that symbol
too, which takes the dimension of its variable, and the number of symmetries is
unchanged.  A coefficient in a constraint does not enter: :math:`a = b` and
:math:`a = 2 b` give the same scaling.

Enforced by
-----------

- ``tests/test_definitions.py::TestConstraints::test_a_constraint_narrows_the_symmetries``
- ``tests/test_ode_system.py::TestNumericInitialConditions::test_the_symbol_enters_the_scaling_as_a_units_statement``
