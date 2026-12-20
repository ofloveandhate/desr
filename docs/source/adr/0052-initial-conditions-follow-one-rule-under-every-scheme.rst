0052: Initial conditions follow one rule under every scheme: a reduced symbol starts where its monomial does
============================================================================================================

:Status: Accepted
:Decided: 2026-11-24

Context
-------

Prior to this decision, each scheme treated initial conditions its own way: the parameter
scheme had a formula, and the general and dependent-variable schemes refused any system
with an initial condition.  A reduced symbol stands for a monomial in the original symbols,
which already says where it starts.

Decision
--------

A reduced symbol's initial value is its monomial with :math:`t = 0` and each dependent at
its initial value, stated in the reduced parameters.  One function does this for all three
schemes.  In Michaelis–Menten with :math:`s(0) = s_0` and :math:`c(0) = 0`, ordered with
``s_0`` first, the reduction gives ``nu_2(0) = 1`` and ``nu_1(0) = kappa_4``, where
``kappa_4 = c_0/s_0`` has the value 0.

Where a reduced symbol has no such value the reduction is refused, in that one function,
with a message naming the symbol and a fix:

- a scale-invariant with :math:`t` and a dependent that has an initial condition, such as
  ``c*k_1*t``, which is 0 at :math:`t = 0` whatever :math:`c(0)` is; the fix is
  ``isolate_clock()``, or the initial value ahead of :math:`t` in the order;
- a dependent used as a unit, an auxiliary that moves; the fix is the initial value ahead
  of the dependent in the order;
- a scale-invariant with one dependent that has an initial condition and another that has
  none;
- a division by an initial value of 0; the fix is a column operation.

These are choices, not obstructions.  :math:`z(0) = z_0` puts :math:`z_0` in the system as a
parameter that scales as :math:`z` does, so :math:`z_0` can be the unit in its place.

Rejected
--------

- A formula for each scheme.
- Refusing every initial condition under the general and dependent-variable schemes, as
  releases to 2.0.3 did.

Consequences
------------

Every stated initial condition is carried into the reduced system or refused with a reason,
and every initial value desr states is true of the original.  Initial conditions are at
:math:`t = 0`; values at another time are issue #102.

Enforced by
-----------

- ``tests/test_general_initial_conditions.py::TestTheInitialValueIsTheMonomialAtTheStart::test_every_stated_initial_value_is_the_one_the_definition_gives``
- ``tests/test_general_initial_conditions.py::TestTheInitialValueIsTheMonomialAtTheStart::test_the_oracle_can_fail``
- ``tests/test_general_initial_conditions.py::TestItAgreesWithTheParameterScheme``
- ``tests/test_general_initial_conditions.py::TestWhatDoesNotCarryOver::test_the_independent_variable_in_an_invariant_with_a_dependent``
- ``tests/test_general_initial_conditions.py::TestWhatDoesNotCarryOver::test_isolating_the_clock_is_the_fix_the_message_names``
- ``tests/test_general_initial_conditions.py::TestWhatDoesNotCarryOver::test_a_dependent_used_as_a_unit``
- ``tests/test_general_initial_conditions.py::TestTheDependentVariableScheme``
