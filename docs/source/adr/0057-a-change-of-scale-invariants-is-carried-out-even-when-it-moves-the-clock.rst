0057: A change of scale-invariants is carried out, even when it moves the clock, and the round trip is the criterion
====================================================================================================================

:Status: Accepted
:Decided: 2026-12-11

Context
-------

A column operation within the scale-invariant block multiplies that block of :math:`V` by a
unimodular matrix, so :math:`A V = [H, 0]` and :math:`\det V = \pm 1` are kept, and the
result is a Hermite multiplier of the same scaling.  Some such operations change which
column is the clock, or the kind of a reduced symbol.  In Michaelis–Menten, adding the
clock's column into the column of :math:`k_2/(e_0 k_1)` gives the scale-invariant
:math:`k_2 t`, which becomes the clock, and the old clock :math:`e_0 k_1 t` becomes a
dependent.  Prior to this decision, parts of desr assumed the clock's column stayed where it
was: the dependent-variable scheme dropped or crashed on such an operation (issue #89), and
the column reports and the symbol graph disagreed with ``translate()`` about the clock
(issue #100).

Decision
--------

A column operation that keeps :math:`V` a unimodular Hermite multiplier of the scaling is a
legitimate change of scale-invariants, and desr carries it out, whatever it does to the
clock or to the kinds.  The reduction goes to the scheme that applies to the new
multiplier, the general scheme when no other does.  What makes it legitimate is the round
trip, in both directions: substituting the forward monomials into the reverse ones returns
every original symbol, and the reverse into the forward returns every reduced one.

The one refusal is a constraint that the new multiplier would write through variables: a
relation among parameters cannot become one among variables of the reduced system.  The
message gives the constraint, what it would become, and the variables involved.

Rejected
--------

- Restricting the multiplier to a form in which the parameter scale-invariants come first
  and no operation reaches across.
- Refusing an operation that builds the clock into a parameter group.

Consequences
------------

The choice of scale-invariants is the caller's, within the scaling.  Which scheme applies,
which symbol is the clock, and what must not be zero are read from the multiplier as it
stands (:doc:`0036-the-multiplier-decides-the-scheme`,
:doc:`0039-what-must-not-be-zero-is-read-off-the-multiplier`), so they follow the
operation.

Enforced by
-----------

- ``tests/test_default_names.py::TestAColumnOperationThatBuildsTheClockIntoAnotherColumn::test_the_general_scheme_reduces_it``
- ``tests/test_default_names.py::TestAColumnOperationThatBuildsIntoTheClocksColumn``
- ``tests/test_symbol_graph.py::TestTheSchemeIsAFeatureOfTheMultiplier::test_a_column_operation_can_change_which_scheme_applies``
- ``tests/test_ode_translation.py::TestBothDirections::test_the_round_trip_recovers_every_original_symbol``
