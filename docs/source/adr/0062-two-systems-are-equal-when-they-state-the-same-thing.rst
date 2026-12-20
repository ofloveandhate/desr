0062: Two systems are equal when they state the same thing, compared as mathematics, with the symbol order warned about rather than compared
============================================================================================================================================

:Status: Accepted
:Decided: 2026-12-20

Context
-------

A system is stated by its equations, definitions, constraints, initial conditions and
values (:doc:`0055-four-kinds-of-statement`), its same-dimension requirements
(:doc:`0061-a-same-dimension-requirement-is-one-relation`) and its declared physical
dimensions (:doc:`0044-every-symbol-has-a-dimension`).  Prior to this decision, ``==``
compared the symbols as a set, the rates after ``expand()``, the independent variable and
the definitions, and nothing else.  A system with the constraint :math:`a = b` was equal
to the same system without it, though the constraint narrows the scaling
(:doc:`0007-initial-conditions-and-constraints-enter-the-exponent-matrix`), and
:math:`x/(1 + x)` was unequal to :math:`(x + x^2)/(1 + x)^2`.

Decision
--------

Two systems are equal when they have the same symbols and independent variable and every
statement is the same.

- Expressions (rates, definitions, initial conditions, values, physical dimensions) are
  compared as functions.  Two are equal when their difference cancels to zero over a
  common denominator, which decides equality exactly for rational functions.  For others,
  such as a root or an exponential, ``simplify`` is tried as well, and a difference it
  cannot show to be zero counts as nonzero.
- Constraints are compared as relations, in any order: :math:`\mathit{lhs} =
  \mathit{rhs}` and :math:`\mathit{lhs}' = \mathit{rhs}'` are the same when the
  numerators of :math:`\mathit{lhs} - \mathit{rhs}` and :math:`\mathit{lhs}' -
  \mathit{rhs}'` are nonzero constant multiples of each other.  So :math:`a = 2b` is
  :math:`2a = 4b`, and :math:`a^2 = b^4` is not :math:`a = b^2`, since it also holds
  where :math:`a = -b^2`.  Same-dimension requirements are compared as unordered pairs.
- How a reduced system was made is not compared
  (:doc:`0035-a-reduced-system-carries-the-record-of-how-it-was-made`).
- The symbol order is not compared.  It is the column order of the scaling matrix
  (:doc:`0031-parameters-then-the-independent-variable-then-the-dependents`), so two equal
  systems in different orders may reduce differently, and ``==`` says so with a
  ``UserWarning`` when it finds them equal.

Rejected
--------

- The form in releases 0.1 to 3.0.0: the symbols as a set, the rates after ``expand()``,
  the independent variable, and from 3.0.0 the definitions.  It left out every other
  statement, and ``expand()`` does not decide whether two rational functions are equal.
- Comparing the symbol order.  It would make a system unequal to itself reordered, and
  ``reorder_symbols`` changes the order on purpose.
- Comparing the record of how a reduced system was made.  It says how the system came
  about, not what it states.

Consequences
------------

Every comparison errs one way only: two equal systems may be reported unequal when a
rate is not a rational function, or when two sets of constraints are equivalent without
matching one by one, but two unequal systems are never reported equal.  A test that
compares a reduction with a system written by hand writes it in the reduction's order,
or meets the warning.

Enforced by
-----------

- ``tests/test_equality.py::TestARateWrittenTwoWaysIsOneRate::test_a_rational_rate``
- ``tests/test_equality.py::TestARateWrittenTwoWaysIsOneRate::test_different_rates_are_different``
- ``tests/test_equality.py::TestEveryStatementIsCompared::test_a_statement_on_one_side_only_makes_them_unequal``
- ``tests/test_equality.py::TestEveryStatementIsCompared::test_the_same_statement_on_both_sides_keeps_them_equal``
- ``tests/test_equality.py::TestAConstraintIsARelation::test_one_relation_written_two_ways``
- ``tests/test_equality.py::TestAConstraintIsARelation::test_a_relation_that_holds_at_more_points_is_another``
- ``tests/test_equality.py::TestHowAReducedSystemWasMadeIsNotCompared::test_the_same_equations_made_two_ways``
- ``tests/test_equality.py::TestTheSymbolOrder::test_it_is_not_compared_but_is_warned_about``
- ``tests/test_equality.py::TestTheSymbolOrder::test_unequal_systems_give_no_warning``
