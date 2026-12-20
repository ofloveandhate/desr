0025: A parameter is a symbol with no equation
==============================================

:Status: Accepted
:Decided: 2026-10-26

Context
-------

A system can contain two kinds of name whose value never changes along a solution.  A rate
constant :math:`a` has no equation at all.  A catalyst or a conserved quantity :math:`w`
has one, :math:`\mathrm{d}w/\mathrm{d}t = 0`.  Both are real in models, and a modeller who
writes the second has made a statement about :math:`w`.

Prior to this decision, desr decided which symbols were parameters by inspecting the
derivatives when a reduction ran.  That inference was wrong in both directions: a
dependent variable with :math:`\mathrm{d}x/\mathrm{d}t = 1` was dropped from the
dependents, and a conserved variable placed last in the symbol order could make a system
look eligible for the parameter scheme when it was not (pull request #12).

Decision
--------

A *parameter* is a symbol with no equation.  It is stored as such: its entry in
``system.derivatives`` is ``None``, and nothing is inferred from a value.  Every symbol
other than the independent variable that has an equation is a *dependent variable*,
including one whose equation says ``0`` or ``1``.

A parameter is declared by leaving the symbol without an equation: ``parameters=[...]`` at
construction, a ``None`` value in the dict given to the constructor, or
``system.make_parameter(name)`` afterwards.  ``make_parameter`` discards the equation and
leaves the symbol where it is in the symbol order, since moving it would change which
parameters a reduction normalises.

``repr`` lists the equations, then names the parameters on a ``parameters:`` line;
``to_tex`` writes the equations only.

Rejected
--------

- Classifying symbols by the value of their derivative when a reduction runs.  It is the
  inference that produced the two errors above.
- An accessor that reports a parameter's derivative as ``0``.  A system rebuilt from its
  output would turn every parameter into a conserved dependent.
- Promoting a parameter to a dependent variable by a method.  Nothing has needed it.

Consequences
------------

The scaling symmetries do not depend on the choice.  The equation
:math:`\mathrm{d}w/\mathrm{d}t = 0` has no terms, so it adds no column to the exponent
matrix and places no condition on how :math:`w` scales: as a parameter or as a conserved
dependent, :math:`w` gets a scaling of its own, and the two scaling matrices differ only
in where :math:`w`'s column sits.  What differs is the reduced system, which keeps a
conserved dependent as a dependent with a zero rate.

A modeller who wants a conserved quantity treated as a parameter says so, with
``parameters=`` or ``make_parameter``.

Enforced by
-----------

- ``tests/test_variable_classification.py::TestParametersAndDependents::test_a_variable_with_no_equation_is_a_parameter``
- ``tests/test_variable_classification.py::TestParametersAndDependents::test_an_explicit_zero_is_a_conserved_dependent``
- ``tests/test_variable_classification.py::TestParametersAndDependents::test_a_dependent_variable_may_have_derivative_one``
- ``tests/test_variable_classification.py::TestDeclaringParameters::test_make_parameter_demotes_a_conserved_variable``
- ``tests/test_variable_classification.py::TestDeclaringParameters::test_a_catalyst_can_be_declared_a_parameter``
- ``tests/test_variable_classification.py::TestHowSystemsPrint``

See also
--------

:doc:`/explanations/symbol_kinds`
