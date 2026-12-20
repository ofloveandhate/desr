0034: A reduced symbol's kind is read from its monomial
=======================================================

:Status: Accepted
:Decided: 2026-10-30
:Amended by: :doc:`0063-kind-role-and-auxiliary-are-separate-columns-of-a-symbol-table`

Context
-------

A reduced system's equations come from the multiplier.  Each reduced symbol stands for a
monomial in the original symbols.  Prior to this decision, a reduced symbol whose
monomial was in the parameters alone was written with the equation :math:`dy/dt = 0`.
The general reduction of prey-predator reported no parameters and nine dependents, six
of them with rate zero (22e8de9).

The rate cannot decide the kind.  A dependent can have rate zero too.  In the network
:math:`E + S \to E + P`, :math:`P \to \emptyset` the enzyme :math:`E` is a catalyst.  It
is a dependent whose rate is zero.  The general reduction gives the scale-invariant
:math:`E k_{01}/k_{23}`, which is a dependent with rate zero as well.

Decision
--------

A reduced symbol is a parameter exactly when its monomial is in the original parameters
alone.  Its monomial then has exponent zero on every variable.  Otherwise it is a dependent,
unless it is the reduced system's clock, which is the independent variable.  The rule
applies to the invariants and to the auxiliaries alike: an auxiliary in the parameters
alone is a parameter.  The reduced system is written to match, so a reduced parameter
has no equation.

A kind is what the symbol is in the reduced system, not the shape of its monomial.  Under
the parameter scheme the monomial :math:`k t / h` of prey-predator is the clock.  Under the
general scheme told not to rescale the clock, the same monomial is a dependent with an
equation.  The original :math:`t` is the clock there.

One map, ``symbol_kinds``, gives a kind for every symbol a reduction produces, keyed as
``named_symbols`` is.  Its values are ``'parameter'``, ``'independent'``, ``'dependent'``
and ``'auxiliary'``: an auxiliary is reported as ``'auxiliary'`` in place of its kind.
Which symbols are auxiliaries is stored as well, in ``auxiliary_names``, since nothing in
the reduced equations shows it.

Rejected
--------

- Reading the kind from the reduced rate.  A rate of zero belongs to a parameter and to a
  dependent with rate zero alike.
- Two kinds, parameter and dependent, for the invariants alone (4a4f1f4, earlier the same
  day).  A solver needs to know which symbol is the clock, and a symbol outside the
  invariants had no kind.

Consequences
------------

A general reduction keeps its parameters as parameters: prey-predator's is three equations
where it was nine.  ``symbol_kinds`` hides the kind of an auxiliary.  Finding out whether
an auxiliary varies takes a second report.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestInvariantClassification::test_a_parameter_monomial_is_a_parameter``
- ``tests/test_ode_translation.py::TestInvariantClassification::test_an_invariant_touching_a_dependent_row_is_a_dependent``
- ``tests/test_ode_translation.py::TestInvariantClassification::test_the_kinds_partition_the_invariants``
- ``tests/test_ode_translation.py::TestInvariantClassification::test_a_rescaled_clock_is_a_dependent_until_it_is_identified``
- ``tests/test_vocabulary.py::TestClassificationSurvivesTheReduction``
- ``tests/test_vocabulary.py::TestAuxiliaryNessIsOrthogonal::test_an_auxiliary_can_be_a_parameter``
- ``tests/test_variable_classification.py::TestConservedVariablesAndReduction``

See also
--------

:doc:`/explanations/symbol_kinds`
