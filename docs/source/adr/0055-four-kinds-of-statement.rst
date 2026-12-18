0055: A system is stated by four kinds of statement, and its symmetries are those of the expanded equations
============================================================================================================

:Status: Accepted
:Decided: 2026-12-01
:Supersedes: :doc:`0029-definitions-were-substituted-away-when-tex-was-read`

Context
-------

Models are written with more than differential equations: named subexpressions, relations
among parameters, and numbers.  Under :doc:`0029-definitions-were-substituted-away-when-tex-was-read`
a named subexpression was substituted away and lost.  Kept instead, it raises two
questions: is the name a symbol, and does it change the scaling symmetries?

Decision
--------

A system is stated by four kinds of statement:

- *equations*, :math:`\mathrm{d}x/\mathrm{d}t = f`;
- *definitions*, ``name := expression``, a named subexpression;
- *constraints*, relations among parameters the system already has, which narrow the
  symmetries; and
- *values*, numbers tracked for a symbol.

A definition in parameters alone gives a *defined parameter*: a symbol, with a column of
the exponent matrix, which can be a unit.  A definition involving a variable gives an
*abbreviation*: not a symbol, but notation the equations keep as written.  There is no
third kind.

Every computation works from the expanded system, with each abbreviation written out, so
the symmetries are those of the equations written out by hand, and an abbreviation cannot
change them.  A definition that does not scale consistently under those symmetries is
refused, because it would have no single dimension: with
:math:`\mathrm{d}x/\mathrm{d}t = y + w`, :math:`\mathrm{d}z/\mathrm{d}t = y` and
:math:`w := z - y`, the written-out equations scale :math:`z` and :math:`y` differently, so
:math:`z - y` has no dimension.  A cycle of definitions is refused; otherwise definitions
may come in any order.

A constraint relates parameters only.  A parameter has no equation and does not move.  A
symbol defined from variables and filed as a parameter could be normalised to ``1`` by a
reduction, which would assert, say, :math:`x + y = 1` for all time.  A relation that
involves a variable is stated as an abbreviation.  ``add_constraint`` refuses a new name,
and points to ``add_definition``; it refuses a variable and an abbreviation.  A constraint
that holds identically is dropped; one that never holds is refused.

A reduction carries the definitions through: a reduced abbreviation is named with the
naming scheme's ``definitions`` suffix, ``_tilde`` by default, and under the parameter
scheme each one folded back into the reduced equations is checked against the expanded
reduction.  A constraint that a change of invariants would write through an invariant
involving a variable is refused.

Rejected
--------

- Substituting definitions away, as in the superseded record.
- Treating a definition as a relation the scaling must respect, rather than expanding it.
  It gives fewer symmetries than the equations written out by hand, so the result would
  depend on how the model was written.
- A third kind, a moving symbol with a column and no equation.
- Giving a defined quantity its own differential equation by the chain rule.
- ``add_constraint`` accepting ``name := expression``.  Defining is ``add_definition``'s
  job.
- Refusing constraints on variables because the modelling might be wrong.  The reason is
  the one above: a parameter does not move.
- Dropping a constraint silently when a change of invariants rewrites it through
  variables.

Consequences
------------

The scaling symmetries of a system do not depend on which subexpressions it names.  A
reduced system can be written in the model's own notation.  A conservation law through
the variables is an abbreviation, which is also how a numerical solver treats it.

Enforced by
-----------

- ``tests/test_definitions.py::TestAnAbbreviationIsNotation::test_it_is_not_a_symbol``
- ``tests/test_definitions.py::TestAnAbbreviationIsNotation::test_the_symmetries_are_those_written_out_by_hand``
- ``tests/test_definitions.py::TestADefinedParameter::test_it_scales_as_its_definition_does``
- ``tests/test_definitions.py::TestTheOrderDoesNotMatter``
- ``tests/test_definitions.py::TestRefusals``
- ``tests/test_definitions.py::TestConstraints::test_a_new_name_is_refused_and_pointed_to_add_definition``
- ``tests/test_definitions.py::TestConstraints::test_a_variable_or_an_abbreviation_is_refused``
- ``tests/test_definitions.py::TestTheReductionStatesTheDefinitions``
- ``tests/test_definitions.py::TestAConstraintThatAlwaysHolds``
- ``tests/test_ode_translation.py::TestEverySchemeCarriesTheConstraints::test_a_constraint_the_multiplier_writes_through_variables_is_refused``
