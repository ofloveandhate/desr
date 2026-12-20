0029: Definitions were substituted away when TeX was read
=========================================================

:Status: Superseded by :doc:`0055-four-kinds-of-statement`
:Decided: 2026-10-27

Context
-------

A model in the literature often names a subexpression, such as a total or a lumped rate, on a
line of its own beside the differential equations.  The TeX reader had to do something
with such a line.

Decision
--------

A line that was not a derivative and mentioned a dependent variable was read as a
definition.  With ``from_tex(sub_defns=True)`` it was substituted into the equations
before reduction, and the name was gone from the system.  A definition that referred to
another was refused.  The option was in releases 2.0.0 to 2.0.3.

Rejected
--------

No alternatives are recorded for this form.

Consequences
------------

Substitution matched names as text, and once it was done nothing in the system said what
the name had stood for, so a reduced system could not be written in the model's own
notation.  Definitions could not build on one another.  The superseding record keeps a
definition as a statement of the system.

Enforced by
-----------

- ``tests/test_definitions.py::TestAnAbbreviationIsNotation::test_the_symmetries_are_those_written_out_by_hand``
