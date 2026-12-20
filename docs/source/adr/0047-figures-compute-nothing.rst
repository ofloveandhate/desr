0047: Figures compute nothing: every quantity they show comes from a library getter
===================================================================================

:Status: Accepted
:Decided: 2026-11-16

Context
-------

A figure of a reduction shows matrices, monomials, dimensions and substitutions.  Prior to
this decision, the figures worked some of them out for themselves.  The symbol graph
decided whether an auxiliary was constant by one route while ``parameter_auxiliaries``
answered the same question by another, and it propagated known values itself; the symbol
map found the unit of a value by division and made the normalisation's substitution on its
own.  Two answers to one question could disagree, and a figure could draw a derivation the
library no longer performs.

Decision
--------

- ``flowchart_figure`` and ``symbol_map_figure`` are library code, in ``desr/figures/``,
  loaded only when used.
- Every matrix, monomial, dimension and substitution on them comes from a getter of the
  system or the translator.  Where a figure needed a quantity the library did not give,
  the library gained the method: among them ``dimensionless_equations``,
  ``scaling_derivation``, ``dimension_of``, ``dimension_matrix``, ``reverse_monomials`` and
  ``substitutions``, and the ``unit_table`` entries for a value's unit and for where a
  monomial goes once normalised.
- A figure too wide for its page stacks its panels, then sets its type smaller, to no less
  than 4 point; below that it refuses, saying how wide the figure would need to be.
- A start value is written once, on the parameter that is it: ``s_0 = s(0)``.

Rejected
--------

- A figure working out a quantity for itself.  The library would then have two answers to
  one question, with nothing to make them agree.

Consequences
------------

A figure drawn for a model desr has never seen is as right as the library is, and a
question a figure needed answered is answered for every caller.

Enforced by
-----------

- ``tests/test_figures.py::TestTheFiguresDrawUnfamiliarSystems::test_the_flowchart_draws_and_keeps_to_its_width``
- ``tests/test_figures.py::TestTheFiguresDrawUnfamiliarSystems::test_the_symbol_map_draws``
- ``tests/test_figures.py::TestTheFiguresDrawUnfamiliarSystems::test_the_unit_column_gives_a_unit_its_dimension_and_a_value_its_unit``
- ``tests/test_symbol_graph.py::TestTheTranslatorMethods``

See also
--------

:doc:`/explanations/figures`
