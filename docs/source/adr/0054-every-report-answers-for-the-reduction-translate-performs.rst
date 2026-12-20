0054: Every report answers for the reduction translate() performs, one method per question, under every scheme
==============================================================================================================

:Status: Accepted
:Decided: 2026-11-27

Context
-------

A translator answers questions about the reduction it makes: what each original symbol
becomes, what each column of the multiplier is called and what kind of symbol it gives.
The three schemes lay the multiplier out differently.  The dependent-variable scheme
reduces with the clock's column taken out, and the general scheme can identify an
invariant with the clock.  Prior to this decision, a report that knew one scheme's layout
and not another's gave a plausible wrong answer under the other.  In 2.0.0 to 3.0.0, under the dependent-variable scheme, ``column_names`` was one
short of the multiplier's columns, so ``column_of`` found the column before the one named,
and a column operation meant for a dependent invariant hit the clock.

Decision
--------

- ``substitutions()`` writes every original symbol in the reduced symbols, under every
  scheme, applying both of the reduction's steps: a normalised auxiliary becomes 1 and a
  column identified with the clock becomes the clock.  No image names a column the reduced
  system does not have.  For Michaelis–Menten it gives
  ``{e_0: 1, k_1: 1, k_2: kappa_1, k_m1: kappa_2, t: tau, c: nu_1, s: nu_2}``.
- ``column_names()`` and ``column_kinds()`` have one entry per column of the multiplier
  under every scheme, the clock's column named and kinded as the clock.  The names come
  from one table, ``ODETranslator._names_by_column``, which also decides the clock once.
- The reports take no arguments.  To ask about a reduction made with other options, make
  it and read the result.  ``expected_symbol_count`` keeps its options, as the one report
  that predicts a reduction rather than describing one.

Rejected
--------

- ``translate_parameter_substitutions(system)`` (v0.1 to v2.0.3), which answered under the
  parameter scheme alone and refused every system that scheme does not fit.  On the systems
  where both apply it gave the same substitutions as ``substitutions()``.
- ``variable_map(system)`` (v1.0.0 to v2.0.3), which read the parameter scheme's layout
  whatever scheme ran.
- ``names_per_column()`` and ``kinds_per_column()`` (v3.0.0) beside ``column_names()`` and
  ``column_kinds()``: the same reports with the clock's entry put back, two answers to one
  question.
- A ``scheme`` argument on the reports, and one report method per scheme.  Either lets a
  report describe a reduction that was not made.

Consequences
------------

A report and the reduced system agree because both are read from the same table.  Adding a
scheme means teaching that table, not every report.

Enforced by
-----------

- ``tests/test_random_systems.py::TestTheReportsDescribeTheReduction::test_the_named_symbols``
- ``tests/test_random_systems.py::TestTheReportsDescribeTheReduction::test_the_names_by_role_are_the_reduced_systems_symbols_in_order``
- ``tests/test_ode_translation.py::TestSubstitutionsNameOnlySymbolsTheReducedSystemHas::test_every_image_is_written_in_the_reduced_systems_own_symbols``
- ``tests/test_ode_translation.py::TestTheReportsTakeNoSymbols::test_the_arguments_that_did_nothing_are_gone``
- ``tests/test_default_names.py::TestTheColumnReportsDescribeTheReduction``
- ``tests/test_default_names.py::TestTheDependentVariableSchemesClockColumn``
- ``tests/test_vocabulary.py::TestTheTranslatorAgreesWithTheReducedSystem``
