0063: Kind, role and being an auxiliary are separate columns of a symbol table
==============================================================================

:Status: Accepted
:Decided: 2026-12-20
:Amends: :doc:`0034-a-reduced-symbols-kind-is-read-from-its-monomial`, :doc:`0035-a-reduced-system-carries-the-record-of-how-it-was-made`

Context
-------

Three properties of a symbol are each relative to something different.  A symbol's
**kind**, parameter, independent or dependent, is relative to a system.  Its **role**,
scaled or scale-invariant, is relative to a scaling.  **Being an auxiliary** is relative to
a reduction: the auxiliaries are the first :math:`r` columns of its multiplier.  None of
the three implies another.  An auxiliary may be a parameter or a dependent.  The general
scheme's kept :math:`t` is scaled without being an auxiliary.

Prior to this decision, the reports ran two of these together.  ``symbol_kinds`` gave
``'auxiliary'`` in place of an auxiliary's kind
(:doc:`0034-a-reduced-symbols-kind-is-read-from-its-monomial`).  So did the translator's
``column_kinds``.  ``auxiliary_kinds()`` returned a tuple over every auxiliary column,
including those a reduction normalises away, so it could not be paired with
``auxiliary_names`` by position.  ``symbol_graph`` stitched two reports together to
recover the kinds.

Two counts shared one name.  ``num_scaling_symmetries`` was :const:`None` on an original
system and the number a reduction removed on a reduced one.  A reduced system recorded that
number (:doc:`0035-a-reduced-system-carries-the-record-of-how-it-was-made`), but not the
scaling itself.  A translator given part of a system's scaling, ``scaling_matrix=``,
reduces by that part.  The original's maximal scaling then misjudges the reduced symbols:
reduced by its concentration scaling alone, Michaelis–Menten keeps :math:`k_2`, which that
scaling leaves alone and the maximal one moves.

``unit_table()`` labelled its rows ``'unit'`` or ``'value'``, though a value is a number
given for a symbol (:doc:`0055-four-kinds-of-statement`).  ``dimensionless_expressions()``
named an initial condition :math:`c(0) = c_0` as a row "of" :math:`c`, with the quantity
:math:`c/c_0`.  Its equation rows held a quantity and not the equation.

Decision
--------

``ODESystem.symbol_table()`` gives one row per symbol, with a column for each property:
``symbol``, ``monomial``, ``is_parameter``, ``is_independent``, ``is_dependent``,
``is_rate_zero``, ``is_scale_invariant``, ``is_auxiliary``, ``dimension``, ``value``,
``initial_value``, ``initial_value_of`` and ``definition``.  The partitions are rules the
table satisfies: exactly one kind per row; an auxiliary is never scale-invariant;
``is_rate_zero`` is :const:`None` exactly for the parameters, which have no equation.
Every row has the same keys in the same order.

- A kind is read from the system itself, on every system: the independent variable, a
  symbol with no equation, a symbol with an equation.  A reduction already writes its
  reduced system to match its monomials, so a reduced system no longer stores
  ``symbol_kinds``.  ``'auxiliary'`` is no longer a kind.  ``auxiliary_kinds()`` returns a
  dict keyed by column name.  ``column_kinds`` is private.
- A reduced system records ``reduction_scaling_matrix``, the scaling its reduction used,
  over the original symbols, in place of the count.  Its rows are the reduction's
  :math:`r`.  ``num_scaling_symmetries`` is the number of rows of a system's own
  ``maximal_scaling_matrix()``, on every system.
- On an original system, roles and dimensions are measured against its maximal scaling.
  On a reduced system, each symbol's monomial is measured against
  ``reduction_scaling_matrix``.  Dimensions are in the declared names when that scaling is
  the original's whole one.  Under part of it they are in desr's structural names, since a
  declared name may name a direction the part does not have: :math:`[t] =
  \mathrm{time}` cannot hold under a scaling that leaves :math:`t` alone.
- A true-or-false fact is named ``is_``: a table's column, a graph's node attribute, a
  yes-or-no method.  A requirement keeps ``must_``.  An option keeps neither.  So the
  graph's ``auxiliary`` and ``normalised`` become ``is_auxiliary`` and ``is_normalised``,
  and ``is_invariant_expr`` becomes ``is_scale_invariant_expr``.
- ``scaled_symbols`` and ``scale_invariant_symbols`` filter the table by role.
  ``conserved_variables`` becomes ``rate_zero_dependents``.  ``include_aux_vars`` becomes
  ``include_auxiliaries``.
- ``unit_table()`` becomes ``dimension_table()``, with the columns ``monomial``,
  ``is_auxiliary``, ``is_scale_invariant``, ``measures``, ``measured_in`` and
  ``measured_in_monomial``.
- A row of ``dimensionless_expressions()`` holds its ``statement``, as the system states
  it, and the ``scale_invariant`` quantity the statement forces.

Rejected
--------

- ``'auxiliary'`` as a kind, the form in 2.0.0 to 3.0.0.  It hid whether an auxiliary
  varies.
- A role report, ``symbol_roles()``, giving ``'scaled'`` or ``'scale-invariant'``.  It would
  state the table's column a second time.  A misspelled string compares unequal without an
  error, where a misspelled key raises.
- Recording only the count a reduction removed.  The roles and dimensions of the reduced
  symbols need the scaling itself.
- Measuring a reduced symbol against the original's maximal scaling.  It misjudges a
  reduction by part of a scaling.
- The name ``original_scaling_matrix``.  It reads as the original system's maximal scaling,
  which ``original_system.maximal_scaling_matrix()`` already gives.
- A symbol table on the translator.  It would be a second report of one reduction; a
  reduced system's table answers for it.
- A general filter, ``symbols_where(**columns)``.  A list comprehension over the rows does
  the same.
- The name ``conserved``.  A quantity constant along solutions need not be one symbol.

Consequences
------------

A reduced system has three scaling matrices within reach: the one its reduction used, its
own maximal one, and its original's maximal one.  The first and third differ only after a
partial scaling, which makes them easy to confuse.  Each one's docstring names the other
two.  Code that tested a kind against ``'auxiliary'``, or read ``num_scaling_symmetries``
of a reduced system as :math:`r`, has to change.

Enforced by
-----------

- ``tests/test_symbol_table.py::TestTheRulesTheTableSatisfies::test_every_row_has_exactly_one_kind``
- ``tests/test_symbol_table.py::TestTheRulesTheTableSatisfies::test_an_auxiliary_is_never_scale_invariant``
- ``tests/test_symbol_table.py::TestTheRulesTheTableSatisfies::test_the_rate_is_unknown_exactly_for_the_parameters``
- ``tests/test_symbol_table.py::TestTheRulesTheTableSatisfies::test_every_row_has_the_same_keys_in_the_same_order``
- ``tests/test_symbol_table.py::TestAnOriginalSystem::test_the_role_is_read_from_the_maximal_scaling``
- ``tests/test_symbol_table.py::TestAReducedSystem::test_the_role_is_read_from_the_scaling_the_reduction_used``
- ``tests/test_symbol_table.py::TestAReducedSystem::test_the_kind_follows_the_monomial``
- ``tests/test_symbol_table.py::TestAReducedSystem::test_a_partial_scaling_gives_structural_dimensions``
- ``tests/test_reduction_scaling.py::TestTheCountIsTheSystemsOwn::test_the_count_is_the_rows_of_the_systems_maximal_scaling``
- ``tests/test_reduction_scaling.py::TestTheCountIsTheSystemsOwn::test_a_reduction_can_have_more_symmetries_than_it_removed``
- ``tests/test_reduction_scaling.py::TestTheReductionRecordsItsScaling::test_every_scheme_records_the_translators_scaling``
- ``tests/test_reduction_scaling.py::TestAPartialScaling::test_the_numbers_go_there_and_back``
- ``tests/test_ode_translation.py::TestInvariantClassification::test_an_auxiliary_is_not_a_kind``
- ``tests/test_ode_translation.py::TestDimensionTable::test_part_of_the_scaling_gives_structural_names``
- ``tests/test_vocabulary.py::TestTheTranslatorAgreesWithTheReducedSystem::test_the_auxiliaries_agree_under_the_general_scheme``
- ``tests/test_ode_system.py::TestDimensionlessExpressions::test_an_equation_row_holds_its_equation``

See also
--------

:doc:`/explanations/symbol_kinds`
