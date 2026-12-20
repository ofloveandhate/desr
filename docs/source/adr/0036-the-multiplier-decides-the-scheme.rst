0036: The multiplier decides the scheme at each translate(), and an option the scheme cannot carry out sends the reduction to the general scheme
================================================================================================================================================

:Status: Accepted
:Decided: 2026-10-30

Context
-------

desr reduces by one of three schemes, each applying to some multipliers :math:`V`:

- the parameter scheme, when the last :math:`1 + q` rows of :math:`V`, those of the
  independent variable and the :math:`q` dependents, are :math:`[\,0 \mid I_{1+q}\,]`;
- the dependent-variable scheme, when the scaling leaves the independent variable alone and
  one column of :math:`V` is that variable alone, no other column involving it; the scheme
  removes its row and column;
- the general scheme, which always applies.

A column operation changes :math:`V`, never the scaling matrix, so which scheme applies can
change after a translator is built.  The options of ``translate()`` ask for things a scheme
may not do: the parameter scheme normalises every auxiliary, so it cannot decline to.

Decision
--------

- ``scheme()`` decides, trying the parameter, dependent-variable and general schemes in
  that order, from the multiplier as it stands.  ``translate()`` dispatches on it, and
  ``expected_symbol_count`` counts through the same choice, so there is one copy of the
  rule.  Nothing is stored.
- An option the chosen scheme cannot carry out sends the reduction to the general scheme,
  which can: ``normalise_parameters=False``, or ``rescale_clock=False`` where the clock is
  rescaled, under the parameter scheme; ``include_aux_vars=False`` under the
  dependent-variable scheme where it keeps an auxiliary.  An option the scheme already
  satisfies changes nothing.  The reduced system records the scheme that made it.
- Every scheme carries the constraints, records the normalisations the same way, and takes
  initial conditions by one rule.
- ``expected_symbol_count`` gives the count from the multiplier alone, and it agrees with
  the reduction under every combination of options.  The parameter scheme gives
  :math:`n - r`.  The general scheme with neither step gives :math:`n + 1`, the
  independent variable kept beside the :math:`r` auxiliaries and :math:`n - r`
  scale-invariants; each auxiliary normalised, and a column taken as the clock, removes one.

Rejected
--------

- Choosing the dependent-variable scheme whenever the independent variable's row of the
  multiplier had one nonzero entry.  A column operation adding ``b``'s column into ``t``'s
  keeps that row and asks for the clock ``b*t``; the reduction dropped ``b`` with the
  column and returned the system for ``t``, while ``substitutions()`` described ``b*t``.
- Ignoring an option the chosen scheme cannot carry out, as ``translate()`` did in 3.0.0:
  ``normalise_parameters=False`` under the parameter scheme returned a normalised system.
- Storing the scheme on the translator, which a column operation would leave stale.
- Inferring the scheme in ``expected_symbol_count`` where the caller has chosen one:
  ``translate_general`` on a system ``translate()`` would give another scheme is legal and
  gives another count.

Consequences
------------

A reduction is the one asked for, and says which scheme made it.  A column operation can
move a translator from one scheme to another; ``scheme()`` reports the change.

Enforced by
-----------

- ``tests/test_random_systems.py::TestTranslateHonoursItsOptions::test_the_options_are_honoured``
- ``tests/test_random_systems.py::TestTranslateHonoursItsOptions::test_the_normalisations_do_not_depend_on_the_scheme``
- ``tests/test_default_names.py::TestAColumnOperationThatBuildsIntoTheClocksColumn::test_the_clock_b_t``
- ``tests/test_default_names.py::TestAColumnOperationThatBuildsIntoTheClocksColumn::test_the_dependent_variable_scheme_says_why_it_cannot``
- ``tests/test_symbol_graph.py::TestTheSchemeIsAFeatureOfTheMultiplier::test_a_column_operation_can_change_which_scheme_applies``
- ``tests/test_ode_translation.py::TestEverySchemeCarriesTheConstraints::test_under_every_option``
- ``tests/test_random_systems.py::TestTheReportsDescribeTheReduction::test_the_count_under_the_general_scheme``

See also
--------

:doc:`/explanations/three_schemes`
