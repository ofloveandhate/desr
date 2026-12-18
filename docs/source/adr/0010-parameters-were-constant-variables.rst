0010: Parameters were "constant variables", and "variables" meant every symbol
==============================================================================

:Status: Superseded by :doc:`0033-parameters-and-variables-are-symbols`
:Decided: Reconstructed

Context
-------

A system declares names of two sorts: those with a differential equation, and those
without, whose values are fixed for the life of a solution.  The scaling algorithm treats
every name alike, as a column of the exponent matrix, so the code needed one word for all of
them and a way to pick out the second sort.

Decision
--------

Every name was a *variable*.  A variable whose derivative slot held ``None`` was a
*constant variable*: ``constant_variables`` listed them and ``num_constants`` counted them,
and ``non_constant_variables`` gave the rest.  The methods that ordered, counted or
collected every name said "variables": ``reorder_variables``, ``default_order_variables``,
and, from 2.0.0, ``expected_variable_count`` and ``equation_variables``.

The names ``constant_variables``, ``num_constants`` and ``non_constant_variables`` were in
releases 0.1 to 1.1.0, ``reorder_variables`` and ``default_order_variables`` in 0.1 to
2.0.3.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

"Constant" describes a value, and a dependent variable whose equation is
:math:`\mathrm{d}w/\mathrm{d}t = 0` -- a catalyst, a conserved quantity -- has a constant
value too.  The word could not tell a parameter from such a dependent, and code that
decided which was which by inspecting the derivative went wrong in both directions:
``non_constant_variables`` also left out any variable whose derivative was ``1``.

"Variables" meaning every name left no word for the names that vary.  The superseding
record restores that meaning, and calls every name a *symbol*.  The old names were removed
without aliases: a 1.x name re-read under the new vocabulary would mean something else.

Enforced by
-----------

- ``tests/test_variable_classification.py::TestParametersAndDependents::test_the_retired_vocabulary_is_gone``
- ``tests/test_vocabulary.py::TestConservedAndConstant::test_constant_has_no_accessor``
