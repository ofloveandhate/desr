0033: Parameters and variables are symbols
==========================================

:Status: Accepted
:Decided: 2026-10-30
:Supersedes: :doc:`0010-parameters-were-constant-variables`

Context
-------

Under :doc:`0010-parameters-were-constant-variables`, "variable" named every symbol and
"constant" named the ones without an equation.  That left no word for the names that vary,
and "constant" could not tell a parameter from a dependent variable whose equation is
:math:`\mathrm{d}w/\mathrm{d}t = 0`.  :doc:`0025-a-parameter-is-a-symbol-with-no-equation`
made the distinction a stored one; the vocabulary had to say it.

Decision
--------

A *symbol* is any name a system declares.  The symbols are partitioned into

- the *parameters*, which have no equation,
- the *independent variable*, and
- the *dependent variables*, which have equations,

and the *variables* are the independent variable and the dependent variables.  With
:math:`p` parameters and :math:`q` dependent variables a system has

.. math::

   n = p + 1 + q

symbols.  The partition is read from what is stored, not inferred: the independent
variable is the one the system names, a parameter's derivative is stored as ``None``, and
every other symbol has an equation.

The words follow.  Say "parameter", never "constant": being constant is a property of a
value, true of every parameter and of a conserved dependent alike, so it has no accessor.
Say "symbols" whenever parameters are included, and a method that orders, counts or
collects every symbol says "symbols" in its name (``reorder_symbols``,
``default_order_symbols``).  Say "auxiliaries", never "auxiliary variables": being an
auxiliary is a separate property of a reduced symbol, and an auxiliary may be a parameter
or a dependent variable.  The spelling is "-ise" (``normalise_parameters``), and what
``translate()`` returns is a *reduced system*.

Rejected
--------

- "Variable" for every symbol.  The word lost its own meaning, the one a reader brings to
  it.
- Re-using ``constant_variables`` for the conserved dependents.  A name from 1.x would
  have changed meaning silently.
- ``auxiliary_variables``.  On a reduced system it would be disjoint from ``variables``
  whenever the auxiliaries are parameters.
- Renaming ``variables`` in one step.  It was done as adding ``symbols``, then removing
  ``variables``, so that a call site missed in between raised an error rather than
  receiving a shorter tuple.

Consequences
------------

Every name in the library and its documentation follows the partition, and a reader can
tell from a method's name whether parameters are included.  The removed names have no
aliases, so code written for 1.x fails where it uses one.

Enforced by
-----------

- ``tests/test_vocabulary.py::TestThePartition::test_symbols_are_parameters_plus_variables``
- ``tests/test_vocabulary.py::TestThePartition::test_n_equals_p_plus_one_plus_q``
- ``tests/test_vocabulary.py::TestThePartition::test_variables_are_the_symbols_that_vary``
- ``tests/test_vocabulary.py::TestConservedAndConstant::test_constant_has_no_accessor``
- ``tests/test_vocabulary.py::TestAuxiliaryNessIsOrthogonal``

See also
--------

:doc:`/explanations/symbol_kinds`
