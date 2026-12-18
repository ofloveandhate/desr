0006: The constructor took parallel lists of symbols and derivatives
=====================================================================

:Status: Superseded by :doc:`0053-the-constructor-takes-forms-that-pair-each-rate-with-its-symbol`
:Decided: Reconstructed

Context
-------

A system is a set of symbols, each with its derivative or with none.  The class stores
them as two tuples in step, ``symbols`` and ``derivatives``.

Decision
--------

The constructor took the two tuples directly, ``ODESystem(variables, derivatives)``, with
``from_equations``, ``from_dict`` and ``from_tex`` as builders beside it.  The form was in
releases 0.1 to 2.0.3.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

Two lists pair a rate with a symbol by position only, and nothing in the call says which
rate is whose.  A system rebuilt from another's lists depends on both being in the same
order, and on a parameter's ``None`` surviving the trip; a ``None`` that became ``0`` on
the way turned every parameter into a conserved dependent variable.

Enforced by
-----------

- ``tests/test_ode_system.py::TestTheConstructor::test_parallel_lists_are_refused``
