0020: The naming scheme was a positional tuple
==============================================

:Status: Superseded by :doc:`0030-the-naming-scheme-is-a-dict`
:Decided: 2025-09-15

Context
-------

A reduction makes new symbols, and they need names.  The caller should be able to choose
them, and a default should name them without being asked.

Decision
--------

The naming scheme was a tuple of three name stems, ``('tau', 'nu', 'kappa')`` by default,
for the independent variable, the dependent variables and the parameters of the reduced
system, in that order.  New names were numbered from ``new_indices_start_at``, ``0`` by
default.  The argument was introduced as ``renaming_scheme`` in 2025-09 and renamed
``naming_scheme`` in 2025-11; the tuple was the form in releases 1.0.0 and 1.1.0.

Rejected
--------

No alternatives are recorded.

Consequences
------------

A position means something only while the order it follows holds.  The tuple's positions
followed the order of the symbols, and that order changed with the change of Hermite
convention, which put the parameters first.  An old tuple read under the new order would
have given every entry to a different kind of symbol, and nothing would have said so.

Enforced by
-----------

The superseding record's tests refuse a tuple, with a message that writes out the dict it
stands for.

- ``tests/test_ode_translation.py::TestNamingScheme::test_a_tuple_is_refused_and_says_what_to_write``
