0019: Default names depended on the reduction scheme
====================================================

:Status: Superseded by :doc:`0059-one-set-of-default-names-under-every-scheme`
:Decided: Reconstructed

Context
-------

A reduction names the symbols it makes.  desr has three reduction schemes, and from the
start each named its symbols in its own code.

Decision
--------

The general and dependent-variable schemes named the invariants ``y`` and the auxiliaries
``x``; the parameter scheme used ``tau``, ``nu`` and ``kappa``.  An index was the number of
the symbol's column in the Hermite multiplier, counted from ``0`` and written without an
underscore: ``kappa0``, ``y1``.  In 2.0 and 3.0 the defaults became two dicts,
``PARAMETER_SCHEME_NAMES`` and ``GENERAL_SCHEME_NAMES``, and in 3.0 the invariants in the
parameters alone were named ``kappa`` under every scheme.  Because an index was a column
number, a column taken as the clock or kept under its own name left a gap in the
numbering; the gaps were kept, so that an index named the same column in every variant of
one reduction.

The ``x`` and ``y`` stems were in releases 0.1 to 3.0.0.

Rejected
--------

No alternatives are recorded for the first form.  This record is reconstructed from the
code and its history.

Consequences
------------

A name said which scheme had run, not what the symbol was.  A single column operation that
moved a reduction from the parameter scheme to the general scheme renamed every symbol,
``nu0, nu1`` becoming ``x0, y1, y2``.  A reduction run with an option that changed its
scheme was named differently from the default reduction of the same system.  A name
without an underscore, ``nu0``, was typeset like ``nu_0``, and an index of ``0`` read like
the name of an initial value, ``x_0``.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestNamingScheme::test_general_scheme_defaults_are_the_same_names``
- ``tests/test_default_names.py::TestTheSchemesAgree``
