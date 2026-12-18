0030: The naming scheme is a dict over named keys, set on the translator
=========================================================================

:Status: Accepted
:Decided: 2026-10-28
:Supersedes: :doc:`0020-the-naming-scheme-was-a-positional-tuple`

Context
-------

The positional tuple of :doc:`0020-the-naming-scheme-was-a-positional-tuple` gave each
position to a kind of symbol by the symbol order, and the symbol order changed.  A reduction
also makes more kinds of symbol than the tuple had positions for: invariants in the
parameters alone and invariants involving a variable, auxiliaries split the same way, a
rescaled clock, and reduced definitions.

Decision
--------

A naming scheme is a dict.  Its keys are ``parameters``, ``independent``, ``dependents``,
``parameter_auxiliaries``, ``auxiliaries`` and ``definitions``, which give name stems, and
``rename_unchanged_symbols``, which says whether an invariant that is one of the original
symbols is renamed too.  Every key is optional; one left out takes its value from
``DEFAULT_NAMING_SCHEME``.  An unknown key is refused, and so is a tuple, with a message
that writes out the dict the tuple stood for.

The scheme belongs to the translator: it is given to the constructor or to
``set_naming_scheme``, and ``translate()`` takes no naming argument, so one translator
names its reduction one way.  The translator keeps only the keys that were given.

Rejected
--------

- The tuple, given a new meaning under the new symbol order.  Code written for the old
  order would have run and named every symbol wrongly.
- A ``naming_scheme`` argument to ``translate()``.  It changed the translator it was
  passed to, so a later call without it was named by an earlier one.

Consequences
------------

A key says what it names, so a scheme stays right when the symbol order changes and when
new kinds of symbol are added.  Every reduction scheme reads the same dict, and an earlier
release's general scheme, which accepted a naming scheme and ignored it, has no
counterpart.

Code written for 1.x fails at once with a message saying what to write.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestNamingScheme::test_a_tuple_is_refused_and_says_what_to_write``
- ``tests/test_ode_translation.py::TestNamingScheme::test_an_unknown_key_is_refused``
- ``tests/test_ode_translation.py::TestNamingScheme::test_parameter_scheme_takes_a_partial_scheme``
- ``tests/test_ode_translation.py::TestNamingScheme::test_general_scheme_honours_the_scheme``

See also
--------

:doc:`/explanations/names`
