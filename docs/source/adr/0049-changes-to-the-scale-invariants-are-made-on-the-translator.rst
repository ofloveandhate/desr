0049: Changes to the scale-invariants are made on the translator, in place, and never as translate() options
=============================================================================================================

:Status: Accepted
:Decided: 2026-11-23

Context
-------

A translator's multiplier :math:`V` can be changed after it is built: by column operations,
by isolating the clock, and by extending from chosen scale-invariants.  The reduction reads
:math:`V`, and so do the reports, the names and the figures.

Decision
--------

- ``multiplier_add_columns``, ``multiplier_swap_columns``, ``multiplier_negate_column``,
  ``isolate_clock()``, ``extend_from_invariants`` and ``order_invariant_columns()`` change
  the translator's multiplier in place and return ``None``.  Each is a unimodular column
  operation, or a product of them, that keeps :math:`A V = [H, 0]`.  Another translator for
  the same system is untouched.
- ``copy()`` is a deep copy, and ``copy.copy`` is the same, so a copy changed does not
  change the original.
- ``isolate_clock()`` runs Euclid's algorithm on the independent variable's row of the
  scale-invariant block, so :math:`t` appears in at most one scale-invariant.  Where that
  one is :math:`k t`, an autonomous system with a rescaled time reduces to an autonomous
  one.  It is not done by default: a translator as built has the normal Hermite multiplier.

Rejected
--------

- ``translate(isolate_clock=True)`` and a ``with_isolated_clock()`` that returned a new
  translator, both before any release.  The reduction would have used one multiplier while
  the translator's reports read another.
- ``extend_from_invariants`` returning a new translator (v0.1 to v2.0.3), leaving the one it
  was called on unchanged.
- A ``copy()`` that shared the multiplier, before any release, so that changing the copy
  changed the original.

Consequences
------------

There is one multiplier, and whatever the translator reports afterwards is what a reduction
uses.  To keep a multiplier as it was, take a copy before changing it.

Enforced by
-----------

- ``tests/test_random_systems.py::TestIsolatingTheClock::test_it_changes_the_translator_it_is_called_on_and_nothing_is_left_stale``
- ``tests/test_random_systems.py::TestIsolatingTheClock::test_another_translator_for_the_same_system_is_not_touched``
- ``tests/test_random_systems.py::TestIsolatingTheClock::test_the_clock_is_in_at_most_one_invariant_with_a_positive_power``
- ``tests/test_random_systems.py::TestIsolatingTheClock::test_an_autonomous_system_with_a_rescaled_time_reduces_to_an_autonomous_one``
- ``tests/test_ode_translation.py::TestExtendFromWrittenInvariants::test_it_changes_the_translator_and_a_copy_keeps_the_original``

See also
--------

:doc:`/explanations/isolating_the_clock`
