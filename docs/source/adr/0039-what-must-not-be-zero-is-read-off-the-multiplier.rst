0039: What must not be zero is a report read off the multiplier, in each direction and for the round trip
==========================================================================================================

:Status: Accepted
:Decided: 2026-11-02

Context
-------

The scaling group is a torus, acting where every coordinate is nonzero, so a reduction is a
change of variables defined only there.  Which symbols it actually needs nonzero depends on
the multiplier :math:`V`, which the symbol order and column operations choose.  Going
forward a reduced symbol is a monomial in the originals, read off a column of :math:`V`;
coming back an original is a monomial in the reduced symbols, read off a row of
:math:`V^{-1}`.

Decision
--------

``symbols_that_must_not_be_zero(direction)`` reports, for the multiplier as it stands:

- ``'forward'``, the original symbols, each listed for one of three reasons, read off its
  row of :math:`V = [V_i, V_n]` and the clock:

  - it is in an auxiliary, a nonzero entry in :math:`V_i`.  The reduction normalises the
    auxiliary to 1, and a monomial with a zero symbol is 0 or undefined, never 1, so either
    sign is fatal;
  - it is in the denominator of a scale-invariant, a negative entry in :math:`V_n`;
  - it is in the clock's scalar: the reduced clock is :math:`k t`, and a zero symbol of
    :math:`k` stops it, whatever the sign of its exponent.  A clock :math:`a c t / b`
    stands still at :math:`c = 0`, though nothing divides by :math:`c`.

  A symbol with only positive entries, all in :math:`V_n`, and not in the clock's scalar,
  makes a scale-invariant 0, which is a reduced parameter whose value is 0: this is how a
  zero initial condition survives a reduction.  A zero initial value in a denominator is
  refused by the rule for initial conditions
  (:doc:`0052-initial-conditions-follow-one-rule-under-every-scheme`).
- ``'reverse'``, the reduced symbols the recovery divides by, named by ``column_names``,
  since a column the reduction spent still matters when its value is solved for.
- ``'round trip'``, both directions, each side's symbols written in that side's terms, as
  a ``RoundTripSymbols(original, reduced)`` pair: a monomial is nonzero exactly when each
  of its symbols is.  The two sides are kept apart because a name given in the naming
  scheme may spell an original symbol and stand for another quantity.

The check is made when a system is asked for.  ``translate()`` refuses a system with a
known zero value for a forward symbol, with a message saying that the symbol order chooses
what the reduction scales by.  Building a translator, reordering and column operations do
not check, so trying choices stays free.

A reduction can be sound forward and unrecoverable backward.  In Michaelis–Menten, adding
one scale-invariant's column into another's puts ``kappa_2 = k_m1/(e_0*k_1)`` in the
recovery of ``k_2``.  A zero ``k_m1`` then reduces cleanly, the forward symbols being
still ``e_0`` and ``k_1``, and ``k_2`` cannot be recovered.

Rejected
--------

- A check when the translator is built.  It would refuse a choice the caller is about to
  change.
- One method for each direction, ``symbols_that_must_not_be_zero()`` and
  ``reduced_symbols_that_must_not_be_zero()`` (v2.0.0 to v2.0.3), then
  ``forward_symbols_that_must_not_be_zero()`` and ``reverse_symbols_that_must_not_be_zero()``
  (v3.0.0).  In v2.0.0 and v2.0.1 the reduced one read columns of :math:`V^{-1}` where the
  recovery reads rows: for Michaelis–Menten it named two symbols that appear only in
  numerators and left out one the recovery divides by.
- A round trip as one set of symbols from both sides, or in one direction only.

Consequences
------------

The answer changes with ``multiplier_add_columns`` and the symbol order, so it is a method,
asked again after a change.  A zero value is reported before a reduction divides by it.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestSymbolsThatMustNotBeZero::test_every_listed_symbol_is_in_an_auxiliary_a_denominator_or_the_clock``
- ``tests/test_ode_translation.py::TestSymbolsThatMustNotBeZero::test_a_symbol_only_ever_in_a_numerator_is_not_listed``
- ``tests/test_ode_translation.py::TestTheClockMustMoveAndTheRoundTrip::test_the_round_trip_is_a_named_pair``
- ``tests/test_ode_translation.py::TestTheClockMustMoveAndTheRoundTrip::test_a_clock_that_would_not_move_is_refused``
- ``tests/test_ode_translation.py::TestTheClockMustMoveAndTheRoundTrip::test_a_name_given_in_the_naming_scheme_is_kept_to_its_side``
- ``tests/test_ode_translation.py::TestBothDirections::test_a_reduction_can_be_sound_forward_and_unrecoverable_backward``
- ``tests/test_ode_translation.py::TestBothDirections::test_the_reverse_answer_is_exactly_the_denominators_of_the_recovery``
