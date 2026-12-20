0015: Every reduction can be undone: the inverse multiplier writes each original symbol as a monomial in the reduced ones
=========================================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A reduction replaces the :math:`n` original symbols with :math:`n - r` scale-invariants
:math:`y = z^{V_n}` and :math:`r` auxiliaries :math:`x = z^{V_i}`.  A solution of the
reduced system says something about the original one only if the map back is known.

Decision
--------

The map back is :math:`W = V^{-1}`.  Since :math:`V W = I`, :math:`I = V_i W_u + V_n
W_d`, and so

.. math::

   z = z^{V_i W_u + V_n W_d} = x^{W_u} \, y^{W_d}

(:cite:`Hubert2013c`, proof of Theorem 4.2).  :math:`V` is unimodular, so :math:`W` is an
integer matrix and each original symbol is a Laurent monomial in the auxiliaries and the
scale-invariants.  The translator gives this map under every scheme
(``reverse_translate_parameter``, ``reverse_translate_dep_var``,
``reverse_translate_general``).  A supplied multiplier that is not unimodular is refused
when the translator is built, since its inverse is not an integer matrix and the way back
would need roots.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

A reduction is a change of coordinates, not a projection: going out and coming back is
the identity.  Values can cross in both directions
(:doc:`0023-original-values-are-recovered-only-from-enough-known-values`), and what must
not be zero can be asked of each direction
(:doc:`0039-what-must-not-be-zero-is-read-off-the-multiplier`).  A normalised auxiliary is
1 only in the units the normalisation chose, so the way back needs its value.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestBothDirections::test_the_round_trip_recovers_every_original_symbol``
- ``tests/test_symbol_graph.py::TestTheGraphIsTheMultiplier::test_the_two_directions_compose_to_the_identity``
- ``tests/test_inverse_multiplier.py::TestTheBlocksOfTheInverseMultiplier::test_for_systems_under_each_scheme``
- ``tests/test_ode_translation.py::TestODETranslatorTraps::test_non_unimodular_multiplier_is_refused_at_construction``
