0016: Scale-invariants are chosen by unimodular column operations on the multiplier, or by naming some and completing the set
=============================================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A Hermite multiplier of :math:`A` is unique only up to

.. math::

   V \mapsto V \begin{bmatrix} I_r & 0 \\ M & U \end{bmatrix}, \qquad U \text{ unimodular},

that is :math:`V_n \mapsto V_n U` and :math:`V_i \mapsto V_i + V_n M`
(:cite:`Hubert2013c`, Proposition 2.3(i)).  The normal multiplier
(:doc:`0005-the-normal-hermite-multiplier-is-the-default`) gives one set of
scale-invariants.  The ones a modeller wants, such as those of a published
nondimensionalisation, are often others of the same scaling.

Decision
--------

- ``multiplier_swap_columns`` and ``multiplier_negate_column`` act on scale-invariant
  columns only, the columns :math:`A V` sends to zero.
- ``multiplier_add_columns(i, j, power)`` adds ``power`` times column :math:`j` to column
  :math:`i`.  Column :math:`j` must be a scale-invariant column; column :math:`i` may be
  any.  Adding to a scale-invariant column changes the basis of scale-invariants (the
  :math:`U` above), and adding to an auxiliary column changes the auxiliary (the
  :math:`M`).  Either way :math:`A V = [H, 0]` and :math:`\det V` are unchanged.
- ``extend_from_invariants(P)`` takes chosen scale-invariants as exponent columns
  :math:`P`, checks :math:`A P = 0`, writes them in the current scale-invariants as
  :math:`W_d P`, completes that to a unimodular :math:`U`, and replaces :math:`V_n` with
  :math:`V_n U`.  :math:`V_i` is not touched.

How these are called is recorded elsewhere: they change the translator
(:doc:`0049-changes-to-the-scale-invariants-are-made-on-the-translator`), a column may be
named by its monomial (:doc:`0037-a-column-is-named-by-its-monomial-or-its-index`), and a
choice that is not part of an integer basis is refused
(:doc:`0024-chosen-scale-invariants-must-be-part-of-an-integer-basis`).

Rejected
--------

- Adding only between scale-invariant columns, the form in releases 0.1 to 1.1.0.  It
  could reach every :math:`U` but no :math:`M`, so the auxiliary could not be changed.
  In Hubert & Labahn's Example 6.6 desr's default auxiliary was then :math:`z_1^4 z_2`
  and theirs is :math:`t z_1^2`; they differ by a scale-invariant, and adding it
  onto the auxiliary was refused.  Release 2.0.0 allowed it (c7b6160).

No other alternatives are recorded.  This record is reconstructed from the code and its
history.

Consequences
------------

Swaps, negations and additions generate the unimodular integer matrices, so every Hermite
multiplier with the same :math:`H`, every one Proposition 2.3(i) allows, is reached from
the default by these operations.  A chosen set of scale-invariants is reached in one call.
An operation can move the clock
(:doc:`0057-a-change-of-scale-invariants-is-carried-out-even-when-it-moves-the-clock`).

Enforced by
-----------

- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_adding_multiplies_the_monomials``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_negating_inverts_the_monomial``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_swapping_exchanges_them``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_an_auxiliary_column_still_cannot_be_added``
- ``tests/test_refusals.py::TestTranslatorRefusals::test_swapping_an_auxiliary_column``
- ``tests/test_refusals.py::TestMultiplierAndSystemEdits::test_negating_an_auxiliary_column``
- ``tests/test_ode_translation.py::TestFourVariableImposedInvariants::test_the_hand_rolled_extension_agrees_with_the_library``
- ``tests/test_ode_translation.py::TestSymbolsThatMustNotBeZero::test_a_column_operation_changes_the_answer``
