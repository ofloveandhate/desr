0032: desr reports Hubert & Labahn's Hermite normal form, and orders the parameters first to match
==================================================================================================

:Status: Accepted
:Decided: 2026-10-28
:Supersedes: :doc:`0004-desr-reported-the-mirror-of-the-hermite-form`

Context
-------

Prior to this decision, desr reported the mirror of Hubert & Labahn's normal form
(:doc:`0004-desr-reported-the-mirror-of-the-hermite-form`), a convention that came with a
routine desr no longer used.  In Hubert & Labahn's (:cite:`Hubert2013c`, Definition 2.1),
the entries of each column below its pivot are zero, so the pivot is the column's last
nonzero entry, and on each pivot row the entries to the right of the pivot lie in
:math:`[0, \text{pivot})`.

Their Proposition 2.3 gives the freedom in a Hermite multiplier :math:`V = [V_i, V_n]`:
:math:`V_n \mapsto V_n U` with :math:`U` unimodular, and
:math:`V_i \mapsto V_i + V_n M`.  It then makes one multiplier unique, the normal one, by
three conditions: (a) :math:`A V = [H, 0]` with :math:`H` in column Hermite normal form,
(b) :math:`V_n` in column Hermite normal form, and (c) :math:`V_i` reduced on the pivot
rows of :math:`V_n`, :math:`0 \le [V_i]_{i_j, k} < [V_n]_{i_j, j}`.

Decision
--------

- desr computes and reports Hubert & Labahn's form.  FLINT is kept: the two conventions
  are related by reversing the rows and the nonzero columns, so the columns are reversed
  before FLINT runs and the rows after.  The normal multiplier is computed with the symbol
  order reversed and reversed back.
- ``is_normal_hermite_multiplier`` checks (a), (b) and (c) as stated, (c) on the pivot rows
  of :math:`V_n` with :math:`0 \le x < \text{pivot}`.
- The symbols are ordered (parameters, independent variable, dependents), as Hubert &
  Labahn write :math:`F(c, t, z)` with :math:`n = p + q + 1` (Section 7.1).  Their
  reduction of parameters assumes the normal multiplier has the form
  :math:`V = \begin{bmatrix} \tilde V & \hat V \\ 0 & I_{q+1} \end{bmatrix}`, its last
  :math:`q + 1` rows those of the independent variable and the dependents; they note that
  it held in the many models from mathematical biology they examined.  The order puts
  those rows last, where the form needs them, and the parameter scheme applies when the
  form occurs
  (:doc:`0031-parameters-then-the-independent-variable-then-the-dependents`).

desr computes the normal multiplier of Hubert & Labahn's Example 2.4 entry for entry, and
for their Example 6.6 the scale-invariants ``t*z_1**3`` and ``z_1**2*z_2/t`` and the
auxiliary ``t*z_1**2``, as they print them.

Rejected
--------

- The mirror (:doc:`0004-desr-reported-the-mirror-of-the-hermite-form`).
- Computing the normal multiplier from desr's stacked matrix :math:`[A; I_n]`, with the
  identity below, by reading its pivots from the bottom as the new convention does.  Every
  pivot then falls in the identity block, and a unimodular matrix in Hermite normal form is
  the identity, so it returned :math:`V = I`.  (Hubert & Labahn's own construction stacks
  :math:`[I_n; A]`, with the identity above.)
- The parameters last in the new convention.  For Michaelis–Menten every block condition
  of the parameter scheme passed while the reduction was wrong, with :math:`t` in three
  scale-invariants.

Consequences
------------

A reader can compare desr's matrices with Hubert & Labahn's, and the tests do: they check
desr's output against the matrices Hubert & Labahn print.

Enforced by
-----------

- ``tests/test_hubert_labahn.py::TestTheConventionItself::test_desr_reports_the_paper_form``
- ``tests/test_hubert_labahn.py::TestExample24::test_desr_computes_the_paper_multiplier``
- ``tests/test_hubert_labahn.py::TestExample24::test_the_invariant_columns_are_in_hermite_normal_form``
- ``tests/test_hubert_labahn.py::TestExample66::test_no_hand_applied_column_operations_are_needed``
- ``tests/test_matrix_normal_forms.py::TestHermiteMethods::test_a_valid_but_unnormalised_multiplier_is_refused``
