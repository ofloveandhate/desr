0022: FLINT computes the Hermite normal form, and desr makes what depends on it canonical
=========================================================================================

:Status: Accepted
:Decided: 2026-06-05
:Supersedes: :doc:`0003-the-hermite-form-was-computed-by-a-pure-python-routine`

Context
-------

Prior to this decision, desr computed the Hermite normal form in pure Python
(:doc:`0003-the-hermite-form-was-computed-by-a-pure-python-routine`), which was slow and
could return a form that was not canonical.  A Hermite multiplier of a matrix with more
columns than its rank is not unique (:cite:`Hubert2013c`, Proposition 2.3), so anything
read from a particular multiplier depends on the routine that found it.  Replacing the
routine changed the scale-invariants that ``extend_rectangular_matrix`` completed a choice
with, which it derived from the transforms of a Smith normal form, themselves not unique.

Decision
--------

- ``hnf_row_lll`` calls python-flint's ``fmpz_mat.hnf(transform=True)``, which computes in
  C.
- Its result is made canonical: every pivot positive and every entry above a pivot reduced
  into :math:`[0, \text{pivot})`, the same row operations applied to the multiplier so that
  :math:`U A = H` still holds.  FLINT's output is canonical already; the step makes the
  form independent of the routine.
- A completion of chosen scale-invariants is derived from the normal row Hermite
  multiplier, which is unique, and not from Smith transforms.
- python-flint is a requirement, not an option, so desr's lowest supported Python is
  python-flint's.
- ``smith_normal_form`` is a plain elimination that tracks both multipliers.  The reduction
  does not use it.

Rejected
--------

- Keeping the pure-Python routine as a fallback.  It was slower, could return a form that
  was not canonical, and with python-flint required it gave nothing.
- Tests that compare a particular multiplier where it is not unique.  The tests check the
  forms against their definitions.

Consequences
------------

A reduction does not depend on the routine that computed its Hermite forms.  desr cannot be
installed without python-flint.

Enforced by
-----------

- ``tests/test_matrix_normal_forms.py::TestHermiteMethods::test_canonicalise_hnf_row``
- ``tests/test_matrix_normal_forms.py::TestHermiteMethods::test_a_negative_pivot_is_made_positive``
- ``tests/test_normal_forms_by_definition.py::TestColumnHermiteNormalFormByLLL::test_by_definition``
- ``tests/test_normal_forms_by_definition.py::TestSmithNormalForm::test_by_definition``
