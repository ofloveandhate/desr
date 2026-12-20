0024: Chosen scale-invariants must be part of an integer basis, and a choice that cannot be is refused
======================================================================================================

:Status: Accepted
:Decided: 2026-09-17

Context
-------

A reduction is the change of variables :math:`z \mapsto z^V`, and its reverse is
:math:`W = V^{-1}`.  :math:`W` is an integer matrix exactly when :math:`V` is unimodular,
:math:`\det V = \pm 1`, and only then is every original symbol a product of integer powers
of the reduced ones.  A multiplier of determinant :math:`d` reverses only through roots of
degree :math:`d`.

A caller can choose scale-invariants of their own.  Not every choice can be completed to a
unimodular multiplier: the square of a scale-invariant cannot, since the scale-invariant is
not a product of integer powers of its square, and nor can a set in which one is a product
of powers of the others.  Prior to this decision, the constructor checked only that
:math:`A V` is in Hermite normal form, which a multiplier with a column doubled passes, and
the failure surfaced later, the first time anything needed :math:`W`.

Decision
--------

- ``ODETranslator`` refuses a multiplier that is not unimodular when it is built, with a
  message giving the determinant and the degree of the roots a reverse would need.
- ``extend_from_invariants(choice)`` completes the chosen scale-invariants to a basis or
  refuses.  Written in the current scale-invariants they are :math:`W_d P`, and it completes
  :math:`W_d P` to a unimodular :math:`U`.  :math:`U` exists exactly when no
  scale-invariant that is not a product of integer powers of the chosen ones has a power
  that is.  A refusal says so in the chosen monomials' own terms, and changes nothing.
- ``extend_rectangular_matrix`` returns a unimodular matrix or refuses.  A column
  :math:`(2, 0)^T` is refused; :math:`(2, 3)^T`, whose entries have no common factor,
  extends.

Rejected
--------

- Accepting a multiplier that is not unimodular, as releases to 1.1.0 did: a multiplier of
  determinant 2 was taken, and the error came from the first computation that inverted it.
- ``extend_rectangular_matrix(check_unimodular=False)`` (v0.1 to v3.0.0), which returned a
  square matrix of whatever determinant came out, though its documentation promised
  determinant 1.  Nothing passed ``False``.

Consequences
------------

Every multiplier a translator holds can be reversed with integer powers, so every reduction
can be undone symbolically.  A caller choosing scale-invariants learns at once, and in their
own terms, when the choice cannot be completed.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestExtendFromWrittenInvariants::test_a_choice_no_basis_can_contain_is_refused_and_changes_nothing``
- ``tests/test_inverse_multiplier.py::TestExtendingToAUnimodularMatrix::test_a_matrix_with_no_such_extension_is_refused``
- ``tests/test_ode_translation.py::TestODETranslatorTraps::test_non_unimodular_multiplier_is_refused_at_construction``
