0001: The reduction is Hubert & Labahn's: the scaling is the left kernel of the exponent matrix, and the reduced symbols are read off a Hermite multiplier
==========================================================================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A system of rational differential equations, with parameters, is to be reduced by its
scaling symmetries.  That takes three things: the symmetries, a choice of scale-invariants
to be the new symbols, and the way back to the original symbols.  :cite:`Hubert2013c` give
each of them as a computation on integer matrices, with the section read off the Hermite
multiplier of the scaling matrix and its inverse rather than supplied by hand.

Decision
--------

desr computes the three as Hubert & Labahn do.

- **The exponent matrix** :math:`K`.  A scaling of :math:`(t, z)` is a symmetry of
  :math:`dz/dt = G(t, z)` exactly when every component of :math:`t z^{-1} G(t, z)` is
  invariant (:cite:`Hubert2013c`, Sect. 6.2), so for each dependent variable :math:`x`
  with rate :math:`f` desr takes the rational function :math:`t f / x`.  For a rational
  function :math:`p/q` it picks an exponent :math:`w` in the support of :math:`p` or
  :math:`q`, and takes the vectors :math:`v - w` for the other exponents :math:`v` in
  those supports (Sect. 5).  :math:`K` has these vectors as columns, for every function,
  and a row for each symbol.  desr takes :math:`w = 0` when :math:`p` or :math:`q` has a
  constant term, and otherwise a term of :math:`q`; whether :math:`A K = 0` does not
  depend on :math:`w` (Sect. 5).
- **The scaling matrix** :math:`A`.  With :math:`U` unimodular and :math:`U K` in row
  Hermite normal form with :math:`r` zero rows, :math:`A` is the last :math:`r` rows of
  :math:`U` (Proposition 5.1), which desr then puts in row Hermite normal form.  An
  integer matrix :math:`B` has :math:`B K = 0` exactly when :math:`B = M A` for an integer
  :math:`M`, so :math:`A` is the maximal scaling.  This is
  ``ODESystem.maximal_scaling_matrix``.
- **The reduction.**  With :math:`V = [V_i, V_n]` a column Hermite multiplier of
  :math:`A`, :math:`A V = [H, 0]`, and :math:`W = V^{-1}`, the :math:`n - r` components
  of :math:`z^{V_n}` are a generating set of rational invariants, and any rational
  invariant is written in them by substituting :math:`z^{V_n W_d}` for :math:`z` (Theorem
  4.2).  The :math:`r` components of :math:`z^{V_i}` are the auxiliaries (Sect. 6.1).  The
  translator holds :math:`A`, :math:`V` and :math:`W`, and gives the rewrite rules, the
  moving frame and the rational section as well as the reduced system.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

Every step is a computation on integer matrices whose result can be checked against its
definition: :math:`A K = 0`, :math:`A V = [H, 0]`, :math:`V W = I`.  The symmetries
found are those of the rational functions :math:`t f / x`, so a symmetry that is not a
scaling is not found.  Hubert & Labahn's examples can be run as tests.

Enforced by
-----------

- ``tests/test_full_row_rank.py::TestProposition51::test_it_annihilates_the_exponent_matrix``
- ``tests/test_full_row_rank.py::TestProposition51::test_it_is_maximal``
- ``tests/test_random_systems.py::TestEveryRowOfTheScalingMatrixIsASymmetry::test_by_the_definition_of_a_scaling_symmetry``
- ``tests/test_hubert_labahn.py::TestExample24::test_desr_computes_the_paper_multiplier``
- ``tests/test_hubert_labahn.py::TestExample66::test_the_scaling_matrix_matches``
- ``tests/test_hubert_labahn.py::TestExample66::test_the_invariants_match``
- ``tests/test_inverse_multiplier.py::TestRewriteRulesAndTheMovingFrame::test_the_moving_frame_undoes_the_scaling``

See also
--------

:doc:`/explanations/three_schemes`
