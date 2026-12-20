0048: The scaling matrix has full row rank, and a system with no symmetry has one with no rows
==============================================================================================

:Status: Accepted
:Decided: 2026-11-22

Context
-------

Hubert & Labahn assume a scaling matrix of full row rank from their Section 2.1 on
(:cite:`Hubert2013c`).  Their Proposition 5.1 finds the maximal scaling: with :math:`U` a
unimodular matrix such that :math:`U K` is in row Hermite normal form with exactly
:math:`r` zero rows, :math:`A` is the last :math:`r` rows of :math:`U`, and its column
Hermite form is :math:`[I_r, 0]`.  With no zero rows, :math:`r = 0` and :math:`A` has no
rows.

Prior to this decision, ``maximal_scaling_matrix`` wrote a row of zeros in that case,
because ``multiplier[-0:, :]`` is the whole matrix.  The translator counted the row as a
symmetry, chose an auxiliary for a scaling that scales nothing, and returned equations that
were false: release 2.0.3 reduced :math:`\mathrm{d}z/\mathrm{d}t = z + 1 + t` to
:math:`\mathrm{d}x_0/\mathrm{d}t = x_0 (t + 2)`, with :math:`x_0` standing for :math:`z`.

Decision
--------

- A system with no scaling symmetry has a :math:`0 \times n` scaling matrix.  Then
  :math:`r = 0`, every symbol is its own scale-invariant, there are no auxiliaries, and the
  reduction is the identity.  A reduced system has no symmetry left, so reducing it again
  returns it unchanged.
- A scaling matrix passed to ``ODETranslator`` must have full row rank.  A zero row, a
  repeated row and a row that combines others are refused alike: each would be counted as a
  symmetry while adding none.  A matrix with no rows is accepted.

Rejected
--------

- A row of zeros for a system with no symmetry, as releases 1.0.0 to 2.0.3 had, which
  counts as one symmetry.  Releases 1.0.0 and 1.1.0 then failed to reduce such a system at
  all; 2.0.0 to 2.0.3 reduced it to false equations.

Consequences
------------

The number of rows of a scaling matrix is the number of symmetries, :math:`r`, everywhere
desr counts it.

Enforced by
-----------

- ``tests/test_full_row_rank.py::TestProposition51::test_it_annihilates_the_exponent_matrix``
- ``tests/test_full_row_rank.py::TestASystemWithNoScalingSymmetry::test_the_reduction_is_the_identity``
- ``tests/test_full_row_rank.py::TestASystemWithNoScalingSymmetry::test_it_reports_no_symmetries``
- ``tests/test_full_row_rank.py::TestReductionIsIdempotent::test_reducing_it_again_returns_it_unchanged``
- ``tests/test_full_row_rank.py::TestAScalingMatrixMustHaveFullRowRank::test_each_is_refused``
- ``tests/test_full_row_rank.py::TestAScalingMatrixMustHaveFullRowRank::test_a_matrix_with_no_rows_is_accepted``

See also
--------

:doc:`/explanations/no_symmetry`
