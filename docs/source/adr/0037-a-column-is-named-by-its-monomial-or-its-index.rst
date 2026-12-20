0037: A column is named by its monomial or by its index, and adding columns multiplies monomials
================================================================================================

:Status: Accepted
:Decided: 2026-10-30

Context
-------

A caller changes a reduction's scale-invariants by column operations on the multiplier
:math:`V`.  A column of :math:`V` is an exponent vector, and an exponent vector is a
monomial: the column :math:`(-1, -1, 1, 0, 0, 0, 0)^T` over :math:`e_0, k_1, k_2, \ldots`
is :math:`k_2 / (e_0 k_1)`.  Prior to this decision the operations took column numbers
only, and a call such as ``multiplier_add_columns(7, 2, 1)`` had to be worked out by hand.

Decision
--------

- ``multiplier_add_columns``, ``multiplier_swap_columns`` and ``multiplier_negate_column``
  take a column as a SymPy expression, a string, or an index.  ``column_of``,
  ``column_names`` and ``forward_monomials`` say what each column holds.  A monomial names
  the column that holds it now; an index holds onto a column while operations change its
  monomial, which is what chaining operations on one column wants.
- ``multiplier_add_columns(i, j, power=1)`` adds ``power`` times column :math:`j` to column
  :math:`i`, so it multiplies the monomials:
  :math:`\text{invariant}_i \leftarrow \text{invariant}_i \cdot \text{invariant}_j^{\,\text{power}}`.
  ``power=-1`` divides.
- ``extend_from_invariants`` takes the chosen scale-invariants written out, ``'k_m1/k_2'``,
  and refuses by name a choice that is not a monomial, names a symbol the scaling does not
  act on, has a fractional power, or contains SymPy's ``E`` where a symbol ``E`` was meant.
  It still accepts an exponent matrix.

The rows of an exponent matrix are positions in the symbol order, so the same matrix means
another monomial after a reorder: one built for ``h*p/d`` under the order
``K, d, h, k, r, s`` denotes ``k*p/r`` under ``s, r, k, h, d, K``.  A written monomial does
not change meaning.

Rejected
--------

- Indices only (v0.1 to v2.0.3).  Every operation needed a lookup first.
- Monomials only.  An index is what holds onto a column across a chain of operations.
- The argument name ``alpha`` (v1.0.0 to v1.1.0).  The argument is a power, not a factor;
  the factor is :math:`\text{invariant}_j^{\,\text{power}}`.
- ``extend_from_invariants(..., variables=...)`` (v2.0.0 to v2.0.3), for a translator
  without a system.  A translator is now built from its system.
- Dropping a symbol the scaling does not act on, which turns a misspelt name into another
  scale-invariant without an error.

Consequences
------------

A column operation reads as what it does, ``multiplier_add_columns('k_2/(e_0*k_1)',
'k_m1/(e_0*k_1)', power=-1)``, and a monomial that is no longer a column after an operation
is refused with the list of the columns there are.

Enforced by
-----------

- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_adding_multiplies_the_monomials``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_an_expression_a_string_and_an_index_are_one_column``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_a_column_is_named_by_what_it_holds_now``
- ``tests/test_columns_by_monomial.py::TestColumnsByMonomial::test_a_monomial_that_is_no_column_is_refused_with_the_ones_there_are``
- ``tests/test_ode_translation.py::TestColumnLookup``
- ``tests/test_ode_translation.py::TestExtendFromWrittenInvariants::test_the_exponent_matrix_does_not_survive_a_reorder``
- ``tests/test_ode_translation.py::TestExtendFromWrittenInvariants::test_an_unknown_symbol_is_refused_rather_than_ignored``
- ``tests/test_ode_translation.py::TestExtendFromWrittenInvariants::test_a_fractional_power_is_refused_with_a_reason``
