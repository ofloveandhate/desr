0017: The dependent-variable scheme keeps the clock by deleting its row and its column from the multiplier
==========================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

When the column of :math:`A` for the independent variable :math:`t` is zero, the scaling
leaves :math:`t` alone.  Hubert & Labahn reduce such a system with the scaling of the
other symbols only, :math:`t` appearing in the rates but not scaled, and keep :math:`t`
as the clock of the reduced system (:cite:`Hubert2013c`, Sect. 6.1, Theorem 6.3).
desr computes :math:`A` and :math:`V` with a column for :math:`t`.

Decision
--------

When :math:`V` has one column that is the unit vector for :math:`t`, and no other column
has an entry in :math:`t`'s row, desr deletes that row and that column.  Call the result
:math:`V'`, and :math:`A'` the scaling matrix without :math:`t`'s column.  Every other
column :math:`v` of :math:`V` has :math:`v_t = 0`, and :math:`A`'s column for :math:`t`
is zero, so :math:`A' V' = [H, 0]`; expanding :math:`\det V` along the deleted column
gives :math:`|\det V'| = 1`.  :math:`V'` is then a Hermite multiplier of :math:`A'`, and
the reduction of Theorem 6.3 is made with :math:`A'`, :math:`V'` and
:math:`W' = V'^{-1}`, with :math:`t` as the clock.  ``dep_var_herm_mult`` and
``dep_var_inv_herm_mult`` give :math:`V'` and :math:`W'`, and the private
``ODETranslator._from_matrix`` builds the translator of the deflated scaling.

Where :math:`V` has no such column, the deflation is refused with the columns that
involve :math:`t`, and ``scheme()`` gives the multiplier to the general scheme
(:doc:`0036-the-multiplier-decides-the-scheme`).

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

The reduced system keeps the original clock.  Until December 2026 the deflation did not
check that the column it deleted was :math:`t` alone: after adding a parameter
:math:`b`'s column into the clock's, the reduction dropped :math:`b` with the column and
returned the system for :math:`t`, while ``substitutions()`` described the clock
:math:`b t` (#89).

Enforced by
-----------

- ``tests/test_inverse_multiplier.py::TestTheBlocksOfTheInverseMultiplier::test_the_deflation_is_of_the_systems_own_independent_variable``
- ``tests/test_scheme_equivalence.py::TestTheGeneralSchemeOnADependentVariableSystem::test_it_is_the_dependent_variable_scheme_up_to_names``
- ``tests/test_default_names.py::TestAColumnOperationThatBuildsIntoTheClocksColumn::test_the_clock_b_t``
- ``tests/test_default_names.py::TestAColumnOperationThatBuildsIntoTheClocksColumn::test_the_dependent_variable_scheme_says_why_it_cannot``

See also
--------

:doc:`/explanations/three_schemes`
