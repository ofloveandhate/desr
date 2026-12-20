0041: A translator is built from the one system it translates, and no public method takes a system
===================================================================================================

:Status: Accepted
:Decided: 2026-11-11
:Supersedes: :doc:`0014-the-translator-held-only-the-matrices-and-took-the-system`

Context
-------

The scaling matrix :math:`A` and its multiplier :math:`V` are indexed by position: column
:math:`i` is the :math:`i`-th symbol of the system they were computed from.  Prior to this
decision a translator held only the matrices and could be handed any system, and a
different system, or the same one reordered, was reduced with monomials that are not
invariant under its scaling.
A check on the system passed in can compare symbols and their order, but it is a guard
on a mistake the interface invites.

Decision
--------

- ``ODETranslator(system)`` builds the translator from the system it reduces and keeps a
  copy of it.  Changing the system afterwards changes nothing the translator reports.
- ``ODETranslator(system, scaling_matrix=A)`` reduces by a scaling of one's own.  A matrix
  without the independent variable's column is taken to have a zero there, a scaling that
  leaves the clock alone.
- No public method takes a system, a symbol order or an index into one.  ``translate()``
  and its options describe the reduction of the translator's own system, and the options
  are keyword-only, so a system passed where one used to go is refused.
- Anything declared on a system, physical dimensions among them, is declared before the
  translator is built.

Under this interface a translator cannot be pointed at a system it was not built from.

Rejected
--------

- A check on a system passed to each method.  It is what 2.0.2 did, and it guards against
  a mistake the interface need not allow.
- A public constructor from a bare matrix.  It survives as the private
  ``ODETranslator._from_matrix``, for the deflated scaling the dependent-variable scheme
  reduces with.
- A translator that follows later changes to the system.  The matrices describe the system
  as it was, and reordering it alone re-points every column; a copy makes plain that the
  translator describes the system it was given.

Consequences
------------

A translator is built after the system is complete, and a change to the system means a
new translator.  ``ODESystem.translator()`` is the short way to build one.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_no_public_method_takes_a_system``
- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_changing_the_system_afterwards_changes_nothing``
- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_a_scaling_matrix_of_ones_own``
- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_a_scaling_written_without_the_independent_variable``
- ``tests/test_ode_translation.py::TestTheTranslatorRemembersItsSystem::test_the_remembered_system_is_a_copy``
- ``tests/test_ode_translation.py::TestTheTranslatorRemembersItsSystem::test_dimensions_have_to_be_declared_before_the_translator_is_built``
- ``tests/test_ode_translation.py::TestTheReportsTakeNoSymbols::test_none_takes_an_argument``
