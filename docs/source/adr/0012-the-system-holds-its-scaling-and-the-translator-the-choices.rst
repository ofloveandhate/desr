0012: A system holds its scaling, and a translator holds the choices that make a reduction
==========================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

The maximal scaling of a system is fixed by its equations: any other matrix with the same
property is :math:`U^* A` for a unimodular :math:`U^*` (:cite:`Hubert2013c`, Sect. 5),
and the row Hermite normal form picks one.  A reduction is not fixed by them.  The Hermite
multiplier is not unique (Proposition 2.3(i)), and the scheme, the normalisation and the
names are choices.

Decision
--------

- ``ODESystem`` holds the equations, and computes from them ``exponent_matrix()`` and
  ``maximal_scaling_matrix()``.
- The translator holds the scaling matrix, the multiplier and its inverse, and everything
  chosen: the multiplier, the column operations made on it, the naming scheme.  It
  produces the reduced system.
- A system can have several translators, each its own reduction, and building or changing
  one changes neither the system nor the others.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

The same system can be reduced in several ways side by side.  How the translator gets its
system has changed
(:doc:`0014-the-translator-held-only-the-matrices-and-took-the-system`,
:doc:`0041-a-translator-is-built-from-the-system-it-translates`); the split between what
the equations fix and what is chosen has not.

Enforced by
-----------

- ``tests/test_full_row_rank.py::TestProposition51::test_it_is_maximal``
- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_the_constructor_takes_a_system_and_not_a_matrix``
- ``tests/test_random_systems.py::TestIsolatingTheClock::test_another_translator_for_the_same_system_is_not_touched``
