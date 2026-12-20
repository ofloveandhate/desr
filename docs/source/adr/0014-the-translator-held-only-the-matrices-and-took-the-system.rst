0014: The translator held only the matrices, and its methods took the system
============================================================================

:Status: Superseded by :doc:`0041-a-translator-is-built-from-the-system-it-translates`
:Decided: Reconstructed

Context
-------

A reduction needs a system and its scaling: the scaling matrix :math:`A`, its column
Hermite multiplier :math:`V`, and the symbols whose columns they index.

Decision
--------

The translator held only the matrices and the symbol order:
``ODETranslation(scaling_matrix, variables_domain=None)``, later ``ODETranslator``, with
``from_ode_system(system)`` building it from a system's maximal scaling.  The system was
passed again to each method that needed it, ``translate(system)`` among them.  The form
was in releases 0.1 to 2.0.3.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

One translator could be applied to any system, and the columns of :math:`A` and
:math:`V` are indexed by position, so a system that was not the one the translator was
built from reduced with monomials that are not invariant under its own scaling.  Through
2.0.1 the only check was the number of symbols: a translator built from the
predator-prey system and handed another nine-symbol system returned a reduced system with
three parameters and no error, and so did the same system reordered after the translator
was built.  2.0.2 refused a system with other symbols or another order, and a translator
built from a bare matrix, which had no symbols to compare, kept the count check alone.

Enforced by
-----------

- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_a_system_passed_where_one_used_to_go_is_refused``
- ``tests/test_ode_translation.py::TestATranslatorIsBuiltFromItsSystem::test_no_public_method_takes_a_system``
