0018: The general scheme was Hubert & Labahn's reduction, normalising nothing and keeping the clock
===================================================================================================

:Status: Superseded by :doc:`0042-normalisation-is-a-choice-of-units`
:Decided: Reconstructed

Context
-------

Hubert & Labahn's general reduction (:cite:`Hubert2013c`, Theorem 6.5) keeps the
independent variable :math:`t` and writes the system in the :math:`n + 1 - r`
scale-invariants and the :math:`r` auxiliaries, the auxiliaries following by quadrature.
The parameter scheme normalises every auxiliary.

Decision
--------

``translate_general`` gave Hubert & Labahn's reduction: every auxiliary kept as a symbol,
:math:`t` kept, and a scale-invariant :math:`k t` kept as a variable beside it.
Normalisation was all or nothing: the parameter scheme normalised every auxiliary and the
general scheme none.  The form was in releases 0.1 to 2.0.3; from 1.1.0,
``include_aux_vars=False`` dropped every auxiliary.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

An auxiliary in the parameters alone is constant, and the general reduction listed it as a
parameter that none of its equations used.  In 2.0.3 the general reduction of the
predator-prey system has six parameters, of which the equations use three, and two clocks:
:math:`t`, and a variable :math:`y_3` with :math:`dy_3/dt = y_3/t`.

Enforced by
-----------

- ``tests/test_scheme_equivalence.py::TestWithBothStepsOffItIsHubertAndLabahn::test_example_6_6``
- ``tests/test_scheme_equivalence.py::TestWithBothStepsOffItIsHubertAndLabahn::test_example_6_4``
