0042: Normalisation is a choice of units, a scale-invariant k t is the clock, and both can be declined
======================================================================================================

:Status: Accepted
:Decided: 2026-11-11
:Supersedes: :doc:`0018-the-general-scheme-normalised-nothing-and-kept-the-clock`

Context
-------

An auxiliary :math:`x` that is a monomial in the parameters alone is constant along every
solution: its logarithmic derivative is a combination of its symbols' logarithmic
derivatives, and a parameter's is 0.  A constant can be normalised: adopted as the unit of
its dimension, it measures 1, and the choice is a choice of units.  An auxiliary that
involves a variable moves, and cannot be a unit.

A scale-invariant :math:`\tau = k t`, with :math:`k` a monomial in the parameters,
satisfies :math:`t \, d\tau/dt = \tau`, so :math:`t \, d/dt = \tau \, d/d\tau`.
Hubert & Labahn write the reduced system in :math:`t` only through :math:`t \, d/dt`
(:cite:`Hubert2013c`, Theorem 6.5), so it can be written against :math:`\tau`, which is
time in other units.  Only the first power of :math:`t` qualifies: :math:`k t^2` and
:math:`k/t` are not.

Decision
--------

- By default, ``normalise_parameters=True``, every auxiliary that is a monomial in the
  parameters alone is normalised, under every scheme.  A moving auxiliary is kept: the
  enzyme chain's general reduction keeps ``xi_1 = x``.
- The substitutions write each original symbol as a monomial in the reduced symbols,
  through :math:`V^{-1}`.  In the units the reduction chose, some original symbols come out
  as numbers, and ``normalisations`` records them: for Michaelis–Menten the substitutions
  give ``e_0 = mu_2`` and ``k_1 = 1/(mu_1*mu_2)``, so with ``mu_1`` and ``mu_2`` as units,
  ``{e_0: 1, k_1: 1}``.  These are consequences of the units, not statements about the
  symbols.
- By default, ``rescale_clock=True``, a scale-invariant :math:`k t` is the clock in place of
  :math:`t`.
- With both steps, the general scheme gives the parameter scheme's system wherever that
  scheme applies.  With both declined, it gives Hubert & Labahn's reduction exactly.

Rejected
--------

- Normalising nothing under the general scheme by default (:doc:`0018-the-general-scheme-normalised-nothing-and-kept-the-clock`).
  The reduction listed parameters its equations never used, and kept two clocks.
- Normalising only under the parameter scheme, which makes normalisation all or nothing.
- Taking :math:`k t` as the clock only when normalising happened to make :math:`k` equal
  to 1, and otherwise keeping both :math:`t` and :math:`k t`.  The change of clock does
  not depend on the normalisation.
- The name ``identify_indep_var`` for the clock step, before it was released: the step
  takes :math:`k t` as the clock, and identifies nothing with :math:`t`.
- Reading a normalisation such as ``k_2_3: 1`` as a claim about :math:`k_{23}`, which has
  dimension 1/time and cannot equal a number.

Consequences
------------

The default reduction keeps no constant auxiliary and has one clock.  Normalising discards
numbers: a reduced system no longer determines the original values, and recovering them
needs the values of the normalised symbols, which ``desr.numerics`` asks for.

Enforced by
-----------

- ``tests/test_scheme_equivalence.py::TestWithBothStepsOffItIsHubertAndLabahn::test_example_6_6``
- ``tests/test_scheme_equivalence.py::TestTheGeneralSchemeWithBothStepsIsTheParameterScheme::test_they_are_the_same_system_up_to_names``
- ``tests/test_scheme_equivalence.py::TestTheGeneralSchemeWithBothStepsIsTheParameterScheme::test_with_a_step_declined_they_differ``
- ``tests/test_ode_translation.py::TestDimensionTable::test_the_units_are_the_auxiliaries_and_the_rest_are_scale_invariant``
- ``tests/test_random_systems.py::TestTheClockAndTheParametersOfAGeneralReduction``
- ``tests/test_vocabulary.py::TestStoredProvenance::test_the_parameter_scheme_records_itself``

See also
--------

:doc:`/explanations/three_schemes`
