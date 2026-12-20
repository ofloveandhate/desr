0002: Translation is exact: expressions are SymPy's, and the matrices are integer matrices
==========================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A reduction is a change of variables by integer exponents.  The multiplier :math:`V` is
unimodular, and the way back needs :math:`W = V^{-1}` to be an integer matrix too.  The
reduced rates are rational functions that are substituted into, simplified, compared and
printed.

Decision
--------

- Expressions and systems are SymPy expressions.
- The exponent, scaling and Hermite matrices are SymPy matrices of integers, and the
  Hermite forms are computed in exact integer arithmetic
  (:doc:`0022-flint-computes-the-hermite-normal-form`).
- :math:`W` is computed only after checking :math:`|\det V| = 1`.
- A coefficient in a rate enters no matrix, so a floating-point coefficient is carried as
  written and changes nothing the scaling computes.
- numpy is used only in ``desr.numerics``, which evaluates reductions at numbers.

Rejected
--------

- The form desr had before its first release, in 2016 and 2017: numpy arrays of 64-bit
  integers, with :math:`W` computed as a floating-point inverse, cast to integers, and
  checked against the floating-point result.  A floating-point inverse is exact only while
  the entries of :math:`V` are small.  For a unimodular 3 by 3 matrix with entries up to
  about :math:`10^5` it is off by nearly 1, and the check fails on a valid multiplier.
  The matrices were moved to SymPy in 2017 (ba72619, 86f785d).

Consequences
------------

A reduction is the same on every machine, and a result can be compared with a stated one
by equality.  The reduced exponents are exactly those of :math:`V` and :math:`W`.
``import desr`` does not load numpy (:doc:`0027-import-desr-gives-the-whole-workflow`).

Enforced by
-----------

- ``tests/test_inverse_multiplier.py::TestTheBlocksOfTheInverseMultiplier::test_an_integer_inverse_needs_determinant_one``
- ``tests/test_ode_translation.py::TestODETranslatorTraps::test_non_unimodular_multiplier_is_refused_at_construction``
- ``tests/test_namespace.py::TestWhatImportDesrLoads::test_importing_desr_does_not_load_numpy_or_scipy``
