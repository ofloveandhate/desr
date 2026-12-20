0023: desr.numerics recovers original values only from enough known values
==========================================================================

:Status: Accepted
:Decided: 2026-09-10

Context
-------

Going forward, a reduced symbol's value is its monomial evaluated at the original values.
Coming back is not determined by the reduced values alone.  A reduced system is shared by a
family of original systems, one for each choice of the :math:`r` units, and the
normalisation that chose them set :math:`r` numbers aside: in the reduction's units each
normalised auxiliary is 1, which says nothing of its value in the caller's units.

Decision
--------

- ``forward(values)`` evaluates each reduced symbol's monomial.
- ``reverse(values, known_values=...)`` recovers the original values from the reduced ones
  and enough known original values to fix the units.  It never takes a normalised
  auxiliary's 1 as its value in the caller's units.  Any number of known values is
  accepted: the system is solved on an independent subset, and every value is held to the
  answer.
- Too few known values raise ``InsufficientKnownValues``, naming the rescaling the given
  values cannot see and the symbols whose values would fix it.  For Michaelis–Menten,
  knowing only :math:`k_2` leaves the rescaling of :math:`e_0, c, s` by :math:`\lambda`
  and :math:`k_1` by :math:`1/\lambda`, and the message asks for one of those.  Values
  that disagree raise ``ConflictingKnownValues``, naming the value the others contradict
  and what they imply instead.
- A point and a series are different problems, told apart by the shape of the reduced
  values.  At a point a dependent's value is a number like any other and can be a known
  value.  Over a series a dependent is a function of time, and a single value for it is
  refused: the series already says how it varies.
- Known values are values at a point on a solution.  A system's ``parameter_values`` are
  the values of its parameters, which hold everywhere
  (:doc:`0038-a-number-stated-for-a-symbol-is-its-value`).

Rejected
--------

- Taking a normalised auxiliary's 1 as its value.  The result is a rescaled system wearing
  the original's symbols: right-looking numbers for the wrong system, with nothing to show
  it happened.
- Dividing a known value of a dependent by its reduced value along a series, before any
  release.  The recovered auxiliaries then drifted along the trajectory, and every
  recovered constant came back as an array of different numbers, without an error.

Consequences
------------

Recovering an original system takes as many independent known values as the reduction has
symmetries, and the messages say which values would serve.

Enforced by
-----------

- ``tests/test_numerics.py::TestNumericTranslator::test_too_few_says_what_is_free``
- ``tests/test_numerics.py::TestNumericTranslator::test_none_at_all``
- ``tests/test_numerics.py::TestNumericTranslator::test_degenerate_pair_is_insufficient_not_conflicting``
- ``tests/test_numerics_series.py::TestTheReducedSystemIsTheDynamicsOfItsMonomials``
- ``tests/test_numerics_series.py::TestASeriesThatStartsAtZero``
- ``tests/test_numerics_series.py::TestWhatASeriesIsToldWhenNoConstantCanHelp``
