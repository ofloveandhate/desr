0051: The original time is recovered from its monomial, not read off the reduced clock
======================================================================================

:Status: Accepted
:Decided: 2026-11-23

Context
-------

Hubert & Labahn's reduced system and its auxiliary equation involve :math:`t` only through
:math:`t \, d/dt` (:cite:`Hubert2013c`, Theorem 6.5), so if :math:`(x(t), y(t))` solves
them, so does :math:`(x(c t), y(c t))` for any constant :math:`c`.  Their Theorem 6.5
carries the constant: from a reduced solution, :math:`t^{-1} \tilde z_0(t)` is a nonzero
constant :math:`c`, and the original solution is :math:`z(t) = [\tilde z_1(c t), \ldots]`.
A reduced solution made by translating an original trajectory forward has :math:`c = 1`.
One integrated from initial values of its own has whatever :math:`c` those values imply,
and nothing in it says :math:`c` is 1.

Decision
--------

``reverse`` computes the original time from the reduced values, through the monomial that
writes :math:`t` in the reduced symbols, whatever :math:`c` is.  It returns the reduced
clock as the original time only where the two agree.

Rejected
--------

- Taking the reduced clock as the original time whenever it denotes :math:`t`.  For a
  reduced solution with :math:`c \ne 1` that gives the right values at the wrong times,
  with no error.

Consequences
------------

A reduced system can be integrated from any initial values and translated back, and the
original solution comes out on the original clock.

Enforced by
-----------

- ``tests/test_numerics_series.py::TestAReducedSolutionWhoseClockIsNotTheOriginalTime::test_with_another_c_the_original_time_is_c_times_the_clock``
- ``tests/test_numerics_series.py::TestAReducedSolutionWhoseClockIsNotTheOriginalTime::test_with_c_one_the_clock_comes_back_as_given``
- ``tests/test_numerics_series.py::TestAReducedSolutionWhoseClockIsNotTheOriginalTime::test_a_single_point_is_treated_the_same_way``
