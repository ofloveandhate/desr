0043: NumericTranslator is built from a reduced system, and nothing else
========================================================================

:Status: Accepted
:Decided: 2026-11-11

Context
-------

Prior to this decision, ``NumericTranslation(system, translator, reduced=None)`` took
three things that had to agree, with nothing making them agree.  A translator changed by a
column operation after it made a reduced system no longer describes that system, and the
mismatch gave numbers, not an error.  Where the reduced system was missing, its layout was
worked out by matching column counts, which was wrong in two ways: a partially normalised
reduction keeps fewer symbols than the multiplier has columns, and a normalised general
reduction has as many symbols as the parameter reduction of the same system.

Decision
--------

``NumericTranslator(reduced)``, or ``reduced.numeric_translator()``, takes the reduced
system alone.  The reduced system carries the whole change of variables
(:doc:`0035-a-reduced-system-carries-the-record-of-how-it-was-made`): its
``forward_monomials`` cover every column of the multiplier, so their exponent vectors are
the multiplier, reconstructed exactly.  A system with no such record, an original system
or one assembled by hand, is refused, with a message saying why.

Rejected
--------

- ``NumericTranslation(system, translator, reduced=None)`` (v2.0.0 to v2.0.3), for the
  reason above.
- Building the numeric translator from the translator.  A translator can have moved on
  since it made the reduced system in hand, and would answer for another reduction.

Consequences
------------

The numbers are those of the reduction in hand.  ``reduced.numeric_translator()`` needs no
import of its own, and numpy is loaded only then.

Enforced by
-----------

- ``tests/test_numerics.py::TestTheNumericTranslatorNeedsOnlyTheReduction::test_the_reduced_system_makes_one``
- ``tests/test_numerics.py::TestTheNumericTranslatorNeedsOnlyTheReduction::test_a_translator_adjusted_afterwards_cannot_reach_it``
- ``tests/test_numerics.py::TestTheNumericTranslatorNeedsOnlyTheReduction::test_a_system_with_no_record_is_refused``
- ``tests/test_numerics.py::TestTheNumericTranslatorNeedsOnlyTheReduction::test_the_matrices_come_from_the_record``
