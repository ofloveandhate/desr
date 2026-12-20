0021: A name says what the thing is
===================================

:Status: Accepted
:Decided: 2026-04-17
:Supersedes: :doc:`0011-the-exponent-matrix-was-called-power-matrix`, :doc:`0013-the-translator-was-called-odetranslation`

Context
-------

Prior to this decision, desr's interface had names that did not say what the thing was:
``power_matrix`` for the matrix of exponents, ``ODETranslation`` for the object that
translates, and ``invariants()`` for one of two things an invariant can be.  On the
translator ``invariants()`` returned expressions in the original symbols; on the numeric
side the same word meant the reduced symbols.  Code that used both could not tell from the
name which it had.

Decision
--------

A name says what the thing is.

- A matrix is named for what it holds: ``exponent_matrix``, the matrix of exponents.
  "Power" would also name a physical dimension, which desr works with.
- A class is named for what it is.  ``ODETranslator`` and ``NumericTranslator`` are things
  that translate; the act is ``translate()``, and its result is a reduced system.
- The two faces of an invariant have two names.  ``invariant_monomials`` gives the
  expressions in the original symbols, ``invariant_names`` the reduced symbols that stand
  for them, and likewise ``auxiliary_monomials`` and ``auxiliary_names``.  Each invariant
  is a Laurent monomial: a column of the Hermite multiplier is a vector of integer
  exponents, one for each original symbol, so the invariant is the product of the symbols
  raised to those exponents, negative ones included.
- A mapping is a dict keyed by the reduced symbol: ``named_symbols`` gives each one's
  monomial, ``symbol_kinds`` its kind.
- A direction is named, not numbered: ``forward_monomials``, ``reverse_monomials``.
- A count is ``num_*``.
- ``require_*`` is something the caller asserts (``require_same_dimension``); a noun phrase
  is something the library reports (``symbols_that_must_not_be_zero``).  "That must not
  be zero" is a report of a condition; "that cannot be zero" would be false, since such a
  symbol can be zero where the reduction is singular.

Rejected
--------

- The bare ``invariants()`` and ``auxiliaries()``, released in 0.1 to 1.1.0.  The word
  named different things on the two classes.
- ``symbols_assumed_nonzero``.  "Assume" is SymPy's word for an assumption the user sets.
- Renaming "translation" in prose.  It is the right word for the act.

Consequences
------------

A reader can tell from a name whether it gives monomials or symbols, and which direction
of a reduction it concerns.  Every rename was made without an alias, so code written for
an earlier release fails where it uses an old name rather than receiving something else.

Enforced by
-----------

- ``tests/test_vocabulary.py::TestMonomialsVersusNames::test_the_bare_words_are_gone``
- ``tests/test_vocabulary.py::TestMonomialsVersusNames::test_every_invariant_is_a_monomial``
- ``tests/test_vocabulary.py::TestMonomialsVersusNames::test_monomials_are_expressions_and_names_are_symbols``
- ``tests/test_vocabulary.py::TestForwardAndReverseMeanTheSameOnBothClasses``
- ``tests/test_ode_translation.py::TestWhichVocabularyEachReportSpeaks``
