0046: A name desr makes follows its quantity; a name the caller gives is the caller's
=====================================================================================

:Status: Accepted
:Decided: 2026-11-16

Context
-------

A reduced system and the system it came from share a namespace in practice: a reader
compares their equations by eye, and ``desr.numerics`` maps values between them by name.
Prior to this decision, one spelling could stand for two quantities, and the results were
then wrong without an error.  Under the parameter scheme a unit was replaced by ``1`` by
name, so a dependent variable that shared a unit's name got a wrong equation.  A reduced
clock spelled ``t`` could denote the original time or a rescaled one, depending on an
option.  A clock column kept as an auxiliary was offered as a free direction when its
value was fixed by the clock, and recovering parameters from it gave wrong numbers.

Decision
--------

A name desr makes for a reduced symbol follows the quantity the symbol denotes.

- The reduced clock is called ``t`` only while it denotes the original time, as read from
  the clock's monomial.  A rescaled clock is called ``tau``.  A column of the basis that is
  ``t`` itself is taken as the clock, and is not also an auxiliary.
- An invariant that is one of the original symbols keeps that symbol's name.
  ``rename_unchanged_symbols`` in the naming scheme renames it instead.
- An auxiliary is always given a new name: it has a role the original symbol did not have.

A name desr makes never spells another quantity.  A name shared by two symbols that denote
the same quantity is allowed.  Refused, with an error that says what clashed, are

- a generated name that spells an original symbol denoting something else,
- one name for two columns,
- two SymPy symbols with one name and different assumptions, such as
  ``Symbol('s', positive=True)`` beside ``s``, and
- a naming-scheme entry that does not give a name, such as ``'2*u'``.

A name the caller gives is the caller's choice, and is not checked against the original
symbols.  A list of names for a key, such as ``{'dependents': ['n', 'p']}``, or an
explicit ``independent``, names those symbols whatever they denote, so a reduced system
can be written in the original letters again, with a rescaled clock still called ``t``.
Only the names desr makes are held to the rules above: the defaults, and the numbered
names it makes from a pattern, as ``{'parameters': 'n'}`` makes ``n_1, n_2, ...``.

Rejected
--------

- Naming the clock by the reduction scheme, or by whether the clock was rescaled by an
  identification.  Either renames a clock that still denotes ``t``.
- Keeping ``t`` for a rescaled clock.  The spelling ``t`` would then mean two quantities.
- Indexed clocks, ``tau_1``.  There is one clock.
- Refusing every original symbol shaped like a generated name.  It refuses every second
  reduction, and every model that has a symbol such as ``mu_1``.
- Checking the names a caller gives.  Writing a reduced system in the original letters is
  a legitimate thing to want, and a clash the caller chose is not an accident.
- Renaming silently on a clash, and refusing with a bare ``AssertionError``.

Consequences
------------

Wherever desr made the names, a reader can trust a
spelling across the two systems, and so can ``desr.numerics``.  Reducing a reduced system
changes nothing, or renames an auxiliary it carries.  A reduction can be refused for a
clash a caller did not expect, with an error naming both quantities.  A caller who reuses
the original letters on purpose takes on keeping the two systems apart.

Enforced by
-----------

- ``tests/test_unchanged_symbols.py::TestTheRule``
- ``tests/test_unchanged_symbols.py::TestTheSwitch``
- ``tests/test_ode_translation.py::TestTheClockIsNotAlsoAnAuxiliary``
- ``tests/test_ode_translation.py::TestGeneratedNameClashes``
- ``tests/test_ode_translation.py::TestExplicitNamesAreTheCallersChoice``
- ``tests/test_default_names.py::TestOneSpellingForTwoQuantitiesIsRefused``
- ``tests/test_default_names.py::TestOneNameForTwoColumnsIsRefused``
- ``tests/test_default_names.py::TestReducingAReducedSystemChangesNothing``
- ``tests/test_names.py::TestANameThatIsNotAName``

See also
--------

:doc:`/explanations/names`
