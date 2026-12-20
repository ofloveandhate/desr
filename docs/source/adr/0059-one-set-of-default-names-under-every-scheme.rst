0059: One set of default names under every scheme, each kind counted from 1
===========================================================================

:Status: Accepted
:Decided: 2026-12-15
:Supersedes: :doc:`0019-default-names-depended-on-the-scheme`

Context
-------

Under :doc:`0019-default-names-depended-on-the-scheme` a name said which scheme had run.
A column operation, or an option such as ``normalise_parameters=False``, that changed the
scheme renamed every symbol of a reduction, though most of them denoted the same
quantities as before.  Indices were column numbers, so a reader could meet ``_3`` with no
``_1``, and an index of ``0`` met the names of initial values.

Decision
--------

There is one set of default names, ``DEFAULT_NAMING_SCHEME``, the same under every
reduction scheme:

- ``kappa_i`` for the invariants in the parameters alone, and ``nu_i`` for those that
  involve a variable,
- ``mu_i`` for the auxiliaries in the parameters alone, and ``xi_i`` for the others,
- ``tau`` for a clock the reduction rescales, and
- the suffix ``_tilde`` for a reduced abbreviation.

Names are made in one place, and a column is named by the role it has in the default
reduction of the system, whatever scheme actually runs.  An index counts within a kind,
from ``1``, without gaps: the column taken as the clock and a symbol kept under its own
name use no number.  The column number of a symbol is given by ``column_of``, not by its
name.  A naming scheme that gives one pattern to two kinds is refused when it is set.

Rejected
--------

- ``x`` and ``y`` as the defaults of some schemes.  They remain available as a naming
  scheme, and ``x`` would meet the names of initial values, ``x_0``.
- Indices from ``0``, for the same reason.
- Keeping the gaps.  They were kept in 3.0 so that an index named one column in every
  variant of a reduction, but a reader sees ``_3`` with no ``_1``, and ``column_of`` gives
  the column.
- One counter shared by every kind (``x_1, x_2, ...`` for all auxiliaries).  Not chosen;
  the refusal of one pattern for two kinds keeps it possible.
- Preferring the previous clock after a column operation.  The role in the default
  reduction decides.
- Generated names without an underscore, ``nu0``.  They were typeset like ``nu_0`` and did
  not read back from TeX.

Consequences
------------

An option changes the reduction and not the names: ``normalise_parameters=False`` gives
the same ``kappa_i`` as the default reduction, and adds ``mu_i`` for the auxiliaries it
keeps.  A default reduction, rebuilt from its equations alone and reduced again, comes back
with every name unchanged.  A column operation can renumber a column it did not touch,
since the count within a kind changes; that is a consequence of changing the invariants.

Enforced by
-----------

- ``tests/test_default_names.py::TestEveryNameSaysWhatItsColumnIs``
- ``tests/test_default_names.py::TestEachKindIsNumberedFromOneWithoutGaps``
- ``tests/test_default_names.py::TestAnOptionRenamesNothing``
- ``tests/test_default_names.py::TestTheSchemesAgree``
- ``tests/test_default_names.py::TestOneClockRule``
- ``tests/test_default_names.py::TestTwoKindsCannotShareAPattern``

See also
--------

:doc:`/explanations/names`
