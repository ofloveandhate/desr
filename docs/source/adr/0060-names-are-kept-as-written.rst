0060: Names are kept as written, and every name to_tex writes reads back
========================================================================

:Status: Accepted
:Decided: 2026-12-15

Context
-------

Models from the literature use names such as ``x1``, ``x_1``, ``p53``, ``Wee1`` and
``totalCdc25``.  SymPy's printer typesets ``x1`` and ``x_1`` alike, as :math:`x_{1}`, and
prior to this decision a system holding both lost an equation when its TeX was read back.
The printer also restyles some names, ``xdot``, ``xhat``, ``Alpha`` and ``k_max`` among
them.

Decision
--------

desr never interprets a name: ``x1`` and ``x_1`` are two symbols.  ``to_tex`` writes names
itself, from the same table the TeX reader uses, so every name it writes reads back to the
same symbol.

- ``x_1`` is typeset with a subscript.
- A name whose first part ends in digits is set upright, ``\mathrm{x1}``.
- The suffixes ``_tilde``, ``_hat`` and ``_bar`` become accents, and read back.
- Generated names are subscripted, ``kappa_1``.

Treating digits as subscripts, or subscripts as digits, is an explicit opt-in pair,
``digits_as_subscripts`` and ``subscripts_as_digits``.

Rejected
--------

- SymPy's shorthand, in which ``x1`` is ``x_1``.  It turns ``totalCdc25`` into a symbol
  with a subscript it did not have.
- Treating trailing digits as an index for one-letter stems only.  It fails on reaction
  networks, where ``Xs2`` is a word, ``Y3`` an index, and ``p53`` and ``Wee1`` names.  No
  rule on the name alone separates an index from a word.

Consequences
------------

``to_tex`` followed by ``from_tex`` gives back the system, names included.  A name with
trailing digits looks different in TeX from a subscripted one, which is the difference the
names have.

Enforced by
-----------

- ``tests/test_names.py::TestEveryNameReadsBack``
- ``tests/test_names.py::TestDigitsAsSubscripts``
- ``tests/test_names.py::TestGeneratedNames``
- ``tests/test_tex_parsing.py::TestTexRoundTrip``
- ``tests/test_tex_parsing.py::TestAccents``

See also
--------

:doc:`/explanations/names`
