0028: The TeX reader is desr's own, and refuses what it cannot read surely
============================================================================

:Status: Accepted
:Decided: 2026-10-27

Context
-------

Models are published in TeX, written as authors write it: names in text mode,
concentrations in brackets, Leibniz derivatives, primes, ``&`` for alignment.  A reader
that turns such text into a system has to classify each line and read each expression,
and a misreading gives a different system with no error.

Decision
--------

desr reads TeX with its own lexer and recursive-descent parser.

- The commands it reads are those SymPy's printer writes for a symbol, ``\frac``,
  ``\cdot``, ``\times``, the accents, ``\dot``, and spacing.  Any other command is refused
  by name.
- What TeX shows two ways is refused, with a message saying how to write it: ``2 3``,
  which TeX shows as ``23``; ``x^23``, which TeX reads as :math:`x^2 3`; ``a/b c``;
  ``1/2x``; ``1.2.3``; an unbalanced bracket; a control character where a backslash was
  meant.
- A name in brackets or in text mode stands apart from its neighbours: ``k[ATP]`` is
  :math:`k \cdot \mathrm{ATP}`.
- Accents and ``\dot`` read back as ``to_tex`` writes them.  A second derivative is
  refused, since desr describes first-order systems.
- A prime is part of a name by default, as in ``V_25'``; ``primes='derivative'`` reads a
  prime as a derivative instead.

Rejected
--------

- SymPy's ``parse_latex``, and ``latex2sympy2``.  They fail on ``\textrm``, brackets,
  ``&`` and primes, keep braces in names, return an ambiguous result for ``k_3 (x - y)``,
  need an extra parsing library, and do not classify the lines of a system.
- The regular-expression reader of releases through 3.0.0.  Every backslash left after its
  normalisation was dropped, so ``\dfrac`` became a product with ``d`` and ``\cdot`` a
  parameter.

Consequences
------------

TeX either reads as it looks or is refused with a message saying what to write.  The
reader accepts less than TeX does; a command it does not know is an error, not a guess.

Enforced by
-----------

- ``tests/test_tex_parsing.py::TestEveryCommandIsKnownOrRefused::test_any_other_command_is_refused_by_name``
- ``tests/test_tex_parsing.py::TestVexingParses::test_two_numbers_side_by_side``
- ``tests/test_tex_parsing.py::TestVexingParses::test_a_product_directly_after_a_division``
- ``tests/test_tex_parsing.py::TestANameFromBracketsOrTextStandsApart``
- ``tests/test_tex_parsing.py::TestDelimitersPairUp``
- ``tests/test_tex_parsing.py::TestABackslashLostToAPythonString``
- ``tests/test_tex_parsing.py::TestPrimesThatAreNotADerivative``
- ``tests/test_tex_parsing.py::TestTheTysonCellCycleSystem``
