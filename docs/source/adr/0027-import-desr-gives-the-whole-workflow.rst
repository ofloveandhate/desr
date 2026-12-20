0027: import desr gives the whole workflow, and desr lazy loads its heavy libraries
===================================================================================

:Status: Accepted
:Decided: 2026-10-26

Context
-------

Prior to this decision the package exported nothing: the classes lived in their modules, a
workflow took three imports from three modules, and ``desr.numerics`` failed unless it was
imported on its own.  Some parts of desr need heavy packages and most uses do not:
``desr.numerics`` needs numpy (and scipy where it solves), the symbol graph networkx, and
the figures matplotlib.

Decision
--------

- The names a caller reaches for are on the package, ``from desr import ODESystem,
  ODETranslator``, and ``__all__`` lists them.  The submodules stay reachable as attributes,
  ``desr.matrix_normal_forms``, for everything finer-grained.
- desr lazy loads numpy, scipy, networkx and matplotlib: ``NumericTranslator`` and the
  numeric exceptions, ``desr.symbol_graph`` and ``desr.figures`` resolve through a
  module-level ``__getattr__``, so ``import desr`` loads none of them.
- ``ReductionScheme`` lives in ``desr.ode_translation`` and is imported eagerly, since naming
  a scheme needs no numpy.
- Every exception desr defines is exported, so one import catches any of them, and
  ``TexParseError`` is a ``ValueError``.  Every name the package exports is in the
  ``__all__`` of the module that defines it.

Rejected
--------

- Importing every part eagerly, which would load numpy, networkx and matplotlib for every
  use of desr.

Consequences
------------

The cost of a part is paid by the code that uses it.  A test checks what ``import desr``
loads in a fresh interpreter, since the test suite itself imports numpy.

Enforced by
-----------

- ``tests/test_namespace.py::TestWhatImportDesrLoads::test_importing_desr_does_not_load_numpy_or_scipy``
- ``tests/test_namespace.py::TestWhatImportDesrLoads::test_importing_desr_does_not_load_networkx_or_matplotlib``
- ``tests/test_namespace.py::TestWhatImportDesrLoads::test_the_figures_are_behind_the_same_door``
- ``tests/test_namespace.py::TestPublicNames::test_a_whole_workflow_is_one_import``
- ``tests/test_namespace.py::TestPublicNames::test_every_exception_the_library_defines_is_exported``
- ``tests/test_namespace.py::TestPublicNames::test_the_reduction_scheme_is_eager_because_it_needs_no_numpy``
