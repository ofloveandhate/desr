0050: system.translator() and system.reduce_scaling_symmetries() are shorthands that add no behaviour
=====================================================================================================

:Status: Accepted
:Decided: 2026-11-23

Context
-------

Most reductions are two lines: build a translator from the system, and translate.  A
shorter way to say that is convenient, and a shorter way that did anything more would be
a second route through the library, able to drift from the first.

Decision
--------

- ``system.translator(**options)`` is ``ODETranslator(system, **options)``.
- ``system.reduce_scaling_symmetries(**options)`` is
  ``system.translator().translate(**options)``.

Neither adds behaviour.  Anything that is set on a translator, such as a naming scheme, a
choice of scale-invariants or ``isolate_clock()``, is done by getting the translator and
using it.

Rejected
--------

- The name ``reduce``.  A model can be reduced in several ways; this removes its scaling
  symmetries.

Consequences
------------

The shorthand and the long form give the same reduced system, with the same options, and
leave the system as it was.

Enforced by
-----------

- ``tests/test_ode_system.py::TestTheShortWays::test_the_translator_is_the_one_built_from_the_system``
- ``tests/test_ode_system.py::TestTheShortWays::test_the_reduction_is_the_one_the_translator_gives``
- ``tests/test_ode_system.py::TestTheShortWays::test_its_options_reach_the_reduction``
- ``tests/test_ode_system.py::TestTheShortWays::test_the_system_is_left_as_it_was``
