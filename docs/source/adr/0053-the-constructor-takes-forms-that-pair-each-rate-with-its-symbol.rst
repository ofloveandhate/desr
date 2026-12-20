0053: The constructor takes only forms that pair each rate with its symbol
===========================================================================

:Status: Accepted
:Decided: 2026-11-27
:Supersedes: :doc:`0006-the-constructor-took-parallel-lists`

Context
-------

Under :doc:`0006-the-constructor-took-parallel-lists` the constructor paired rates with
symbols by position.  The builders beside it each took a form that says the pairing
itself, and the constructor was the one way in that did not.

Decision
--------

``ODESystem`` is built from exactly one of three forms, each of which says which
derivative belongs to which symbol:

- a dict, ``ODESystem({x: rate, ...})``, the same as ``ODESystem.from_dict``,
- plain equations, ``ODESystem(equations=['dx/dt = ...'])``, the same as
  ``ODESystem.from_equations``, and
- LaTeX, ``ODESystem(tex=r'\frac{dx}{dt} = ...')``, the same as ``ODESystem.from_tex``.

A value of ``None`` in the dict declares a parameter, so
``ODESystem(dict(zip(system.symbols, system.derivatives)))`` rebuilds a system.  Every
other option is keyword-only.  The library builds systems from parallel tuples internally,
through the private ``ODESystem._from_variables``.

Refused, each with an error that says what to write instead:

- parallel lists, which do not say whose derivative is whose,
- a bare string, since equations and LaTeX read some text differently and the string does
  not say which it is, and
- more than one form at once.

Rejected
--------

- Guessing whether a bare string is equations or LaTeX.  A guess that reads a string the
  wrong way gives a different system without an error.
- Keeping parallel lists as a public form.
- Positional options.  When an option is removed, the ones after it would shift into its
  place and be read as something else.

Consequences
------------

Every public way to build a system states the pairing, so a system cannot be built with
its rates against the wrong symbols.  Code written for the parallel-list constructor fails
with a message naming the dict form.

Enforced by
-----------

- ``tests/test_ode_system.py::TestTheConstructor::test_the_pairing_is_in_the_syntax``
- ``tests/test_ode_system.py::TestTheConstructor::test_parallel_lists_are_refused``
- ``tests/test_ode_system.py::TestTheConstructor::test_a_string_without_a_keyword_is_refused``
- ``tests/test_ode_system.py::TestTheConstructor::test_exactly_one_form``
- ``tests/test_ode_system.py::TestTheConstructor::test_the_three_forms_build_the_system_the_from_methods_build``
