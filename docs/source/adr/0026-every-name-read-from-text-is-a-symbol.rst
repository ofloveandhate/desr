0026: Every name read from text is a symbol, unless the caller asks otherwise
=============================================================================

:Status: Accepted
:Decided: 2026-10-26

Context
-------

Each symbol of a system has its own row of the exponent matrix, so whether a name is a
symbol or a number changes the scaling symmetries.  SymPy's default parsing reads some
names as something else: ``pi`` and ``E`` as numbers, ``beta`` and ``gamma`` as functions,
``S`` as SymPy's singleton registry, and ``lambda`` as a Python keyword.  Prior to this
decision, ``dx/dt = pi*x`` lost a parameter to :math:`3.14159\ldots`, and ``E`` became
Euler's number while printing exactly as the name did.

Decision
--------

Every name read from text is a symbol.  ``sympify_expression`` and ``to_symbol`` in
``desr.sympy_helper`` are the one place text becomes SymPy, and every way of building a
system goes through them, so a name resolves the same way whichever way it comes in.
``pi``, ``E``, ``S``, ``beta``, ``gamma``, ``lambda`` and the other Python keywords are
symbols.  A caller who means a number says so: ``sympify_expression('pi*x',
numeric=['pi'])``.

``sympy.var`` is not used, since it writes each name into a module's global namespace.

Rejected
--------

- SymPy's default parsing, for the reasons above.
- ``sympify(..., locals=_clash1)`` at each call site, in releases 1.0.0 to 3.0.0.  It
  covers single letters only, and each call site had to remember it.

Consequences
------------

A model whose parameter is called ``pi``, ``E`` or ``lambda`` keeps that parameter.  A
number has to be written as a number, or named with ``numeric=``.  Whether ``numeric=``
should be stored on a system is left open.

Enforced by
-----------

- ``tests/test_tex_parsing.py::TestNamesPythonOrSympyWouldClaim::test_keywords_and_sympys_names``
- ``tests/test_tex_parsing.py::TestNamesPythonOrSympyWouldClaim::test_in_equations_a_dict_and_tex``
- ``tests/test_edge_cases.py::TestAdversarialNames::test_pi_can_still_be_asked_for_as_a_number``
- ``tests/test_edge_cases.py::TestAdversarialNames::test_a_name_resolves_the_same_way_whichever_door_it_comes_in``
- ``tests/test_chemical_reaction_network.py::TestBuildingASystemLeavesNoNamesBehind``
