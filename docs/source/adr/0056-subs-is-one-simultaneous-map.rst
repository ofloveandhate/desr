0056: subs is one simultaneous map over the whole system, and refuses what it cannot do faithfully
==================================================================================================

:Status: Accepted
:Decided: 2026-12-01

Context
-------

Renaming symbols, merging parameters and naming expressions are ordinary edits to a
model.  A system holds more than its equations: initial conditions, constraints,
dimension requirements, values, definitions, and on a reduced system the record of how
it was made.  Prior to this decision, an edit that reached only some of these left the
rest naming symbols the system no longer had, and a substitution applied pair by pair gave
a result that depended on the order of the pairs.

Decision
--------

``ODESystem.subs`` applies one map to everything the system holds, with every pair at
once: the order of the pairs does not matter, and ``{x: y, y: x}`` swaps.

- A rename is a bijection that keeps each symbol's place in the order (which decides what
  a reduction normalises), its equation, its value and its kind.
- Making one parameter equal to another merges them.
- Naming an expression, ``subs({a*b: c})``, records the definition ``c := a*b``.
- ``subs({t: s})`` renames the independent variable, which can only be renamed.

Refused, each with an error saying why:

- a dependent variable replaced by an expression, since its equation would have to change
  by the chain rule;
- a dependent variable renamed onto a symbol the system keeps;
- a parameter made equal to an expression in the variables, since a parameter does not
  move;
- a name the system does not have;
- merging parameters that carry conflicting values.

Rejected
--------

- Applying the pairs in order, or in a sorted order.  A list of pairs became a dict whose
  keys SymPy sorted while desr renamed in the order given, so ``[(b, c), (a, b)]`` gave
  different equations from the same pairs in another order.
- Ignoring a name the system does not have, as SymPy does.  A misspelt name would leave
  the system unchanged without an error.
- A separate ``rename_indep_var``.  It accepted a name the system already had, or an
  expression, and left the old name in the definitions.
- The name ``diff_subs``: ``diff`` is SymPy's differentiation.
- Appending renamed parameters at the end of the order, which would change what a
  reduction normalises.

Consequences
------------

After ``subs`` every part of the system names the same symbols, and a rename does not
change the scaling symmetries.  A change of dependent variable is not something ``subs``
does; it needs the chain rule.

Enforced by
-----------

- ``tests/test_substitution.py::TestASubstitutionIsOneMap::test_the_order_of_the_pairs_does_not_matter``
- ``tests/test_substitution.py::TestRenamesAreBijections::test_a_swap_is_the_system_with_the_names_exchanged``
- ``tests/test_substitution.py::TestRenamesAreBijections::test_renaming_onto_a_kept_symbol_is_refused``
- ``tests/test_substitution.py::TestRenamesAreBijections::test_a_rename_keeps_the_scaling_symmetries``
- ``tests/test_substitution.py::TestANameTheSystemDoesNotHave``
- ``tests/test_substitution.py::TestTheIndependentVariable``
- ``tests/test_substitution.py::TestEverythingTheSystemHolds``
- ``tests/test_substitution.py::TestReducedRecords``
- ``tests/test_definitions.py::TestSubstitutionRemembers``
