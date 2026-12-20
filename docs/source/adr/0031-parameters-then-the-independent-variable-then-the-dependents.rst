0031: Symbols are laid out as parameters, independent variable, dependents, and three methods reorder them
===========================================================================================================

:Status: Accepted
:Decided: 2026-10-28

Context
-------

The symbol order is an input to a reduction, because it is the order of the columns of the
scaling matrix :math:`A`.  The column Hermite form of :math:`A` and its multiplier
:math:`V` are computed in that order, and the auxiliaries, the monomials a reduction
normalises to 1, are read from :math:`V`.  So the order within the parameters changes which
parameters the auxiliaries are made of.  Within the dependents, the order sets their
numbering in the reduced system.

Which block comes first carries no meaning of that kind, but the parameter scheme depends
on it.  The scheme reads the reduction off a multiplier :math:`V` whose last :math:`1 + q`
rows are :math:`[\,0 \mid I_{1+q}\,]`, and those rows have to belong to the independent
variable and the :math:`q` dependents.  Hubert & Labahn write the system as
:math:`F(c, t, z)`, parameters first, and their reduction of parameters assumes a
multiplier of that form (:cite:`Hubert2013c`, Section 7.1).  With the order reversed,
Michaelis–Menten reduces with every parameter joined to ``t`` (``k_2*t``, ``k_m1*t``,
``c*k_1*t``), and the reduced system has no parameters at all.

Decision
--------

- A system is laid out as (parameters, independent variable, dependents), each block
  sorted by name when the system is built.
- ``reorder_symbols(order)`` takes any permutation of every symbol and keeps it as given.
- ``reorder_parameters(order)`` and ``reorder_dependents(order)`` take a partial list
  within one block: the symbols named lead, in the order given, and the rest keep their
  order.  Neither mentions the independent variable, and both leave the layout as above.
  Naming a symbol from another block is refused, with a message saying what it is.
- A parameter the system gains, such as the symbol an initial condition introduces, is
  inserted at the independent variable's index.  The order within the parameter block is
  kept, and so is an order the caller interleaved on purpose.

The order does not name parameters to normalise, and desr does not try to normalise any
particular one: the Hermite form computed in that order decides.  The parameters early in
the order tend to be the ones normalised; that is how the Hermite form comes out, not a
goal desr pursues.  In Michaelis–Menten with
the parameters in the order ``e_0, k_1, k_2, k_m1``, the auxiliaries are
``1/(e_0*k_1)`` and ``e_0``; in the order ``k_2, k_m1, e_0, k_1``, they are ``1/k_2``
and ``e_0``.  Column operations on :math:`V` change the matrices directly.

Rejected
--------

- One method that both permutes and restores the layout.  An interleaved order would no
  longer be expressible.
- Writing out the whole order to change one block.  The caller had to place the
  independent variable and count its position to reorder the parameters.
- Appending a new parameter at the end of the order.  It landed after the dependents,
  and the parameter scheme was lost without an error.  ``repr`` groups the symbols by
  kind, so the order looked right when printed.

Consequences
------------

Reordering the parameters is one way to change what a reduction normalises, and column
operations on the multiplier are the other; ``ODETranslator.substitutions()`` shows the
result.  ``reorder_parameters``
and ``reorder_dependents`` restore the layout, so they undo an interleaved order made
with ``reorder_symbols``; their documentation says so.

Enforced by
-----------

- ``tests/test_ode_system.py::TestCanonicalOrder::test_from_equations_is_canonical``
- ``tests/test_ode_system.py::TestCanonicalOrder::test_a_new_parameter_respects_the_chosen_within_block_order``
- ``tests/test_ode_system.py::TestCanonicalOrder::test_a_non_canonical_order_is_not_silently_rearranged``
- ``tests/test_ode_system.py::TestBlockReordering::test_reordering_parameters_leaves_the_dependents_alone``
- ``tests/test_ode_system.py::TestBlockReordering::test_an_interleaved_order_is_canonicalised``
- ``tests/test_substitution.py::TestParameterRenamesKeepTheOrder``
