0045: Each fact in a figure has a channel of its own, and an arrow marks where a monomial goes
==============================================================================================

:Status: Accepted
:Decided: 2026-11-12

Context
-------

A figure of a reduction shows several independent facts about each symbol: which layer it
is in, its kind, whether it is an auxiliary, whether the reduction divides by it, and the
sign of each exponent.  A fact without a channel of its own has to be inferred from
another, and a fact carried by colour alone is lost in greyscale and to a reader who does
not see the difference.

Decision
--------

In the symbol graph each fact has a channel that carries it alone:

- column position gives the layer;
- shape gives the kind: a square a parameter, a circle a dependent variable, a diamond the
  independent variable;
- a hatch marks an auxiliary, which keeps the shape of its kind;
- a heavy border marks a symbol the reduction divides by;
- a solid edge is a positive exponent and a dashed one a negative exponent.

Fill and colour reinforce these and are never the only carrier: a node is filled by its
layer, or grey when it is an auxiliary.

In the symbol map, colour gives the role and nothing else: one colour for the auxiliaries,
which are the units, and another for the scale-invariants, which are the values.  An arrow
:math:`\mapsto` is drawn wherever the normalisation changes a monomial, and only there:
:math:`\mu_1 \mapsto 1` and :math:`\nu_1 \mapsto e` say where each goes, and claim neither
that :math:`1/k_{23}` is 1 nor that :math:`\nu_1` is :math:`e`.  Hubert & Labahn also
write the substitution read from :math:`W` as a list of arrows,
:math:`a \to 1, k_1 \to 1, \ldots, t \to \tau` (:cite:`Hubert2013c`, p. 509).  The symbol
graph marks a normalised symbol the same way, :math:`s_0 \mapsto 1`, on the way out only.  A row with no arrow is a quadrature, or a value measured in
one.  A dimension is written :math:`[t] = \text{time}`, which says that the dimension of
:math:`t` is time.  The step is called "normalise", after the system it arrives at.

Rejected
--------

- A shape of its own for an auxiliary, which would put two independent questions on one
  channel and leave no way to show an auxiliary's kind.
- ``= 1`` on a normalised symbol.  Beside a monomial in the caller's own parameters it
  reads as a constraint on parameters that are theirs to choose; :math:`s_0 \mapsto 1` says
  the reduction measures in units of :math:`s_0`, not that :math:`s_0` was ever 1.
- Colouring the steps.  Normalising touches every unit and taking the clock touches one
  value, so the step colours would cross the role colours.
- An arrow on every row.  An arrow from a symbol to itself is a row spent saying nothing.
- "adopt units" as the name of the step.  It names the step after what it does to the
  symbols, and leaves the figure to explain that the system it arrives at has no units.

Consequences
------------

Each fact can be read from its own channel, in print and in greyscale.  The absence of an arrow
carries information: nothing can send a unit the scaling moves to 1.

Enforced by
-----------

- ``tests/test_figures.py::TestTheFiguresDrawUnfamiliarSystems::test_the_arrows_of_the_table_share_a_column``
- ``tests/test_figures.py::TestTheFiguresDrawUnfamiliarSystems::test_the_table_states_a_dimension_at_one_size``
- ``tests/test_symbol_graph.py::TestDrawing``
- ``tests/test_symbol_graph.py::TestTheGraphAsTheNarrativePageShowsIt``

See also
--------

:doc:`/explanations/figures`
