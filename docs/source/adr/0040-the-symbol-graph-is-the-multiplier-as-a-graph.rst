0040: The symbol graph is the multiplier read as a weighted bipartite graph, and drawing it is separate
=======================================================================================================

:Status: Accepted
:Decided: 2026-11-03

Context
-------

The Hermite multiplier :math:`V` is already a weighted biadjacency matrix: its entry
:math:`V_{ij}` is the exponent of original symbol :math:`i` in the monomial of column
:math:`j`.  Its inverse :math:`W = V^{-1}` is the same for the way back.  Both are indexed
source first, :math:`V` as [original, reduced] and :math:`W` as [reduced, original], so one
builder reading :math:`M_{\text{source}, \text{target}}` serves both directions.

Decision
--------

- ``symbol_graph(translator, direction)`` returns a networkx ``DiGraph``, its edges the
  nonzero entries of :math:`V` going forward, or of :math:`W` in reverse, each carrying its
  ``exponent``.  ``ODETranslator.symbol_graph`` is the same, as a method.
- A node is a ``(layer, symbol)`` pair, since the two layers can hold the same SymPy symbol:
  a naming scheme may reuse the original letters, and two schemes keep the independent
  variable.
- A node carries its ``kind`` and, separately, whether it is an ``auxiliary``, with its
  monomial in the other layer and whether it must not be zero.
- The reduced layer is the :math:`n` columns of :math:`V`, so a normalised auxiliary is a
  node.
- The graph is built from the multiplier as it stands.  Nothing is remembered and no scheme
  is passed, so after a column operation it describes the new reduction.
- ``draw_symbol_graph(graph, ax=...)`` draws a graph, with a deterministic layout so that a
  symbol sits in the same place in two panels.

Rejected
--------

- DOT text or a drawing as the result, which has to be parsed back to be analysed.  A
  networkx graph can be analysed directly, and writes DOT itself.
- Bare symbols as nodes.  Two vertices with one symbol would merge, and the graph would
  change without a sign.
- ``weight`` as the edge attribute.  networkx reads it as a cost by default, and a negative
  exponent is not one.
- A scheme argument, or a scheme remembered from the last reduction.  Which scheme applies
  is a feature of the multiplier, and a remembered one is stale after a column operation.

Consequences
------------

What the graph shows is what the multiplier says, and anything networkx computes on it is a
statement about the reduction.

Enforced by
-----------

- ``tests/test_symbol_graph.py::TestTheGraphIsTheMultiplier::test_the_forward_edges_are_the_multiplier_entry_for_entry``
- ``tests/test_symbol_graph.py::TestTheGraphIsTheMultiplier::test_the_reverse_edges_are_the_inverse_entry_for_entry``
- ``tests/test_symbol_graph.py::TestTheGraphIsTheMultiplier::test_the_graph_is_bipartite_in_the_networkx_sense``
- ``tests/test_symbol_graph.py::TestTheTwoLayersDoNotMerge::test_the_shared_symbols_stay_four_distinct_vertices``
- ``tests/test_symbol_graph.py::TestWhatTheNodesCarry``
- ``tests/test_symbol_graph.py::TestDrawing``
- ``tests/test_symbol_graph.py::TestTheTranslatorMethods``

See also
--------

:doc:`/explanations/figures`
