'''
The exponent graph: the Hermite multiplier read as a bipartite graph.

The multiplier already *is* a weighted biadjacency matrix, so nothing here is computed that
the reduction did not already know.  What this module adds is a name for the object and a
way to look at it.

One layer of vertices is the original symbols, the other is the reduced ones -- the
:math:`r` auxiliary columns followed by the :math:`n - r` invariants -- and an edge carries
the exponent with which its source appears in its target.  Reading it:

- the **sign** of an edge is numerator versus denominator.  A negative edge into an
  invariant means that invariant divides by that symbol;
- :meth:`~desr.ode_translation.ODETranslator.symbols_that_must_not_be_zero`, forward, is
  mostly an edge filter: a symbol qualifies when it has any edge into an auxiliary, which
  the reduction sets to 1, or a negative edge into an invariant.  A *positive* edge into an
  invariant and nothing into an auxiliary is the harmless case, where the invariant is
  simply zero, and is how a zero initial condition survives a reduction -- unless that
  invariant is the reduced clock, which has to move, so every edge into it qualifies;
- the **degree** of an original symbol is how many reduced quantities it takes part in;
- an edge into the auxiliary block says which parameter was absorbed, and into which
  auxiliary.

Both directions are available, and they are different graphs.  ``'forward'`` is the
multiplier, original to reduced; ``'reverse'`` is its inverse, reduced to original.  They
compose to the identity, which in graph terms is the matrix product as weighted
path-counting: along a two-hop path the two exponents multiply, parallel paths sum, and the
result is 1 from a symbol back to itself and 0 to every other.

This module needs :mod:`networkx`, and :func:`draw_symbol_graph` also needs
:mod:`matplotlib`.  Like :mod:`desr.numerics` it is deliberately not imported by
``desr/__init__.py``, so :mod:`desr` itself keeps neither dependency.

Data and drawing are separate, as :meth:`invariant_monomials` and :meth:`invariant_names`
are: :func:`symbol_graph` returns a graph to analyse, and :func:`draw_symbol_graph` draws
one.  A graph can be relabelled with :func:`networkx.relabel_nodes`, written out as DOT
with :mod:`networkx.drawing.nx_pydot`, or measured with
:mod:`networkx.algorithms.bipartite`; a drawing can only be looked at.
'''

import networkx
import sympy

from desr.ode_translation import ReductionScheme
from desr.tex_tools import display_tex, expr_to_tex

#: The two vertex layers.  A node is a ``(layer, symbol)`` pair, because the two layers can
#: contain the *same* sympy symbol -- a naming scheme may reuse the original letters, and
#: the general and dependent-variable schemes keep the system's own clock wherever the
#: reduced clock still denotes it -- and bare symbols as nodes would silently merge those
#: vertices.
ORIGINAL = 'original'
REDUCED = 'reduced'

#: The directions :func:`symbol_graph` accepts.
FORWARD = 'forward'
REVERSE = 'reverse'
DIRECTIONS = (FORWARD, REVERSE)


def _resolved_direction(direction):
    '''
    Check `direction` against :data:`DIRECTIONS`, naming the alternatives if it is wrong.
    '''
    if direction not in DIRECTIONS:
        raise ValueError(
            '{!r} is not a direction: use {}.  The forward graph is the multiplier, '
            'original to reduced; the reverse graph is its inverse.'.format(
                direction, ' or '.join(repr(name) for name in DIRECTIONS)))
    return direction


def _original_kinds(system):
    '''
    What each original symbol is: the independent variable, a dependent, or a parameter.
    '''
    dependents = set(system.dependents)
    kinds = {}
    for symbol in system.symbols:
        if symbol == system.independent_variable:
            kinds[symbol] = 'independent'
        elif symbol in dependents:
            kinds[symbol] = 'dependent'
        else:
            kinds[symbol] = 'parameter'
    return kinds


def _reduced_kinds(translator, system):
    '''
    What each column is, in column order.

    The invariants take the role they have in the reduction
    :meth:`~desr.ode_translation.ODETranslator.translate` performs, as
    :meth:`~desr.ode_translation.ODETranslator.column_kinds` reports it: the column the
    reduction takes as its clock -- the enzyme chain's :math:`k_{23} t`, named
    :math:`\\tau` -- is ``'independent'``, and so is the system's own :math:`t` where the
    dependent-variable scheme keeps it.  There is one of them, as the reduced system has.

    The auxiliaries cannot come from there: :meth:`symbol_kinds` reports every one of them
    as ``'auxiliary'``, which is a fact about the scaling rather than about what the symbol
    does, and under the parameter scheme it does not report them at all.  Being an
    auxiliary is orthogonal to being a parameter or a dependent -- the reduced system says
    so itself, listing the enzyme chain's ``mu_1``, ``mu_2`` and ``mu_3`` among its parameters --
    so the two are carried separately here and
    :meth:`~desr.ode_translation.ODETranslator.auxiliary_kinds` decides the second.
    '''
    roles = translator.column_kinds()
    auxiliaries = translator.auxiliary_kinds()
    # An auxiliary taken as the clock is the clock, whatever its monomial.
    return [auxiliaries[column] if column < translator.r and role != 'independent'
            else role
            for column, role in enumerate(roles)]


def symbol_graph(translator, direction=FORWARD):
    '''
    The exponent graph of `translator` acting on the system it was built for.

    Args:
        translator (desr.ode_translation.ODETranslator): The reduction to read.  Its
            multiplier is read as it currently stands, so a
            :meth:`~desr.ode_translation.ODETranslator.multiplier_add_columns` changes the
            graph -- which is the point, since the graph is what a column operation is for
            looking at.
        direction (str): ``'forward'`` for the multiplier, original to reduced, or
            ``'reverse'`` for its inverse.

    **There is no scheme argument, and nothing is remembered.**  Which scheme applies is a
    feature of the multiplier:
    :meth:`~desr.ode_translation.ODETranslator._is_translate_parameter_compatible` is a
    condition on :math:`V_i`, :math:`V_n` and :math:`V^{-1}`, so a column operation can
    change it.  Michaelis-Menten starts on the parameter scheme and multiplying its clock
    invariant by a dependent one moves it to the general scheme.  A scheme recorded when
    something was last translated would therefore be stale as soon as a column moved, and a
    scheme passed in by the caller would be a claim this cannot check.  Asked afresh, the
    graph always describes the reduction this multiplier would give now, which is the only
    reading that cannot go out of date.

    Returns:
        networkx.DiGraph: Nodes are ``(layer, symbol)`` pairs over both layers, so the
        graph holds all :math:`2n` vertices whichever direction is asked for, and only the
        edges differ.

    Node attributes:
        ``layer``
            :data:`ORIGINAL` or :data:`REDUCED`.
        ``bipartite``
            ``0`` or ``1``, for :mod:`networkx.algorithms.bipartite`.
        ``symbol``
            the :class:`sympy.Symbol` itself, the node key's other half.
        ``index``
            its position within its layer: the symbol order on the original side, the
            column order on the reduced side.  What a deterministic layout is drawn from.
        ``kind``
            ``'independent'``, ``'dependent'`` or ``'parameter'`` on the original side; the
            the same three on the reduced side.  **Not** a place where ``'auxiliary'``
            appears: being an auxiliary is orthogonal to this, and has its own flag.
        ``auxiliary``
            whether the scaling moves this symbol -- whether its exponent vector is a
            column of :math:`V_i` rather than of :math:`V_n`.  That is a fact about the
            group action and says nothing about whether the symbol evolves, which is what
            ``kind`` is for.  The two together are what a reader needs: a monomial in the
            parameters alone is constant whether or not the scaling moves it, so an
            auxiliary with ``kind`` ``'parameter'`` yields a constant of integration where
            one with ``kind`` ``'dependent'`` yields a quadrature.
        ``normalised``
            whether the reduction sets this one to 1 and discards it.  True for an
            auxiliary column whose monomial is in the original parameters alone, under
            every scheme; under the parameter scheme that is every auxiliary column.
        ``must_be_supplied``
            whether this is one of the :math:`r` values the **reverse** direction has to be
            told.  A discarded auxiliary is an unknown coming back, and recovering the
            original values needs :math:`r` of them from somewhere -- which is what
            :class:`desr.numerics.InsufficientKnownValues` is raised about.

            A normalised auxiliary never carries a ``value``, in either direction.  The
            reduction reaches 1 by choosing a group element, which rescales the original
            symbols, so that 1 holds of the rescaled coordinates and not of the caller's:
            written beside the monomial it would read as a constraint on symbols the
            caller chose freely.
        ``must_not_be_zero``
            whether this symbol is one the translation in **this** direction needs nonzero:
            one it divides by, or, forward, one the reduced clock needs in order to move.
        ``must_not_be_zero_round_trip``
            whether this symbol is one the round trip needs nonzero, original to reduced
            and back or reduced to original and back.  On both layers, and the same in
            both directions, since a round trip goes both ways.
        ``monomial``
            what this symbol equals in terms of the **other** layer: a reduced symbol as a
            monomial in the original ones, an original symbol as a monomial in the reduced
            ones.  Present on both layers, and symmetric, so whichever direction is drawn
            the arrows point at nodes that say what they stand for.
        ``value``
            present only when known: given for the original symbols, derived for the
            reduced ones.
        ``initial_value``
            present on a dependent variable that has an initial condition: the symbol the
            caller gave on the original side, and on the reduced side what the reduction
            states, in the reduced parameters.
        ``initial_value_of``
            present on a parameter that is the initial value of dependent variables in its
            own layer: a tuple of them.  On the original side every initial value is such
            a parameter.  On the reduced side one may instead be a number or a monomial in
            several parameters, and then no node has it.

    Graph attributes:
        ``direction``
            ``'forward'`` or ``'reverse'``.
        ``initial_conditions_refused``
            present when the system has initial conditions and the reduction this
            multiplier gives does not carry them over: the reason, as the reduction
            states it.  The reduced nodes then have no ``initial_value``.

    Edge attributes:
        ``exponent``
            the exponent with which the source appears in the target.  Not ``weight``,
            which :mod:`networkx` reads as a cost by default -- a negative exponent is not
            one, and a shortest path over these numbers would mean nothing.

    Michaelis-Menten, the two-variable form with both initial conditions.  Twenty vertices
    and twenty-two edges, every exponent :math:`\\pm 1`:

    >>> from desr import ODESystem, ODETranslator
    >>> from desr.symbol_graph import symbol_graph
    >>> equations = ['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
    ...              'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c']
    >>> system = ODESystem.from_equations(equations)
    >>> translator = ODETranslator(system)
    >>> graph = symbol_graph(translator)
    >>> graph.number_of_nodes(), graph.number_of_edges()
    (14, 16)

    The reduction divides by what has an edge into the auxiliary block or a negative edge
    into an invariant, which is what the node attribute says:

    >>> sorted(str(symbol) for (layer, symbol), data in graph.nodes(data=True)
    ...        if layer == 'original' and data['must_not_be_zero'])
    ['e_0', 'k_1']
    >>> translator.symbols_that_must_not_be_zero('forward')
    (e_0, k_1)

    An edge is one exponent, and the invariant it points into is the monomial it belongs
    to:

    >>> graph[('original', sympy.Symbol('k_2'))][('reduced', sympy.Symbol('kappa_1'))]
    {'exponent': 1}
    >>> graph.nodes[('reduced', sympy.Symbol('kappa_1'))]['monomial']
    k_2/(e_0*k_1)

    The reverse graph has the same vertices and different edges, and names a different set
    of symbols -- here both auxiliaries, which the parameter scheme sets to 1:

    >>> back = symbol_graph(translator, direction='reverse')
    >>> back.number_of_nodes()
    14
    >>> sorted(str(symbol) for (layer, symbol), data in back.nodes(data=True)
    ...        if layer == 'reduced' and data['must_not_be_zero'])
    ['mu_1', 'mu_2']

    Composing the two is the identity, so a two-hop round trip from a symbol to itself has
    exponent products summing to 1, and to 0 for any other pair:

    >>> k_1 = ('original', sympy.Symbol('k_1'))
    >>> def round_trip(start, finish):
    ...     return sum(graph[start][middle]['exponent'] * back[middle][finish]['exponent']
    ...                for middle in graph[start] if finish in back[middle])
    >>> round_trip(k_1, k_1)
    1
    >>> round_trip(k_1, ('original', sympy.Symbol('k_2')))
    0
    '''
    direction = _resolved_direction(direction)

    originals = list(translator.symbols_domain)
    names = list(translator.column_names())
    monomials = list(translator.forward_monomials())

    system = translator.system
    original_kinds = _original_kinds(system)
    reduced_kinds = _reduced_kinds(translator, system)

    # What each original symbol equals in terms of the reduced ones, the mirror of
    # `forward_monomials`.  Taken from `reverse_translate_parameter` -- which is
    # `scale_action(variables, inv_herm_mult)` and nothing else, so it applies whatever
    # scheme runs -- rather than indexing the inverse again here.  One place decides that
    # orientation, and it is the one that was always right.
    recoveries = list(translator.reverse_translate_parameter(names))

    original_values = dict(system.parameter_values)
    reduced_values = translator.propagated_parameter_values()

    # Where each dependent starts.  The reduced side is asked of the reduction itself,
    # which is the one place that works it out, and which may refuse: this graph is for
    # looking at a multiplier, including one whose reduction cannot carry the initial
    # conditions over, so a refusal is recorded on the graph rather than raised.
    original_initial = system.initial_conditions
    reduced_initial, refused = {}, None
    if original_initial:
        try:
            reduced_initial = translator.translate().initial_conditions
        except (ValueError, NotImplementedError) as error:
            refused = str(error)

    # Which auxiliary columns the reduction normalises, **one at a time**.  It is not an
    # all-or-nothing property of the scheme: an auxiliary is normalised exactly when it is
    # a monomial in the original parameters alone, because only then is it constant, and a
    # reduction can have some such auxiliaries and some that move.  The parameter scheme is
    # the case where every one of them is, which is why asking per column covers it too
    # without a special case.
    normalised_monomials = set(translator.parameter_auxiliaries())

    # Which of the caller's own symbols that spends.  Asked of `normalisations`, which is
    # what the reduction records as having done, so the figure cannot disagree with it
    # about where the 1s land.
    #
    # The reduction adopts those symbols as its units -- `s_0 |-> 1` is "measure
    # concentration in units of s_0", which is why `u = s/s_0` has no `s_0` left in it.
    sent_to_one = set(translator.normalisations())

    # Note that this, `column_names` and `symbols_that_must_not_be_zero('reverse')` are all
    # asked afresh, and none of them is told a scheme.  See the class docstring's note on
    # why there is no `scheme` argument.

    divides_by = {
        ORIGINAL: set(translator.symbols_that_must_not_be_zero('forward')),
        REDUCED: set(translator.symbols_that_must_not_be_zero('reverse')),
    }
    # Each side's own: the two can spell a symbol alike and mean different quantities.
    round_trip = translator.symbols_that_must_not_be_zero('round trip')
    round_trip = {ORIGINAL: set(round_trip.original), REDUCED: set(round_trip.reduced)}

    def started_by(initial):
        '''Each symbol that is an initial value, with the dependents that start at it.'''
        starts = {}
        for variable, value in initial.items():
            if isinstance(value, sympy.Symbol):
                starts.setdefault(value, []).append(variable)
        return {value: tuple(variables) for value, variables in starts.items()}

    original_starts = started_by(original_initial)
    reduced_starts = started_by(reduced_initial)

    graph = networkx.DiGraph()
    graph.graph['direction'] = direction
    if refused is not None:
        graph.graph['initial_conditions_refused'] = refused

    for index, symbol in enumerate(originals):
        attributes = {
            'layer': ORIGINAL,
            'bipartite': 0,
            'symbol': symbol,
            'index': index,
            'kind': original_kinds[symbol],
            'monomial': recoveries[index],
            'auxiliary': False,
            'normalised': symbol in sent_to_one,
            'must_be_supplied': False,
            'must_not_be_zero': (direction == FORWARD
                                 and symbol in divides_by[ORIGINAL]),
            'must_not_be_zero_round_trip': symbol in round_trip[ORIGINAL],
        }
        if symbol in original_values:
            attributes['value'] = original_values[symbol]
        if symbol in original_initial:
            attributes['initial_value'] = original_initial[symbol]
        if symbol in original_starts:
            attributes['initial_value_of'] = original_starts[symbol]
        graph.add_node((ORIGINAL, symbol), **attributes)

    for index, symbol in enumerate(names):
        auxiliary = index < translator.r
        normalised = auxiliary and monomials[index] in normalised_monomials
        attributes = {
            'layer': REDUCED,
            'bipartite': 1,
            'symbol': symbol,
            'index': index,
            'kind': reduced_kinds[index],
            'monomial': monomials[index],
            'auxiliary': auxiliary,
            'normalised': normalised,
            'must_not_be_zero': (direction == REVERSE
                                 and symbol in divides_by[REDUCED]),
            'must_not_be_zero_round_trip': symbol in round_trip[REDUCED],
        }
        attributes['must_be_supplied'] = normalised and direction == REVERSE

        # A normalised auxiliary carries no `value`, in either direction.  Writing 1 on it
        # would be reading one coordinate system in another: the reduction reaches that 1
        # by choosing a group element, which rescales the original symbols, so the
        # statement holds of the rescaled coordinates and not of the caller's.  Labelled
        # `mu_1 = 1/(k_1 s_0) = 1` it reads as a constraint on `k_1` and `s_0`, which are
        # the caller's to choose and are under no such constraint.  What is true of it --
        # that the reduction is free to normalise it away -- is said by `normalised`, and
        # shown by the hatch rather than by an equation.
        if not normalised and symbol in reduced_values:
            attributes['value'] = reduced_values[symbol]
        if symbol in reduced_initial:
            attributes['initial_value'] = reduced_initial[symbol]
        if symbol in reduced_starts and symbol in names:
            attributes['initial_value_of'] = reduced_starts[symbol]
        graph.add_node((REDUCED, symbol), **attributes)

    # The multiplier is indexed [original, reduced] and its inverse [reduced, original], so
    # each puts its own direction's source index first and neither needs transposing.
    if direction == FORWARD:
        exponents = translator.herm_mult
        sources, targets = (ORIGINAL, originals), (REDUCED, names)
    else:
        exponents = translator.inv_herm_mult
        sources, targets = (REDUCED, names), (ORIGINAL, originals)

    source_layer, source_symbols = sources
    target_layer, target_symbols = targets
    for row, source in enumerate(source_symbols):
        for column, target in enumerate(target_symbols):
            exponent = exponents[row, column]
            if exponent != 0:
                graph.add_edge((source_layer, source), (target_layer, target),
                               exponent=int(exponent))

    return graph


def _positions(graph, width=1.0, height=1.0):
    '''
    A fixed two-column layout, read off the ``index`` attributes.

    **The source layer is on the left, whichever direction this is**, so the arrows always
    run left to right.  Draw the forward graph beside the reverse one and the reduced
    column ends the first panel and begins the second, in the same vertical order, so a
    round trip reads as one continuous path across the pair: original, reduced, original.

    Deliberately not a force-directed layout.  Two of these get drawn to be compared --
    the pair above, or before a column operation against after -- and a layout that moves
    a vertex between the panels destroys exactly that.  Here a symbol's place depends only
    on the symbol and column orders.
    '''
    by_layer = {ORIGINAL: [], REDUCED: []}
    for node, data in graph.nodes(data=True):
        by_layer[data['layer']].append((data['index'], node))

    if graph.graph.get('direction', FORWARD) == FORWARD:
        columns = ((ORIGINAL, 0.0), (REDUCED, width))
    else:
        columns = ((REDUCED, 0.0), (ORIGINAL, width))

    positions = {}
    for layer, column in columns:
        nodes = sorted(by_layer[layer])
        count = len(nodes)
        for place, (_, node) in enumerate(nodes):
            offset = 0.5 if count == 1 else place / (count - 1)
            positions[node] = (column, height * (1.0 - offset))
    return positions


def _node_label(data, with_monomial=False, latex=True, show_normalisation=True):
    '''
    The symbol; what it equals, where the arrows point at it; its value when one is known,
    so a zero is on the figure rather than in a caption; and an arrow where the reduction
    sets it to 1.

    The chain before the arrow is joined with ``=`` because every part of it genuinely is
    equal: :math:`\\kappa_4 = c_0/s_0 = 0` says what the invariant is and what it comes to,
    which is a zero initial condition carried through a reduction in one line.

    **The arrow is not an equals sign**, and the distinction is the point.  A value is a
    fact about the system the caller wrote down.  A :math:`\\mapsto 1` is something the
    reduction *does*: it chooses the group element that normalises the auxiliaries, and
    that choice rescales the original symbols.  So :math:`s_0 \\mapsto 1` says the reduced
    system is written in coordinates where :math:`s_0` is 1 -- that the reduction measures
    concentration in units of :math:`s_0` -- and not that :math:`s_0` was ever 1.  Written
    with ``=`` beside a monomial in the caller's own parameters it would read as a
    constraint on parameters that are theirs to choose.

    `show_normalisation` is off coming back, where the arrow would be describing the wrong
    direction: the reduction normalises on the way out, and on the way back those same
    auxiliaries are the values a recovery has to be told.

    Where a dependent variable starts is said once, on the parameter that is its initial
    value: :math:`s_0 = s(0)`, :math:`\\kappa_2 = \\nu_1(0) = s_0/e_0`.  A reduced
    dependent may start at something that is not one parameter, a number or a monomial in
    several, and then it is a second line under the dependent itself:
    :math:`\\nu_1(0) = 1`.

    Set in mathtext by default, which :mod:`matplotlib` renders itself -- no LaTeX
    installation -- so ``kappa_1`` prints as :math:`\\kappa_1` and a quotient as a built-up
    fraction rather than with a slash.
    '''
    parts = [data['symbol']]
    for variable in data.get('initial_value_of', ()):
        parts.append(sympy.Function(str(variable))(0))
    if with_monomial:
        parts.append(data['monomial'])
    if 'value' in data:
        parts.append(data['value'])

    normalised = data['normalised'] and show_normalisation
    # A start that is a parameter is written on that parameter's node.
    own_line = ('initial_value' in data
                and not isinstance(data['initial_value'], sympy.Symbol))
    if latex:
        # expr_to_tex rather than sympy.latex: desr writes a negative subscript `k_m1`,
        # which sympy sets as a literal m.  display_tex because this is a figure, where
        # an inline fraction comes out half height.
        chain = ' = '.join(display_tex(expr_to_tex(part)) for part in parts)
        label = '${}{}$'.format(chain, r' \mapsto 1' if normalised else '')
        if own_line:
            label += '\n${}(0) = {}$'.format(
                display_tex(expr_to_tex(data['symbol'])),
                display_tex(expr_to_tex(data['initial_value'])))
        return label
    chain = ' = '.join(str(part) for part in parts)
    label = chain + (' |-> 1' if normalised else '')
    if own_line:
        label += '\n{}(0) = {}'.format(data['symbol'], data['initial_value'])
    return label


def _node_label_lines(data, with_monomial=False, latex=True, show_normalisation=True):
    '''
    A label as a symbol and two continuation lines, where it is long enough to want them.

    A parameter that is an initial value and also has an expression or a value reads
    :math:`\\kappa_4 = \\nu_1(0) = c_0/e_0 = 0` in one line.  Here it is the symbol, then
    ``= nu_1(0)``, then ``= c_0/e_0 = 0``, for the drawing to set on two lines with the
    equals signs under one another.  The same parts as :func:`_node_label`, in the same
    order.

    Returns:
        tuple or None: ``(symbol, [first line, second line])``, each line starting with
        its equals sign; :const:`None` for a label that stays on one line.
    '''
    whose = data.get('initial_value_of', ())
    rest = []
    if with_monomial:
        rest.append(data['monomial'])
    if 'value' in data:
        rest.append(data['value'])
    if not whose or not rest or data['auxiliary']:
        return None
    starts = [sympy.Function(str(variable))(0) for variable in whose]
    normalised = data['normalised'] and show_normalisation
    if latex:
        def line(parts, arrow=False):
            return '$= {}{}$'.format(
                ' = '.join(display_tex(expr_to_tex(part)) for part in parts),
                r' \mapsto 1' if arrow else '')
        return ('${}$'.format(display_tex(expr_to_tex(data['symbol']))),
                [line(starts), line(rest, normalised)])
    return (str(data['symbol']),
            ['= ' + ' = '.join(map(str, starts)),
             '= ' + ' = '.join(map(str, rest)) + (' |-> 1' if normalised else '')])


#: Where along an edge its exponent is written.  Every edge of a two-column layout has its
#: midpoint at the same `x`, so a single label position stacks all of them into one
#: illegible column; cycling through a few spreads them out.  Deterministic, so the same
#: edge is labelled in the same place in both panels of a comparison.
_LABEL_POSITIONS = (0.30, 0.45, 0.60, 0.75)

#: Node fills, named once so the key and the figure cannot drift apart.  The auxiliary
#: grey is dark enough to read as a different thing beside the other two rather than as a
#: paler version of them, and it is carried by the label as well as the marker: what the
#: grey marks is a whole quantity, not a dot.
_ORIGINAL_FILL = '#dce6f1'
_INVARIANT_FILL = '#e8e0ef'
_AUXILIARY_FILL = '#dcdcdc'
_BORDER = '#333333'

#: The auxiliaries are hatched as well as filled, for the same reason the negative edges
#: are dashed: a pattern survives greyscale printing and colour blindness, where a fill
#: alone can come down to "slightly different grey".  The hatch takes its colour from the
#: edge, so it stays legible however pale the fill is.
_AUXILIARY_HATCH = '///'

#: Marker shapes, by what the symbol **is**.  Shape is free to carry this because the
#: layer is already said by which column a vertex sits in -- and said reliably, since the
#: source layer is always on the left.  So shape and fill carry the two independent facts:
#: a square is a parameter and a circle a dependent variable whichever side it is on.
#:
#: Being an auxiliary is **not** one of these.  An auxiliary is a parameter or a dependent
#: like any other symbol, so it keeps its shape and the hatch says the rest: a monomial in
#: the parameters alone sits still whether or not the scaling moves it.
_KIND_SHAPES = (('parameter', 's'),
                ('dependent', 'o'),
                ('independent', 'D'))

#: How to say each kind in a key.
_KIND_LABELS = {'parameter': 'parameter',
                'dependent': 'dependent variable',
                'independent': 'independent variable'}

#: Behind the label it is the fill alone, no hatch.  The hatch has to be dense to read as
#: a pattern at marker size, and at that density it competes with the glyphs of a label
#: like :math:`\mu_1 = 1/(k_1 s_0) \mapsto 1`.  The marker carries the pattern, the label carries
#: the colour, and the two together still mark the whole quantity rather than a dot.
_AUXILIARY_LABEL_HATCH = None

#: How faint a node drawn as removed is.  Pale enough to read as gone, dark enough that a
#: reader can still see *what* went -- the count of what the normalisation spends is part
#: of what the figure is for.
_GONE_ALPHA = 0.22


def _swatch_side(legend, fontsize):
    '''
    The size in pixels of a marker of `fontsize` points, which is what a swatch is drawn
    at so that it matches the plain markers beside it.
    '''
    return fontsize * legend.figure.dpi / 72.0


def _square_swatch(legend, orig_handle, xdescent, ydescent, width, height, fontsize):
    '''A square swatch, matching the marker a parameter is drawn with.'''
    import matplotlib.patches

    side = _swatch_side(legend, fontsize)
    return matplotlib.patches.Rectangle(
        (width / 2.0 - xdescent - side / 2.0, height / 2.0 - ydescent - side / 2.0),
        side, side,
        facecolor=orig_handle.get_facecolor(), edgecolor=orig_handle.get_edgecolor(),
        linewidth=orig_handle.get_linewidth(), hatch=orig_handle.get_hatch())


def _circle_swatch(legend, orig_handle, xdescent, ydescent, width, height, fontsize):
    '''A round swatch, matching the marker a dependent variable is drawn with.'''
    import matplotlib.patches

    return matplotlib.patches.Circle(
        (width / 2.0 - xdescent, height / 2.0 - ydescent),
        radius=0.5 * _swatch_side(legend, fontsize),
        facecolor=orig_handle.get_facecolor(), edgecolor=orig_handle.get_edgecolor(),
        linewidth=orig_handle.get_linewidth(), hatch=orig_handle.get_hatch())


#: A key entry for an auxiliary has to be hatched, and a marker cannot be hatched, so it is
#: a patch -- and :mod:`matplotlib` draws every patch handle as a wide rectangle, which
#: would say nothing about which shape the entry is describing.  These draw the shape the
#: figure actually uses.
_KIND_SWATCHES = {'parameter': _square_swatch, 'dependent': _circle_swatch}

#: The round trip's mark: a dashed outline inside the vertex, this fraction of its area.
_ROUND_TRIP_SIZE = 0.45
_ROUND_TRIP_DASHES = (0, (2.0, 1.5))


def _dashed_circle_swatch(legend, orig_handle, xdescent, ydescent, width, height,
                          fontsize):
    '''The round trip's key entry: the dashed inner outline, on its own.'''
    import matplotlib.patches

    return matplotlib.patches.Circle(
        (width / 2.0 - xdescent, height / 2.0 - ydescent),
        radius=0.5 * _swatch_side(legend, fontsize) * _ROUND_TRIP_SIZE ** 0.5,
        facecolor='none', edgecolor=orig_handle.get_edgecolor(),
        linewidth=orig_handle.get_linewidth(), linestyle=orig_handle.get_linestyle())


def draw_symbol_graph(graph, ax=None, label_edges=True, label_expressions=True,
                      latex=True, legend=True, width=1.0, height=1.0, font_size=10,
                      node_size=320, faded=None, show_normalisation=None,
                      legend_kwargs=None, label_padding=0.11):
    '''
    Draw an exponent graph.

    Positive exponents are solid and negative ones dashed, which survives greyscale
    printing and colour blindness; colour reinforces that rather than carrying it.  A
    symbol the translation divides by is drawn with a heavy border, and a known value is
    written into the label, so the figure needs no key to the zero propagation.

    **Shape says what a symbol is** -- a square is a parameter, a circle a dependent
    variable, a diamond the independent one -- and fill says which layer it belongs to.
    Shape is free to carry the kind because the layer is already given by which column a
    vertex sits in, and given reliably, since the source layer is always on the left.

    **Being an auxiliary is a hatch, not a shape**, because it is the other axis: an
    auxiliary is a parameter or a dependent like any other symbol, and giving it a shape of
    its own would put two independent questions on one channel and leave no way to say
    which kind it is.

    Args:
        graph (networkx.DiGraph): From :func:`symbol_graph`.
        ax (matplotlib.axes.Axes, optional): Where to draw.  A new figure is made when this
            is omitted.  Pass one per panel to put two graphs side by side -- the layout is
            deterministic, so a symbol sits in the same place in both.
        label_edges (bool): Write the exponent on each edge.
        label_expressions (bool): On the layer the arrows point at, write what each symbol
            equals in terms of the other layer.  So the forward graph says what each
            invariant *is*, and the reverse one says how each original symbol comes back.
        latex (bool): Set the labels in mathtext, so ``kappa_1`` reads as
            :math:`\\kappa_1` and a quotient is a built-up fraction.  :mod:`matplotlib`
            renders this itself and no LaTeX installation is needed.
        legend (bool): A key to solid against dashed, and to the heavy border, which is
            only described when something carries it.
        width, height (float): The box the layout is drawn in.
        font_size (int): For the node and edge labels.
        label_padding (float): How far outside its column a label is written, as a
            fraction of `width`.
        node_size (int): Passed to :mod:`networkx`.
        faded (set, optional): Nodes to draw as removed -- pale, and every edge touching
            one pale with them.  They keep their places, which is the point: drawing the
            same graph twice with a set faded the second time shows what deleting it
            costs, and nothing else moves, so the two panels can be read against each
            other.
        show_normalisation (bool, optional): Whether a symbol the reduction sets to 1 says
            so with :math:`\\mapsto 1`.  Defaults to the forward direction alone, where the
            normalisation is performed; coming back, those same auxiliaries are the values
            a recovery has to be told, and an arrow there describes the wrong direction.
            Set it explicitly to draw the normalisation against a *reverse* graph, which
            is where the substitution can be watched being made.
        legend_kwargs (dict, optional): Passed to :meth:`~matplotlib.axes.Axes.legend`,
            over the defaults.  The key hangs under the axes, which is where the room is
            for a graph drawn on its own; a caller building a figure from several axes
            has the room somewhere else and places it with ``bbox_to_anchor`` and
            ``bbox_transform``, usually the figure's.

    Returns:
        matplotlib.axes.Axes: The axes drawn on.

    >>> import matplotlib
    >>> matplotlib.use('Agg')
    >>> from desr import ODESystem, ODETranslator
    >>> from desr.symbol_graph import symbol_graph, draw_symbol_graph
    >>> system = ODESystem.from_equations(['ds/dt = -k_1*e_0*s + k_1*c*s + k_m1*c',
    ...                                    'dc/dt = k_1*e_0*s - k_1*c*s - k_m1*c - k_2*c'])
    >>> translator = ODETranslator(system)
    >>> axes = draw_symbol_graph(symbol_graph(translator))
    >>> axes.get_xlim() is not None
    True
    '''
    import matplotlib.legend_handler
    import matplotlib.lines
    import matplotlib.patches
    import matplotlib.pyplot

    if ax is None:
        _, ax = matplotlib.pyplot.subplots(figsize=(7.0, 7.0))

    positions = _positions(graph, width=width, height=height)

    # Shape tracks the layer, so it still says which side a vertex belongs to when the
    # reverse graph puts the reduced layer on the left.  Grey is the auxiliary block,
    # which is the part of the reduced side that is not an invariant.
    faded = set() if faded is None else set(faded)
    normalisation = (graph.graph.get('direction', FORWARD) == FORWARD
                     if show_normalisation is None else show_normalisation)

    for layer, fill in ((ORIGINAL, _ORIGINAL_FILL), (REDUCED, _INVARIANT_FILL)):
        for kind, shape in _KIND_SHAPES:
            for auxiliary in (False, True):
                for gone in (False, True):
                    nodes = [node for node, data in graph.nodes(data=True)
                             if data['layer'] == layer and data['kind'] == kind
                             and data['auxiliary'] == auxiliary
                             and (node in faded) == gone]
                    if not nodes:
                        continue
                    borders = [2.5 if graph.nodes[node]['must_not_be_zero'] else 0.8
                               for node in nodes]
                    drawn = networkx.draw_networkx_nodes(
                        graph, positions, nodelist=nodes, ax=ax, node_shape=shape,
                        node_color=_AUXILIARY_FILL if auxiliary else fill,
                        node_size=node_size, edgecolors=_BORDER, linewidths=borders,
                        alpha=_GONE_ALPHA if gone else None)
                    if auxiliary:
                        drawn.set_hatch(_AUXILIARY_HATCH)

    # The round trip's mark sits inside the shape, dashed, so that it can share a vertex
    # with the bold border the direction drawn gives: a symbol can be needed by both.
    for kind, shape in _KIND_SHAPES:
        for gone in (False, True):
            nodes = [node for node, data in graph.nodes(data=True)
                     if data.get('must_not_be_zero_round_trip') and data['kind'] == kind
                     and (node in faded) == gone]
            if not nodes:
                continue
            inner = networkx.draw_networkx_nodes(
                graph, positions, nodelist=nodes, ax=ax, node_shape=shape,
                node_color='none', node_size=_ROUND_TRIP_SIZE * node_size,
                edgecolors=_BORDER, linewidths=1.0,
                alpha=_GONE_ALPHA if gone else None)
            inner.set_linestyle(_ROUND_TRIP_DASHES)

    for style, colour, keep in (('solid', '#1f3b63', lambda e: e > 0),
                                ('dashed', '#8c2f39', lambda e: e < 0)):
        for gone in (False, True):
            edges = [(tail, head) for tail, head, exponent
                     in graph.edges(data='exponent')
                     if keep(exponent)
                     and bool({tail, head} & faded) == gone]
            if not edges:
                continue
            networkx.draw_networkx_edges(graph, positions, edgelist=edges, ax=ax,
                                         style='dotted' if gone else style,
                                         edge_color=colour, node_size=node_size,
                                         arrowsize=12,
                                         alpha=_GONE_ALPHA if gone else None)

    # Labels go *outside* the columns, not on the markers: a marker big enough to hold
    # `kappa_1` or `c_0 = 0` would be a box of text rather than a vertex, and the middle of
    # the figure is needed for the edges.
    padding = label_padding * width
    target_layer = REDUCED if graph.graph.get('direction', FORWARD) == FORWARD else ORIGINAL
    for node, data in graph.nodes(data=True):
        x, y = positions[node]
        on_the_left = x < 0.5 * width
        # An auxiliary's label is set in the same grey as its marker, so the whole
        # quantity reads as the one thing the reduction is about to absorb.
        box = ({'boxstyle': 'round,pad=0.3', 'facecolor': _AUXILIARY_FILL,
                'edgecolor': _BORDER, 'linewidth': 0.8,
                'hatch': _AUXILIARY_LABEL_HATCH}
               if data['auxiliary'] else None)
        anchor = (x + (-padding if on_the_left else padding), y)
        with_monomial = label_expressions and data['layer'] == target_layer
        alpha = _GONE_ALPHA if node in faded else None
        lines = _node_label_lines(data, with_monomial=with_monomial, latex=latex,
                                  show_normalisation=normalisation)
        if lines is None:
            ax.text(anchor[0], anchor[1],
                    _node_label(data, with_monomial=with_monomial, latex=latex,
                                show_normalisation=normalisation),
                    fontsize=font_size, ha='right' if on_the_left else 'left',
                    va='center', bbox=box, alpha=alpha)
            continue

        # Two lines with the equals signs under one another.  Each piece is placed in
        # points from the anchor, so the block keeps its shape whatever the axes'
        # limits become; the widths are the text's own, which is measured.
        head, tails = lines
        renderer = getattr(ax.figure.canvas, 'get_renderer', ax.figure._get_renderer)()
        to_points = 72.0 / ax.figure.dpi

        def piece(words, align):
            return ax.annotate(words, xy=anchor, xytext=(0, 0),
                               textcoords='offset points', fontsize=font_size,
                               ha=align, va='center', alpha=alpha,
                               # Measured before the axes' limits are set, when the
                               # anchor is still outside them; clipped, an annotation
                               # reports no size at all.
                               annotation_clip=False)

        symbol = piece(head, 'right')
        continued = [piece(words, 'left') for words in tails]
        sizes = [written.get_window_extent(renderer) for written in continued]
        gap = 0.15 * font_size
        if on_the_left:
            equals = -max(size.width for size in sizes) * to_points
        else:
            equals = symbol.get_window_extent(renderer).width * to_points + gap
        upper, lower = (size.height * to_points for size in sizes)
        leading = 0.35 * font_size
        symbol.set_position((equals - gap, (lower + leading) / 2))
        continued[0].set_position((equals, (lower + leading) / 2))
        continued[1].set_position((equals, -(upper + leading) / 2))

    if label_edges:
        grouped = {}
        for tail, head, exponent in graph.edges(data='exponent'):
            # An edge drawn as removed keeps its line, faintly, so the reader can see what
            # went; its exponent is dropped, because a number is read before it is seen to
            # be pale and the panel fills up with arithmetic that no longer applies.
            if {tail, head} & faded:
                continue
            spread = (graph.nodes[tail]['index'] + graph.nodes[head]['index'])
            where = _LABEL_POSITIONS[spread % len(_LABEL_POSITIONS)]
            grouped.setdefault(where, {})[(tail, head)] = (
                '${}$'.format(exponent) if latex else str(exponent))
        for where, labels in sorted(grouped.items()):
            networkx.draw_networkx_edge_labels(
                graph, positions, ax=ax, label_pos=where,
                font_size=max(font_size - 2, 5), edge_labels=labels,
                bbox={'boxstyle': 'round,pad=0.15', 'facecolor': 'white',
                      'edgecolor': 'none', 'alpha': 0.85})

    if legend:
        handler_map = {tuple: matplotlib.legend_handler.HandlerTuple(
            ndivide=None, pad=1.1)}

        # With the text.  A marker set in points while the label shrinks with the figure
        # is a key whose shapes grow as the words get smaller, and a diamond -- drawn to
        # the same width as a circle and so taller -- shows it first.
        key_font = max(font_size - 1, 5)

        def marker(shape, face, border, scale=1.0):
            return matplotlib.lines.Line2D(
                [], [], linestyle='none', marker=shape,
                markersize=scale * key_font, markerfacecolor=face,
                markeredgecolor=_BORDER, markeredgewidth=border)

        handles = [matplotlib.lines.Line2D([], [], color='#1f3b63', linestyle='solid'),
                   matplotlib.lines.Line2D([], [], color='#8c2f39', linestyle='dashed')]
        labels = ['positive exponent', 'negative exponent']

        # Each of the rest only when something actually carries it, so the key never
        # describes an absent thing.  A graph can have nothing marked -- the reverse
        # direction of a reduction that divides by no reduced symbol, for one.
        # What a symbol is, in the shapes actually on the figure.  A neutral fill, since
        # the fill says which layer and these entries are about kind.
        present = {data['kind'] for _, data in graph.nodes(data=True)}
        for kind, shape in _KIND_SHAPES:
            if kind in _KIND_LABELS and kind in present:
                handles.append(marker(shape, 'white', 0.8))
                labels.append(_KIND_LABELS[kind])

        # Here rather than at the end, because it is another mark on those same shapes
        # and because it leaves the two auxiliary entries adjacent -- and a legend set
        # in columns fills them top to bottom, so adjacent is what puts the pair in a
        # column of its own.
        if any(data['must_not_be_zero'] for _, data in graph.nodes(data=True)):
            # Both shapes under the one label.  Either layer can carry the mark depending
            # on the direction drawn, so showing a single shape would read as a claim
            # about which layer it applies to.
            #
            # Smaller than the rest: two markers have to share one handle's width, and
            # at full size they touch.
            handles.append((marker('o', 'white', 2.0, scale=0.78),
                            marker('s', 'white', 2.0, scale=0.78)))
            labels.append('must not be zero')

        if any(data.get('must_not_be_zero_round_trip')
               for _, data in graph.nodes(data=True)):
            handle = matplotlib.patches.Patch(facecolor='none', edgecolor=_BORDER,
                                              linewidth=1.0, linestyle=_ROUND_TRIP_DASHES)
            handler_map[handle] = matplotlib.legend_handler.HandlerPatch(
                patch_func=_dashed_circle_swatch)
            handles.append(handle)
            labels.append('must not be zero, round trip')

        auxiliaries = [data for _, data in graph.nodes(data=True) if data['auxiliary']]
        if auxiliaries:
            def hatched(kind, text):
                '''One key entry, drawn in the shape the figure gives that kind.'''
                handle = matplotlib.patches.Patch(
                    facecolor=_AUXILIARY_FILL, edgecolor=_BORDER, linewidth=0.8,
                    hatch=_AUXILIARY_HATCH)
                handler_map[handle] = matplotlib.legend_handler.HandlerPatch(
                    patch_func=_KIND_SWATCHES[kind])
                handles.append(handle)
                labels.append('auxiliary, {}'.format(text))

            # Named by what each one costs to recover: a monomial in the parameters alone is
            # constant and supplies a constant of integration, while one that moves has to
            # be integrated.  Only the cases present are named.
            #
            # What then *becomes* of them -- normalised away, or supplied coming back --
            # is a property of the scheme and the direction rather than of the symbol, and
            # belongs in prose.  A key is for reading the marks.
            for kind, word in (('parameter', 'a constant of integration'),
                               ('dependent', 'a quadrature')):
                if any(data['kind'] == kind for data in auxiliaries):
                    hatched(kind, word)

        # One column.  Two splits the three kinds across the break -- and where they land
        # depends on how many entries there are, which varies with the figure -- so the
        # group that most wants reading together is the group that gets broken up.
        #
        # Under the axes, which is where the room is for a graph drawn on its own.  A
        # caller composing a figure out of several axes has the room somewhere else, and
        # says so with `legend_kwargs`.
        settings = dict(loc='upper center', bbox_to_anchor=(0.5, 0.0), frameon=False,
                        ncol=1, fontsize=key_font, handleheight=1.0,
                        handletextpad=0.7)
        settings.update(legend_kwargs or {})
        ax.legend(handles=handles, labels=labels, handler_map=handler_map, **settings)

    ax.set_axis_off()
    # Room for the labels outside the columns.  Text does not take part in autoscaling, so
    # a long symbol can still reach past this -- save with ``bbox_inches='tight'`` and it
    # will not be cut off.
    ax.set_xlim(-0.45 * width, 1.45 * width)
    ax.set_ylim(-0.12 * height, 1.12 * height)
    return ax


def node_positions(graph, width=1.0, height=1.0):
    """
    Where :func:`draw_symbol_graph` puts each vertex, as ``{node: (x, y)}``.

    For drawing something else beside a panel and keeping it in register.  A figure that
    puts a second picture next to a graph -- a substitution, a table of values -- wants
    its rows at the heights the symbols already have, so the eye can carry a symbol from
    one panel to the next; working those heights out again from the layout rule would be
    a second copy of it, free to drift.

    Args:
        graph (networkx.DiGraph): From :func:`symbol_graph`.
        width, height (float): As passed to :func:`draw_symbol_graph`.

    Returns:
        dict: ``{(layer, symbol): (x, y)}``.
    """
    return _positions(graph, width, height)
