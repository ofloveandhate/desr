# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this project is

`desr` (Differential Equation Symmetry Reduction) is a Python library for reducing the number of parameters in dynamical systems by finding scaling symmetries. It implements algorithms from Hubert & Labahn (2013). The primary use case is nondimensionalisation of ODE systems.

## Commands

**Install:**
```bash
pip install .
```

**Run doctests for a single module:**
```bash
python -m pytest --doctest-modules desr/ode_system.py
```
(`python -m doctest desr/ode_system.py` loads the file outside the package, and its
relative imports fail.)

**Run all doctests via Sphinx:**
```bash
cd docs && make doctest
```

**Run unit tests:**
```bash
python -m pytest tests/ -n auto
```
`-n auto` runs them on every core, with `pytest-xdist`, which is a tool for testing and not
a requirement of desr; the tests are independent, and on one core the suite takes three
times as long.  CI runs them the same way.
Tests live in the top-level `tests/` directory, split by subject, and are not shipped in
the wheel (`setup.py` packages `desr` only). `tests/test_edge_cases.py` holds adversarial
systems; anything marked `unittest.expectedFailure` there is a known, unfixed bug and will
turn into a failure when it is fixed.

numpy, scipy and networkx are requirements of desr. matplotlib is not, since only the
drawing needs it, but it is required for *testing*: the suite imports it unconditionally
rather than skipping, since a suite that skips a module when its dependency is missing
reports a success it has not earned. There are no extras: someone missing a part
installs it and runs again, and nobody goes back to reinstall desr with an extra.

## Architecture

The reduction pipeline flows: `ODESystem` → `ODETranslator` → reduced `ODESystem`. The
system computes its own exponent and scaling matrices; the translator holds the
multiplier and every choice that makes a reduction. (ADR-0001, ADR-0012)

The public names are exported from the package, so a whole workflow is one import:
`from desr import ODESystem, ODETranslator`. `desr/__init__.py` holds the list in
`__all__`; submodules stay reachable as attributes (`desr.matrix_normal_forms`) for
everything finer-grained. The numeric names (`NumericTranslator`,
`InsufficientKnownValues`, `ConflictingKnownValues`) resolve through a module-level
`__getattr__` rather than an eager import, because `desr.numerics` loads numpy and
`import desr` should not pay for it. `desr.symbol_graph` and `desr.figures` resolve the
same way, for networkx and matplotlib. `tests/test_namespace.py` pins both halves of that. (ADR-0027)

### Core modules

**`desr/ode_system.py` — `ODESystem`**
Stores a system of ODEs as parallel tuples of `symbols` and `derivatives`. The independent variable (default `t`) is always included with derivative `1`. The constructor takes only forms that say which derivative belongs to which symbol:
- `ODESystem({x: rate, ...})` — a dict; `ODESystem.from_dict` is the same
- `ODESystem(equations=['dx/dt = ...'])` — plain equations; `ODESystem.from_equations`
- `ODESystem(tex=r'\frac{dx}{dt} = ...')` — LaTeX; `ODESystem.from_tex`
- A bare string is refused (equations and LaTeX read some text differently), and so are
  parallel lists. The library builds systems from parallel tuples internally, through
  the private `ODESystem._from_variables`; nothing public does. (ADR-0053, ADR-0006)
- `exponent_matrix()` — build the exponent (power) matrix used by the scaling algorithm
- `maximal_scaling_matrix()` — compute the scaling matrix `A` from the system
- `reorder_symbols(order)` — the symbol order affects which parameters get normalised out (ADR-0031)
- `update_initial_conditions(...)`, `add_definition('name := expr')`, `add_constraint(lhs, rhs)` — enrich the system before reduction
- `symbol_table()` — one row per symbol: kind, role, being an auxiliary, dimension, value, initial value, definition (ADR-0063)
- `reduction_scaling_matrix` — on a reduced system, the scaling the reduction used, over the original symbols; `num_scaling_symmetries` counts the rows of a system's own `maximal_scaling_matrix()` (ADR-0063)

**`desr/ode_translation.py` — `ODETranslator`**
The reduction engine. Holds a `scaling_matrix` (rows = scaling dimensions, columns = variables) and its column Hermite normal form multiplier `V`. Key methods:
- `ODETranslator(system)` — built from the system it reduces, which it copies;
  `ODETranslator(system, scaling_matrix=A)` for a scaling of one's own (a matrix
  without the independent variable's column is taken to have a zero there)
- `translate()` — produce the reduced `ODESystem`. **No public method takes a system**:
  a translator is built from the one system it translates and reports on that one. The
  internal `ODETranslator._from_matrix` builds a translator with no system, for the
  deflated scaling of the dependent-variable scheme only. (ADR-0041, ADR-0014)
- `invariant_monomials()` — the scaling-invariant monomials (each one becomes a reduced symbol)
- `auxiliary_monomials()` — the auxiliaries, normalised to 1 where they are constant (ADR-0042)
- `multiplier_add_columns(i, j, power=1)` — manually adjust which invariants are chosen; column j must be an invariant column, column i may be an auxiliary (ADR-0016, ADR-0037, ADR-0049, ADR-0057)
- `substitutions()` — each original symbol in terms of the reduced ones, under every scheme (ADR-0054, ADR-0015)

**`desr/matrix_normal_forms.py`**
Integer matrix algorithms: Hermite Normal Form (`hnf_row_lll`, `hnf_col_lll`, `normal_hnf_col`, `normal_hnf_row`, `is_normal_hermite_multiplier`), computed by python-flint and reported in Hubert & Labahn's convention, and Smith Normal Form (`smith_normal_form`, which the reduction does not use). These are the computational backbone, and they are exact: SymPy integer matrices, with numpy used only in `desr.numerics`. The translator's default multiplier is the normal one. (ADR-0022, ADR-0032, ADR-0002, ADR-0005)

**`desr/chemical_reaction_network.py` — `ChemicalReactionNetwork`**
Builds `ODESystem` objects from chemical reaction networks specified via `ChemicalSpecies`, `Complex`, and `Reaction` objects, with mass-action rates and one rate constant per pair of complexes. (ADR-0008)

**`desr/sympy_helper.py`, `desr/tex_tools.py`**
Utilities: SymPy expression manipulation, LaTeX parsing/rendering.

### Key design notes

- Symbols are ordered, and the order matters: it is the column order of the scaling matrix, so it changes the Hermite form and the multiplier, and with them which parameters the normalised auxiliaries are made of. desr does not try to normalise any particular parameter; the matrices decide, and column operations on the multiplier change them directly. The parameters early in the order tend to be the ones normalised; that is how the Hermite form comes out, not a goal desr pursues. Use `reorder_parameters()` within the parameters, or `reorder_symbols()` for the whole order. Methods that order, count or collect every symbol say "symbols" in their names, never "variables". (ADR-0031)
- **The vocabulary.** *Symbols* are every name a system declares, and what `n` counts;
  symbols = parameters + variables. The *variables* are the ones that vary: the
  independent variable and the dependent variables. Say "symbols" whenever parameters are
  included — "the symbol order", "n symbols" — and "auxiliaries", never "auxiliary
  variables", since an auxiliary may be a parameter. (ADR-0033)
- **Kind, role and auxiliary.** Three properties of a symbol, each relative to something
  different. A *kind* (parameter, independent, dependent) is relative to a system and read
  from what it states. A *role* (scaled, scale-invariant) is relative to a scaling: an
  original system's maximal one, or `reduction_scaling_matrix` for a reduced system. Being
  an *auxiliary* is relative to a reduction: the first `r` columns of its multiplier. An
  auxiliary is not a kind. Say "scale-invariant", never bare "invariant" in new prose.
  `symbol_table()` gives each its own column. (ADR-0034, ADR-0063)
- **True-or-false names.** A fact is named `is_`: a table column, a graph node attribute,
  a yes-or-no method. A requirement is named `must_`. An option takes neither. (ADR-0063)
- **Parameters versus dependent variables.** A symbol with no equation is a *parameter*
  (`system.parameters`); it is stored as `None` in `system.derivatives`. A symbol other than
  the independent variable with an equation is a *dependent variable*
  (`system.dependents`), and that includes a dependent whose equation says `0`
  (`system.rate_zero_dependents`) — writing `dw/dt = 0` is a deliberate statement, not a way of declaring a
  parameter. `parameters=[...]` at construction, or `system.make_parameter(name)`
  afterwards, discards such an equation and makes the symbol a parameter. Say
  "parameter", never "constant"; `constant_variables`, `num_constants` and
  `non_constant_variables` were removed in 2.0 without aliases. (ADR-0025, ADR-0010)
- **Equality.** Two systems are equal when they state the same thing: the same symbols
  and every statement, expressions compared as functions (exact for rational ones),
  constraints as relations.  How a reduced system was made is not compared; the symbol
  order is not either, but equal systems in different orders give a `UserWarning`, so a
  test comparing a reduction with a hand-written system writes it in the reduction's
  order. (ADR-0062)
- `repr` lists only variables that have equations, then names the parameters on a
  `parameters:` line. `to_tex` omits parameters entirely.
- **The four kinds of statement.** A system is stated by *equations*; *definitions*,
  `name := expression`, a named subexpression; *constraints*, relations among
  parameters the system already has, which narrow the symmetries (ADR-0007); and *values*,
  numbers tracked for a symbol.  A definition in parameters alone gives a *defined
  parameter*: a symbol, with a column, that can be a unit.  A definition involving a
  variable gives an *abbreviation*: not a symbol, but notation the equations keep as
  written.  There is no third kind.  Every computation works from the expanded system
  (`_for_reduction()`, `_expressions`), so the symmetries are those of the equations
  with every abbreviation written out, and a definition that does not scale
  consistently under them is refused.  `add_constraint` refuses a new name and points
  to `add_definition`; a new name on a `=` line of `from_tex` or `from_equations` is
  refused the same way.  `subs` turns an introduced name (`{a_2 + a_12: b_22}`) into a
  definition rather than forgetting what it stood for (ADR-0056).  A reduction carries the
  definitions through: reduced abbreviations are named with the naming scheme's
  `definitions` suffix (`_tilde`), and under the parameter scheme the reduced equations
  are folded back into them, each fold checked against the expanded reduction. (ADR-0055,
  ADR-0029)
- **pytest is the primary test mechanism**, in the top-level `tests/`. Doctests are
  documentation and a backstop: they are string comparison, which is how `rational_section()`
  once printed its result and returned `None` with its doctest passing. Behaviour shown in
  `docs/source/examples/*.rst` should also be asserted in `tests/`, so a regression surfaces
  before anyone builds the docs.
- Example code lives in the documentation. `docs/source/examples/*.rst` are the worked
  examples, as prose with doctests, and a figure one of them draws is a script beside it
  in `docs/source/examples/scripts/`, rendered into the page by `.. plot::`. There is no
  top-level `examples/` folder: its scripts were run by CI and tested by nothing else,
  which is how a parameter-ordering bug survived until one of them tripped over it. In
  an `.rst` page, put a sentence between a `.. math::` block and a doctest block; an
  indented doctest directly after the math is taken as part of it and never runs.
  To typeset what a page computes, do not copy a doctest's TeX output into a math block:
  `.. math-from-doctest:: reduced.to_tex()` (`docs/source/_ext/`) runs the page's
  examples above it and sets the string as an `align` block, so it cannot go stale.
- The figures are library code, in `desr/figures/`, and need matplotlib:
  `flowchart_figure` draws a reduction as nine boxes of matrices, `symbol_map_figure`
  draws it as a chain of systems. Neither computes anything — every matrix, monomial,
  dimension and substitution on either page comes from a getter, so a figure drawn for a
  model desr has never seen is as right as the library is. Keep it that way: if a figure
  needs a quantity, the library should be the one to work it out. (ADR-0047)
- The naming scheme controls the names of the reduced symbols. It is a **dict** over the keys
  `parameters`, `independent`, `dependents`, `parameter_auxiliaries`, `auxiliaries`,
  `definitions` (the suffix on a reduced abbreviation's name, `_tilde` by default) and
  `rename_unchanged_symbols` (`False` by default: an invariant that is one of the original
  symbols keeps that symbol's name); all are optional, and one left out takes its value from `DEFAULT_NAMING_SCHEME`, the same under
  every reduction scheme: `kappa_i`/`nu_i` for invariants in the parameters alone / involving
  a variable, `mu_i`/`xi_i` for auxiliaries split the same way, and `tau` for a rescaled
  clock (a clock that is not rescaled keeps its name). `ODETranslator._names_by_column` is
  the one place names are made: each column is named by what it is in the default reduction,
  each kind counted from 1 (`new_indices_start_at`) without gaps. No two patterns may be the same. (ADR-0059, ADR-0019, ADR-0046) The positional
  3-tuple was removed in 2.0: its order followed the symbol order, which changed, so
  re-reading it would have silently re-pointed every entry. (ADR-0030, ADR-0020)
- `exponent_matrix` was previously called `power_matrix` — watch for stale references in docs/comments. (ADR-0021, ADR-0011)

## Design decisions

`docs/source/adr/NNNN-<the-decision-as-a-claim>.rst` records why desr is the way it is,
one decision or one connected group of decisions to a record. `docs/source/adr/index.rst`
gives the fields and sections, and lists every record by hand under "Accepted" or
"Superseded or withdrawn", so a new record needs a line there and a superseded one moves.
`tests/test_adr.py` checks the form, the lists, and that every test a record names exists.

- A record explains what was decided and why, mathematically or computationally. It
  quotes no one and does not say who decided. It cites only what a reader can follow:
  tests, the bibliography, issues, PRs and commits.
- Tests are named as literals, ``tests/test_names.py::test_x``, not linked, so the docs
  are not tied to where the repository is hosted.
- A record may point to the explanation page for its topic; no page outside
  `docs/source/adr/` links to a record.
- Write one for a choice someone could reasonably undo. A change that undoes a recorded
  decision supersedes the record in the same PR: the new record's `Supersedes` names the
  old one, whose status becomes `Superseded by` the new one. A superseded record is
  written only for a choice that was in a tagged release; a form that changed before any
  release goes in the Rejected section of the record that stands.
- An accepted record is not rewritten. A later decision that changes part of it without
  undoing it is a new record whose `Amends` names the old one. The old one stays
  Accepted and gains `Amended by`. Only typos, links and references to renamed tests are
  corrected in place. A renamed function or keyword is not edited into an older record.
- Records are numbered in the order the decisions were made. Records of Richard Tanburn's
  2016-2018 work are reconstructed from the code and its history, and say `Reconstructed`
  in place of a date.
- A rule in this file that a record explains cites it, as `(ADR-0004)`.

## Writing for GitHub

**Do not hard-wrap prose in pull request bodies, issue bodies, or comments.** Write each paragraph as one line and let GitHub wrap it. GitHub renders a newline inside a paragraph as a line break in comments and as ragged text elsewhere, so manually wrapped lines read badly online. The same goes for list items: one line each.

Commit messages too: GitHub shows them, and a body wrapped at 72 columns reads there as ragged short lines. Write each paragraph of a commit body as one line. The subject line stays short.

Code blocks and tables keep whatever layout they need.
