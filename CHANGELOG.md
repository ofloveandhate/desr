# Changelog

Notes for releases before 3.0.0 are on the
[releases page](https://github.com/ofloveandhate/desr/releases).

## 4.0.0

In development.  The defects found after 3.0.0, fixed, with the renames and
removals those fixes call for.  Not source-compatible with 3.x: a public name
that was renamed or removed has no alias, and its entry here says what
replaces it.

### Names

  - One set of default names for every reduction scheme, each kind counted
    from 1: `kappa_i` for the invariants in the parameters alone, `nu_i` for
    those that involve a variable, `mu_i` for the auxiliaries in the
    parameters alone, `xi_i` for the others, and `tau` for a clock the
    reduction rescales.  The general and dependent-variable schemes used
    Hubert & Labahn's `x_i` and `y_i`, so a column operation that moved a
    system from one scheme to another renamed every symbol.  A column is
    named by the role it has in the default reduction, so an option such as
    `normalise_parameters=False` keeps the names the default reduction
    gives, and the numbers have no gaps: the column taken as the clock and a
    symbol kept under its own name use up no number.  A clock column that an
    option keeps beside a clock of the same spelling takes the next number of
    its kind.  A default reduction, rebuilt from its equations alone and
    reduced again, comes back with every name unchanged.  (#117)
  - `new_indices_start_at` is 1 by default, so the names count as a paper
    does, `kappa_1, kappa_2, ...`; it was 0.  An index is a count within a
    kind and not a column number, which `column_of` gives.  (#117)
  - `PARAMETER_SCHEME_NAMES` and `GENERAL_SCHEME_NAMES` are replaced by
    `DEFAULT_NAMING_SCHEME`, and `RESCALED_CLOCK_NAME` is removed: it is
    `DEFAULT_NAMING_SCHEME['independent']`.  The naming scheme has a new
    key, `parameter_auxiliaries`, for the `mu_i`; `auxiliaries` names the
    `xi_i`.  A list of names for `dependents` names the invariants that
    involve a variable under every scheme; under the general scheme it named
    every invariant.  (#117)
  - A naming scheme that gives one pattern to two kinds, such as
    `{'auxiliaries': 'kappa'}`, is refused when it is set: both kinds would
    be numbered `kappa_1, kappa_2, ...`.
  - The column reports -- `column_names` and `column_kinds` -- and the symbol
    graph name the column a reduction takes as its clock after the clock, and
    call it
    `'independent'`, as `translate()` does, whether it is an invariant such
    as `k*t` or an auxiliary that is `t` itself.  They called the invariant a
    dependent `y_1`.  (#100)
  - `column_names` and `column_kinds` have one entry for every column of the
    multiplier under every scheme.  Under the dependent-variable scheme they
    had none for the clock's column, so `column_of` given a name after the
    clock found the column before it, and `multiplier_add_columns(
    column_of('nu_1'), ...)` operated on the clock.  `names_per_column` and
    `kinds_per_column`, which were the same reports with that entry put
    back, are removed: use `column_names` and `column_kinds`.  (#93)
  - `unit_table` under the dependent-variable scheme paired its names with
    the wrong columns, one short of the multiplier; under that scheme the
    column reports also name the clock as the naming scheme's `independent`
    says.
  - Under the dependent-variable scheme, `symbol_kinds` read the kinds off
    the full multiplier rather than the one the scheme reduces with, and
    could call a kept parameter a dependent.
  - The clock keeps its name exactly while it denotes the original clock,
    under every scheme; `rename_unchanged_symbols` no longer renames an
    unrescaled clock under the parameter scheme alone.
  - The dependent-variable scheme applies only while one column of the
    multiplier is the independent variable alone and no other column
    involves it; a column operation that changes that gives the multiplier
    to the general scheme.  Adding `t`'s column into `b`'s, which builds `t`
    into a second column, made `translate()` fail with a bare
    `NonSquareMatrixError`.  Adding `b`'s column into `t`'s, which asks for
    the clock `b*t`, was dropped: the reduced system was the one for `t`
    while `substitutions()` described `b*t`.  The general scheme now reduces
    it with `tau = b*t`.  Negating `t`'s column was dropped the same way; the
    general scheme keeps `t` as its clock and carries `1/t` as a dependent.
    `translate_dep_var` says why it cannot reduce such a multiplier.  (#89)
  - A list of names for `dependents`, with a reduction that keeps the clock
    column beside a clock of the same name, is refused with a message that
    says what to change; it was refused as a kept name meeting a generated
    one.
  - A name the translator gives a column, kept by the reduction or not, is
    refused when the original system has a symbol of that name that means
    something else.  The auxiliaries of the parameter scheme name the units
    in `unit_table`, and a model whose clock was called `x0` met them there
    unrefused.  A reduced abbreviation's name, such as `w_tilde`, is refused
    when it is a symbol of the original system.  Two different sympy symbols
    with one name, such as `Symbol('s', positive=True)` beside the plain `s`
    an equation is read with, are refused when the system is built or a
    symbol is added.  (#94)
  - A naming scheme that gives one name to two columns, such as
    `{'dependents': ['mu_1']}` beside the unit `mu_1`, is refused.  The
    parameter scheme set the unit to 1 by name and wrote the dependent's
    equation wrong.
  - A reduction names the symbols it generates with the index as a
    subscript: `kappa_1`, where it was `kappa0`.  A reduced system is typeset
    with subscripts and reads its own TeX back, initial conditions included
    (#116).  A naming-scheme pattern is followed by an underscore and the
    index, `'theta'` giving `theta_1`; a pattern that ends in an underscore,
    `'c_'`, gives `c_1`.
    (#112)
  - `to_tex` writes a name whose digits are part of it, such as `x1` or
    `totalCdc25`, upright, `\mathrm{x1}`, so that it reads back as that name.
    `x1` and `x_1` were both typeset `x_{1}`, and a system with both lost one
    of its equations when its TeX was read back.  See the page *Naming
    symbols*.  (#112)
  - `to_tex(digits_as_subscripts=True)` typesets the digits that end the
    first part of a name as a subscript, `z1` as `z_{1}`, and
    `from_tex(subscripts_as_digits=True)` reads a subscript of digits alone
    as part of the name, so a system written `z1`, `z2` reads back.  Both
    are off by default.  `tex_to_sympy` and `tex_to_sympy_one_line` take
    `subscripts_as_digits` too, and `expr_to_tex` takes
    `digits_as_subscripts`.  (#115)
  - One symbol given two equations is refused, naming the symbol and both
    equations, however the system is given.  `equations=` and `tex=` kept the
    later equation without a message.
  - A reduction in which a symbol it keeps unchanged has the name it
    generates for another column is refused with a `ValueError` that names
    it and points to `naming_scheme`, by every scheme.  The parameter scheme
    failed with a bare `AssertionError`, and so did the general scheme when
    the name was an auxiliary's.  (#113)
  - A naming scheme is refused when the translator is built if a name it
    gives is not a name: an `independent` such as `'2*u'`, an entry of a
    `dependents` list, a pattern whose first name would not be one, or a
    `definitions` suffix.  A clock called `2*u` was made.  An `independent`
    that is already a name of the reduced system is refused by the naming
    scheme, as every name given twice is.
  - `include_aux_vars` is renamed `include_auxiliaries`, in `translate`,
    `translate_general`, `expected_symbol_count` and
    `reduce_scaling_symmetries`.  An auxiliary may be a parameter.  (#131)
  - A symbol's kind is `'parameter'`, `'independent'` or `'dependent'`.
    Being an auxiliary is not a kind.  `symbol_kinds`, on a reduced system and
    on the translator, gives an auxiliary's kind.  It gave `'auxiliary'`.
    `auxiliary_names` says which symbols are auxiliaries.
    `ODESystem.symbol_kinds` is read from the system's own statements.  It is
    a dict on every system.  It was `None` on a system that is not a
    reduction.  (#135)
  - `ODETranslator.column_kinds` is removed from the public interface.  The
    columns are the multiplier's machinery.  `symbol_kinds` answers for the
    symbols.  `column_names` and `column_of` stay.  (#135)
  - `ODETranslator.auxiliary_kinds()` returns a dict keyed by each auxiliary
    column's name.  It returned a tuple in column order.  The tuple covered
    every auxiliary column, including those a reduction normalises away.  It
    could not be paired with `auxiliary_names` by position.  (#135)
  - The symbol graph's node attributes `auxiliary` and `normalised` are
    renamed `is_auxiliary` and `is_normalised`.  (#135)
  - `ODESystem.num_scaling_symmetries` is the number of scaling symmetries the
    system has: the rows of its `maximal_scaling_matrix()`.  It was `None` on
    an original system.  On a reduced system it was the number the reduction
    removed.  A reduced system can have symmetries of its own: Hubert &
    Labahn 6.6's general reduction has two.  (#140)
  - A reduced system records `reduction_scaling_matrix`, the scaling the
    reduction used, over the original symbols.  Its number of rows is the
    count the reduction removed.  It may be only part of the original's
    maximal scaling, when the translator was given `scaling_matrix=`.
    `desr.numerics` reads the reduction's layout from it.  (#140)
  - `ODESystem.symbol_table()` gives one row per symbol.  Its columns are
    `symbol`, `monomial`, `is_parameter`, `is_independent`, `is_dependent`,
    `is_rate_zero`, `is_scale_invariant`, `is_auxiliary`, `dimension`, `value`,
    `initial_value`, `initial_value_of` and `definition`.  Kind, role and
    being an auxiliary are separate columns.  A reduced symbol's role and
    dimension are measured against `reduction_scaling_matrix`.  An original
    system's are measured against its maximal scaling.  See the page *Symbols:
    kind, role and auxiliary*.  (#135)
  - `scaled_symbols` and `scale_invariant_symbols` filter the table by role.
    (#135)
  - `conserved_variables` is renamed `rate_zero_dependents`.  A quantity
    constant along solutions need not be one symbol.  (#135)
  - `ODETranslator.is_invariant_expr` is renamed `is_scale_invariant_expr`.
    (#135)
  - `ODETranslator.unit_table()` is renamed `dimension_table()`.  Its key
    `denotes` is renamed `monomial`, `of` is renamed `measures`, and
    `unit_monomial` is renamed `measured_in_monomial`.  Its key `role`,
    `'unit'` or `'value'`, is replaced by `is_auxiliary` and
    `is_scale_invariant`.  "Value" names a number given for a symbol.  (#135)
  - `ODESystem.dimensionless_expressions()` gives each row's statement under
    `statement`: an equation is `Eq(Derivative(x, t), F)`, an initial
    condition `Eq(x(0), x_0)`.  The key `of` is removed.  It named an initial
    condition's variable, which the row's quantity is not a condition of.
    `expression` is renamed `scale_invariant`: the quantity the statement
    forces every scaling to leave alone.  (#135)
  - `dimension_table()` measures against part of a system's scaling in desr's
    structural names.  A declared name may name a direction the part does not
    have.  It raised when a declaration did not hold under the part.  (#135)

### The translator

  - `dep_var_herm_mult`, `dep_var_inv_herm_mult`, `reverse_translate`,
    `reverse_translate_dep_var` and `reverse_translate_general` take no
    index of the independent variable: a translator is the reduction of one
    system and uses that system's.  The argument defaulted to 0, which is
    rarely where the independent variable is, and the result then had the
    wrong shape or failed with a bare `NonSquareMatrixError`.  (#96)
  - `variable_map` is removed.  It read the multiplier's columns as the
    parameter scheme lays them out, whatever scheme ran, and under another
    scheme named variables differently from `translate()`, or after the
    clock.  `substitutions()` gives every original symbol in the reduced
    ones under every scheme, and `column_names()` names every column.  (#97)
  - `forward_symbols_that_must_not_be_zero()` and
    `reverse_symbols_that_must_not_be_zero()` are replaced by
    `symbols_that_must_not_be_zero(direction)`, for `'forward'`, `'reverse'`
    and the new `'round trip'`: the symbols original to reduced and back,
    and reduced to original and back, need nonzero, as a pair
    `RoundTripSymbols(original, reduced)`.  Each side's are both directions'
    symbols written in that side's symbols, a monomial being nonzero exactly
    when each of its symbols is.  The sides are kept apart because a name
    given in the naming scheme may spell an original symbol and stand for
    something else.  The original side can include the independent
    variable, where a reduced variable is built from it.  The forward
    direction now also lists the symbols the reduced clock needs in order to
    move, every symbol of its monomial but the independent variable: a clock
    `a*c*t/b` stands still at `c = 0`, though nothing divides by `c`, and a
    reduction whose clock a value of zero would stop is refused, as one that
    would divide by it is; a run that keeps the original clock, with
    `rescale_clock=False`, is not.  The
    symbol graph marks the round trip with a dashed outline inside the
    vertex, on both sides and in either direction, as the node attribute
    `must_not_be_zero_round_trip`.  (#101)
  - `invariant_monomials`, `auxiliary_monomials`, `auxiliary_kinds`,
    `parameter_auxiliaries`, `normalisations`, `parameter_invariants`,
    `dependent_invariants`, `indep_var_invariants`, `rewrite_rules`,
    `moving_frame` and `rational_section` take no `variables`: they are
    written in the system's own symbols.  Nothing passed it but with the
    default, `auxiliary_kinds` called every auxiliary a dependent when given
    other symbols, and `normalisations` ignored it.
  - `named_symbols`, `symbol_kinds`, `invariant_names` and `auxiliary_names`
    take no `scheme` and no `include_aux_vars`: they describe the reduction
    `translate()` makes.  A reduction made another way is asked by running
    it and reading the result's own `named_symbols`, `symbol_kinds` and
    `auxiliary_names`, which is the only way to ask about
    `normalise_parameters` and `rescale_clock`, which these never took.
    `invariant_names()` names the invariants the reduction keeps, so it
    need not pair with `invariant_monomials()` column by column; to read
    names beside monomials that way, use `column_names()` with
    `forward_monomials()`.
  - `translate()` honours its options.  An option the scheme `scheme()`
    chooses cannot carry out sends the reduction to the general scheme:
    `normalise_parameters=False` under the parameter scheme, or
    `rescale_clock=False` where its clock is a rescaled one, and
    `include_aux_vars=False` under the dependent-variable scheme where it
    would keep an auxiliary.  They were ignored.  An option
    the scheme already satisfies changes nothing, so
    `translate(include_aux_vars=False)` under the parameter scheme is what
    it was.  `expected_symbol_count`, given no scheme, counts for the
    scheme `translate()` would use with the same options, so the two agree:
    it is the way to count the symbols of a reduction without making it.
  - Every scheme carries the constraints, rewritten in the reduced symbols
    by the one rewrite.  Only the parameter scheme did, so a general or
    dependent-variable reduction lost them.  A constraint that the
    multiplier writes through an invariant involving a variable, after a
    column operation that mixes a variable into a parameter group, is
    refused, with the constraint, what it becomes and what to change.
  - `NumericTranslator.auxiliary_growth_rates` gives the rates where an
    auxiliary is `t` itself, such as `dz/dt = c*z**3`.  It refused them,
    and failed on an index with `include_aux_vars=False`.
  - Every scheme records the same normalisations, `normalisations()`,
    whenever it sets its parameter auxiliaries to 1, and none when told
    not to.  The general scheme recorded none when it kept no auxiliaries,
    though it had normalised them.
  - A column whose monomial is the independent variable itself is taken as
    the clock under every option.  `rescale_clock=False` declines only a
    rescaled clock, `k*t`.  It used to keep such a column as an extra
    variable equal to `t`, where the scaling leaves time alone.  The general
    scheme now gives the dependent-variable scheme's answer there, which for
    Hubert & Labahn's Example 6.4 is the paper's.
  - `translate_dep_var` takes no `rescale_clock`, which it accepted and
    ignored: under that scheme the clock is already invariant.
  - `extend_rectangular_matrix` takes no `check_unimodular`: it returns a
    unimodular matrix or refuses.  With the check off it returned one of
    another determinant, which its own docstring says it does not.
  - `sympy_helper.is_equation` takes no `check_true`, which it never read,
    and asks only whether its argument is a `sympy.Equality`: under a sympy
    version not numbered 0.7.5 or 1.x it compared the argument with `True`.
  - `column_names`, `column_kinds` and `column_of` take no `scheme`: they
    describe the translator as it stands, under the scheme `scheme()` gives,
    as every other report of the columns does.  With one set of names the
    argument changed at most the clock column's name.
  - `reverse_translate` reverses by the scheme `scheme()` gives, all three
    of them, where it guessed between the general and dependent-variable
    schemes by the number of values and never reached the parameter scheme.
    A number of values that scheme's reverse does not take is refused with a
    `ValueError` naming the scheme and what it takes; a count another scheme
    takes was dispatched to that scheme, and its error named it.  It returns
    a tuple under every scheme.  (#136)
  - `column_of` refuses an integer, a bool or anything else that is neither
    a monomial nor a name with a `ValueError` saying what it takes.  It
    failed with sympy's `AttributeError`.  (#137)

### Building a system

  - `from_equations`, `from_dict`, `from_tex` and so `ODESystem(...)` take no
    `is_reduced`.  A system is reduced when a reduction made it, which
    records how; one declared reduced by hand carried no such record.
  - `ODESystem.constraint_symbols` is removed; nothing called it.
  - The options of `from_equations`, `from_dict` and `from_tex` are
    keyword-only, so that one removed does not move the others into its
    place.
  - An equation for the independent variable other than `dt/dt = 1` is
    refused with a `ValueError` that names the symbol and quotes the
    equation, in a dict, in `equations=` and in `tex=`.  That covers a
    dependent variable named as `indep_var`.  It was an `AssertionError`
    with no message.  `dt/dt = 1.0` is accepted as `dt/dt = 1` is.  (#95)
  - `from_equations` reads the independent variable from the equations:
    `ODESystem(equations=['dx/ds = -k*x'])` is a system in `s`, and the lines
    a system prints read back as that system.  A line written in `t` settles
    that it is `t`, so `da/db = 3` beside `dx/dt = ...` is still a relation
    between the parameters `da` and `db`.  Lines in more than one variable,
    none of them `t`, are refused by name, and `indep_var` says which it is.
    A line refused as a relation that is shaped like a derivative in another
    variable says so.  (#91)
  - A derivative line may be spaced, `d space / d time = ...`.  It was
    recognised as a derivative and then refused as an invalid equation.
  - `from_tex` builds the system in the independent variable the TeX is
    written in: `\frac{dz}{ds} = \frac{z}{s}` is a system in `s`, where it
    was a system in `t` with `s` a parameter, and a system's own `to_tex()`
    reads back as that system.  Every derivative is written in the one
    variable, or the TeX is refused, naming them.  `from_tex` takes
    `indep_var`, for TeX that does not say: a prime read as a derivative is
    in the variable the other lines or `indep_var` give, and in `t`
    otherwise.  An `indep_var` that is not the variable the TeX is written
    in is refused.  (#90)
  - In TeX, `\frac{dx}{dt}` is a derivative only as the whole left-hand
    side of a line.  Everywhere else a `\frac` is a fraction: on a
    right-hand side `\frac{da}{db}` is the ratio of the symbols `da` and
    `db`, and `\frac{d k}{d + n}` is `d*k/(d + n)` with `d` a parameter.
    It was read as a derivative wherever it began a side, and the rest of
    the side was dropped.  `\frac{\delta}{\delta_2}` is a ratio too, where
    it was read as a derivative of `elta`.  (#99)
  - A rate that contains a derivative is refused, however the system is
    given: a system is first order and explicit.  A derivative written out
    in a rate reads as two symbols, so `dx/dt = -k*dy/dt` is refused where
    `y` is a dependent variable of the system and `t` its independent
    variable.  Symbols named `dy` and `dt` are ordinary otherwise.  (#99)
  - `\dfrac`, `\tfrac` and `\cfrac` are read as `\frac`.  `\dfrac{a x}{b}`
    on a right-hand side was `a*d*x/b`, with a parameter `d` that nobody
    wrote; `\tfrac` multiplied by `t` and `\cfrac` by `c`.
  - `subs` refuses a left-hand side that mentions a name the system does not
    have, as a symbol or a defined name, and says which and what the system
    has.  A misspelt name, or one a reduction no longer makes, gave the
    system back unchanged.  (#120)
  - A dict given to `ODESystem` or `from_dict` may give a symbol `None`, which
    declares it a parameter, as `derivatives` holds one: so
    `ODESystem(dict(zip(system.symbols, system.derivatives)),
    indep_var=system.independent_variable)` rebuilds a system's equations
    with all its parameters.  Only the equations are rebuilt; definitions,
    initial conditions, constraints and values are given separately.  It
    failed with an `AttributeError`.  `None` for the
    independent variable is refused.  (#127)
  - `rename_indep_var` is removed: `subs({t: new})` renames the independent
    variable.  `rename_indep_var` accepted a name the system already had, or
    an expression, and left the old name in the definitions, so the system
    could no longer be scaled; `subs` refuses the first two and renames
    everywhere.  A reduction renames its clock the same way.  (#92)
  - `subs` drops a symbol only when the substitution takes it out: one it
    replaces, or one that only what it replaced mentioned.  It dropped every
    parameter nothing mentioned, whatever was substituted, so renaming `t`
    lost a declared parameter the equations did not use.
  - `from desr.ode_system import *` gives `ConflictingParameterValues`,
    which the module's `__all__` left out, and a test requires every name
    the package exports to be in its own module's `__all__`.  (#130)
  - `ChemicalReactionNetwork.from_diagram` reads a two-way arrow,
    `A <-> B`, as the two reactions `A -> B` and `B -> A`, each with its
    own rate constant.  It failed with a SymPy error about `A <`.  A line
    with no arrow or more than one is refused with a `ValueError` that says
    how to write it.  (#141)
  - Two systems are equal when they state the same thing.  `==` compares
    the constraints, initial conditions, values, same-dimension requirements
    and declared physical dimensions as well as the symbols, equations and
    definitions; it ignored them, so a system with a constraint was equal to
    the same system without it, though the two reduce differently.  Rates
    and the other expressions are compared as functions, so a rate written
    two ways is one rate (`expand()` missed `x/(1 + x)` against
    `(x + x**2)/(1 + x)**2`), and constraints as relations, in any order.
    How a reduced system was made is not compared.  Nor is the symbol order,
    but two equal systems in different orders may reduce differently, and
    `==` says so with a `UserWarning`.  (#139)

### Dimensions

  - `require_same_unit({x: expr})` is replaced by
    `require_same_dimension(lhs, rhs)`, one requirement `[lhs] = [rhs]` a
    call, shaped like `add_constraint(lhs, rhs)`.  It requires a dimension
    and not a unit, as its own error message already said.  Requirements
    accumulate across calls, where a second call replaced the first (#86);
    a symbol may appear in as many as it needs, where a dict keyed by symbol
    held one and a literal with the key twice kept the last without a word;
    either side is any expression in the system's symbols and defined
    names, or a number, which is dimensionless, where a plain Python number
    raised `AttributeError` (#87).  `dimension_requirements` is a tuple of
    `(lhs, rhs)` pairs.  A side that is 0, or simplifies to 0, or that a
    substitution makes 0, is refused: 0 has no dimension.
  - A same-dimension requirement on a defined parameter, such as
    `[K] = 1` with `K := k*m`, is written out in full when the scaling is
    computed.  `maximal_scaling_matrix()` refused it, having written out
    one side only.  (#88)
  - `ODESystem.is_dimensionless(monomial)`: whether every scaling of the
    system leaves a monomial alone, which is `dimension_of(monomial) == 1`.
    (#69)
  - `dimension_of` refuses a name the system does not have and 0, and gives
    an abbreviation the dimension of what it stands for.  It took an unknown
    name, and an abbreviation, to be dimensionless.
  - `dimensionless_expressions` writes a same-dimension requirement in the
    system's symbols, as the exponent matrix reads it, and gives its `of` as
    the `(lhs, rhs)` pair.

### Reading and writing TeX

  - `from_tex` reads a line by splitting it into tokens and parsing them,
    where it dropped every backslash and inserted multiplication by
    pattern.  Every command is one it knows or refused by name.
  - Commands: a Greek or other letter, `\alpha`, is its name;
    `\cdot` and `\times` multiply; `\,`, `\;`, `\:`, `\!`, `\quad` and
    `\qquad` are space.  Any other command, `\exp` and `\vec` among them,
    is refused by name.  They were read as symbols, `a \cdot x` as
    `a*cdot*x`, or failed with a SymPy error.  (#108)
  - Braces group: `x^{2}` is `x**2`, `{a} x` is `a*x`.  Operands side by
    side multiply, `\frac{a}{b}x` as `\frac{a}{b} x` does.  An exponent
    without braces is one character, as TeX sets it, and `x^23` is refused,
    since TeX shows it as x² 3.  These failed with a Python or SymPy error.
    (#109)
  - What TeX shows two ways, or other than it reads, is refused: two numbers
    side by side, `2 3`, which TeX shows as 23; a product directly after a
    division, `a/b c` or `1/2x`, which could be (a/b) c or a/(b c); and
    `1.2.3`.  `a/b * c` and `\frac{a}{b} c` are read.
  - A name from square brackets or text mode stands apart from its
    neighbours: `k[ATP]` and `k\textrm{ATP}` are the product of `k` and
    `ATP`, where they were the one name `kATP`.  The page *Naming symbols*
    describes how square brackets are read.
  - A square bracket, parenthesis or brace without its partner is refused,
    saying which.
  - A control character where a command's backslash would be is refused:
    in a Python string that is not raw, `'\tau'` is a tab followed by `au`,
    and was read as the symbol `au`.
  - Under `primes='derivative'`, a prime is a derivative only on a bare
    left-hand side and is refused anywhere else, in an initial condition,
    a fraction or under a dot included.
  - `from_tex` refuses a line that is not an equation, a definition, an
    initial condition or a value, such as `x + k`; it failed with an
    `AttributeError`.
  - `\dot{x}` and `\dot x` as a whole left-hand side are the derivative of
    `x`, in the time the other lines or `indep_var` give.  `\ddot` and a dot
    in a rate are refused.  `\dot` failed with a SymPy error.  (#106)
  - An accent reads back as the name `to_tex` writes it for: `\tilde{x}` and
    `\widetilde{Cdk}` are `x_tilde` and `Cdk_tilde`, `\tilde{k}_{25}` is
    `k_25_tilde`, and `\hat`, `\bar` and their wide forms likewise.  (#107)
  - `x^{\prime}` and `x^\prime` are read as `x'` is.
  - A Greek letter is read wherever a name may stand: in a subscript,
    `x_{\alpha}`, and in an initial condition, `\nu_{0}\left(0\right)`, so a
    reduced system with initial conditions reads its own TeX back.  (#116)
  - `to_tex` writes names itself rather than through sympy's printer,
    which styled some: `xdot`, `xhat` and `xvec` are written as they are
    spelled, not as accents; `Alpha` is `Alpha`, not `\mathrm{A}`; several
    subscripts are separated by commas, `k_0_1` as `k_{0,1}`, where it was
    `k_{0 1}` and read back as `k_01`; a name ending in `prime` ends in a
    prime, `V_25prime` as `V_{25}'`; and only an `m` before digits is a
    minus, so `k_max` is `k_{max}`, where it was `k_{-ax}`.  Every name of
    letters, digits and single underscores reads back.  (#114)
  - `lambda`, the other Python keywords, `True`, `False`, `Lambda` and `Chi`
    are symbols in equations, a dict and TeX, as `beta` is.  They failed
    with a SymPy error, and `x and y` was read as `y`.  (#110)
  - `scaling_symmetries` names its factor `lambda`, `lambda_1`, ...,
    typeset as the Greek letter, where it was sympy's spelling `lamda`.
    `lamda` is a name like any other and is typeset as it is spelled.
  - `\ddot{y}` or `\dddot{y}` in a rate is refused under its own name; the
    message called it `\dot{y}`.  (#133)

## 3.0.0

Scaling symmetry reduction of ODE systems, after Hubert & Labahn (2013).

Not source-compatible with 2.x.  A general-scheme reduction now produces a
different system: two steps that 2.x left undone are done by default, and
each can be turned off.

### Reductions

  - `translate_general` normalises the parameter auxiliaries and identifies a
    clock invariant with the independent variable, both by default, both
    controlled by `normalise_parameters` and `rescale_clock`.  Passing
    `False` to each reproduces Hubert & Labahn's reduction exactly.  The
    options reach `translate` and `translate_dep_var` too.
  - An auxiliary that is a monomial in the original parameters alone is
    constant, so it can be set to 1.  That is a choice of units, not an
    assumption, and the choice is recorded in the caller's own symbols on
    the reduced system's `normalisations`.
  - `translate_general` and `translate_dep_var` take a system with initial
    conditions.  Each reduced
    dependent starts at the value of its monomial at the start, stated in the
    reduced parameters.  A case with no such value is refused by name: the
    independent variable in an invariant with a dependent that has an initial
    condition, a dependent used as a unit, an invariant mixing dependents with
    and without initial conditions, or a division by a zero initial value.
  - A reduced system reports as parameters only the ones its equations use.
  - The reduced clock is called `t` only when it denotes `t`.  Where an
    invariant has been identified with it, the clock is a rescaled time and
    is named `tau`, as the parameter scheme already named the same quantity.
    A reduction that identifies nothing keeps `t` — including every general
    reduction that normalises nothing, and Hubert & Labahn 6.6, whose clock
    invariants all involve a dependent variable.
  - `substitutions()` writes each original symbol in the reduced system's own
    symbols, under every scheme.  It applies both of a reduction's steps, so
    no image names a column the reduction spent.
  - A system with no scaling symmetry has a scaling matrix with no rows, as
    Hubert & Labahn's Proposition 5.1 gives it, and its reduction is the
    identity.  It used to be given a row of zeros, counted as one symmetry,
    and reduced to equations that were not true.  Reducing a reduced system
    therefore returns it unchanged.
  - A scaling matrix passed to `ODETranslator` must have full row rank, and
    one that does not is refused.
  - A reduced symbol that denotes the original symbol of the same name is
    not a name clash.
  - An invariant that is one of the original symbols keeps that symbol's
    name: a dimensionless parameter, a clock the reduction does not rescale,
    and every symbol of a system with no scaling symmetry, which therefore
    reduces to itself.  An auxiliary is always given a new name.  Setting
    `rename_unchanged_symbols` to `True` in the naming scheme gives every
    invariant a generated name instead.
  - `translate_dep_var` accepts a scaling matrix written over the symbols
    other than the independent variable, as the same scaling with a zero
    column there.  This raised `IndexError` before.  A matrix of any other
    width is refused with a message that says so.
  - `expected_symbol_count` is right for the dependent-variable scheme
    when an auxiliary is a monomial in the parameters alone and is
    normalised away.  It returned `n` whatever the reduction did.
  - `ODESystem.from_dict` and `from_equations` accept `initial_conditions`.
    They raised `TypeError` for any value of it.  `from_dict` no longer
    adds the independent variable to the dict it is given.
  - `smith_normal_form` is right for every integer matrix.  It failed an
    internal assertion on about one small matrix in ten.
  - The general scheme takes an invariant `k*t`, with `k` a monomial in the
    parameters, as its clock `tau` whenever there is one, and the reduced
    system then has no `t`.  This is a change of independent variable and
    no longer waits on the normalisation making `k` equal to 1.  With it
    the general scheme gives the parameter scheme's system wherever that
    scheme applies.  `rescale_clock=False` keeps `t`.
  - An invariant built from the parameters alone is named from the naming
    scheme's `parameters` entry, `kappa` by default, under every scheme.
    The general and dependent-variable schemes used to call it `y`.
  - `NumericTranslator.reverse` returns the original time the reduced
    values determine.  Where the reduced clock denotes `t` it returned the
    clock as given, which is the original time only when Hubert & Labahn's
    constant `c` is 1; a reduced solution with another `c` came back with
    the right values against the wrong times.
  - `ODETranslator.isolate_clock()` puts the translator in a basis of the
    invariants in which the independent variable appears in only one.
    Where that one is `k*t`, an autonomous system reduces to an autonomous
    one.  It changes the translator, as the `multiplier_*` operations do,
    and is something a caller asks for.

### Building a system and a translator

  - `ODESystem` is built from forms that say which derivative belongs to
    which symbol: `ODESystem({x: rate, ...})`,
    `ODESystem(equations=['dx/dt = ...'])` or `ODESystem(tex=...)`.  A bare
    string is refused, since equations and LaTeX read some text differently,
    and so are the parallel lists of variables and derivatives the
    constructor used to take.  `from_dict`, `from_equations` and `from_tex`
    stay.
  - A translator is the reduction of one system.  `ODETranslator(system)`
    builds it, and keeps a copy of the system; `from_ode_system` is gone,
    without an alias.  `ODETranslator(system, scaling_matrix=A)` reduces by
    a scaling of one's own, and a matrix without the independent variable's
    column is taken to have a zero there.  A translator can no longer be
    built from a bare matrix.
  - No method takes a system.  `translate`, `translate_parameter`,
    `translate_dep_var`, `translate_general`, `isolate_clock` and
    `expected_symbol_count` lost their `system` argument, as the methods
    that report on a reduction had already: `scheme`, `invariant_names`,
    `auxiliary_names`, `column_names`, `column_of`, `named_symbols`,
    `symbol_kinds`, `variable_map`, `parameter_invariants` and
    `dependent_invariants`.  The options of `translate`, `translate_general`
    and `translate_dep_var` are keyword-only, so a system passed where one
    used to go is refused rather than read as a flag.
  - `symbol_graph(translator, direction=...)` reads the translator's own
    system, and takes no other.
  - `extend_from_invariants` no longer takes `variables`, which read the
    invariants in a different order from the scaling matrix's when the two
    differed.  `is_invariant_expr` no longer takes `variable_order`.  Both existed for a
    translator with no system.
  - The dict for `ODESystem` and `from_dict` may hold names and expressions
    as strings, read as `equations=` reads them.
  - `extend_from_invariants` changes the translator it is called on, as the
    `multiplier_*` operations and `isolate_clock` do, instead of returning a
    new one.  `translator.copy()` keeps the original; `copy.copy` shared the
    multiplier before, and is now the same as `copy()`.  The extension puts
    the invariant columns in the order the schemes read them, and its
    docstring says what is kept, what is chosen, what is completed and when
    no completion exists.  A choice that cannot be part of an integer basis
    is refused in the chosen monomials' own terms.
  - `order_invariant_columns()` puts the invariant columns in that order:
    parameter invariants, then those with the independent variable, then
    those with a dependent.  After column operations it is what lets the
    parameter scheme apply, where a page used to build the permutation by
    hand.
  - `ODESystem.subs` is one map applied to everything the system holds, all at once,
    so the order of the pairs does not matter and `{x: y, y: x}` swaps two names.
    The equations, initial conditions, constraints, same-unit requirements and
    parameter values are all substituted, and the records of a reduced system
    follow.  A rename keeps the symbol's place, equation, value and kind, including
    a dependent that no rate mentions, which used to vanish with its equation, and
    a parameter, which used to move to the end of the parameter block and change
    what was normalised.  The independent variable can only be renamed.
    It refuses: a dependent variable replaced by anything but a new name, since its
    equation would need the chain rule (reduced systems used to allow this, and got
    the equations wrong); a parameter made equal to something that moves; a rename
    onto a name the system keeps, which gave it two symbols of one name; and any
    number but 0, since a value such as `a = 2` holds in one choice of units and
    substituting it loses the symmetry that rescales it -- record it with
    `update_parameter_values` instead.  Merging two parameters whose values differ
    raises `ConflictingParameterValues`.  `subs_constraints` and
    `new_symbols_are_parameters` are gone.
  - A dependent variable given a value in a relation read by `from_tex` or
    `from_equations` is refused with the form a starting value takes, `x(0) = ...`.
  - `translate` no longer takes `naming_scheme`.  Set it at construction or
    with `set_naming_scheme`, so one reduction cannot be named two ways.
  - A reduced system carries what it needs to describe itself:
    `named_symbols`, `symbol_kinds`, `normalisations`, `auxiliary_names`,
    `forward_monomials` and `original_system`.

### Definitions

  - A system is stated by four kinds of statement: equations; definitions,
    `name := expression`; constraints among parameters the system has; and values.
    A definition says what a name stands for.  One in parameters alone gives a
    parameter (`K_m := (k_m1 + k_2)/k_1`), which has a dimension and can be a unit.
    One involving a variable gives an abbreviation (the cell cycle's `[Cdk]`): the
    equations keep it as written, it is not a symbol, and every computation writes it
    out, so the symmetries are those of the expanded equations.  A definition that does
    not scale consistently under them is refused, and so is a cycle, by name.
  - The order of statements does not matter: a name used before it is defined is
    settled once it is.  `add_definition` adds a definition, and `definitions` and
    `abbreviations` read them.  `from_tex` reads `:=` and `\coloneqq`, and
    `from_equations` reads `:=`, alongside initial conditions, values and constraints.
    `repr` prints a definition as `name := expression`, and `to_tex` as `&:=`.
    `from_tex(..., sub_defns=True)` is gone: the definitions are kept instead of
    substituted.
  - `add_constraint` relates parameters the system already has.  A new name is
    refused, pointing to `add_definition`, and so are variables and abbreviations.
  - `subs` naming an expression (`{a_2 + a_12: b_22}`) records the definition, so the
    system keeps the model's symmetries: two for the linear compartment model, where
    the lumped model written directly has three.  A definition that a substitution
    makes refer to itself becomes a constraint.  A defined name may be replaced by what
    its definition becomes, and by nothing else.  `subs` only substitutes;
    `expanded()` and `factored()` rewrite the equations.
  - A reduction carries the definitions through.  A defined parameter's image is
    defined in the reduced parameters (`kappa2 := kappa1 + 1`).  An abbreviation
    becomes an abbreviation of the reduced system, written in its symbols and named
    with the naming scheme's new `definitions` suffix, `_tilde` by default
    (`Cdk_tilde := 1 - nu2 - nu3`).  Under the parameter scheme the reduced equations
    are written with them, each checked against the expanded reduction.
  - `to_tex` typesets a name ending in `_tilde`, `_hat` or `_bar` with that accent,
    wide over a name of more than one letter: `k_25_tilde` is `\tilde{k}_{25}` and
    `Cdk_tilde` is `\widetilde{Cdk}`.

### Dimensions

  - `ODESystem.dimensions_of()` gives each symbol's structural dimension,
    derived from the scaling matrix with nothing declared.  They are written
    `[t]`, after the symbol that names the direction.
  - `set_dimension`, `set_dimensions` and `physical_dimensions_of()` are the
    overlay: declare `[t] = time` and the rest follows.  Naming changes no
    matrix.  Every symbol gets a dimension: where the declarations reach, in
    the names declared; where they do not, the rest keeps desr's own name,
    so declaring only time leaves `k_1: 1/([e_0]*time)`.  With nothing
    declared it is `dimensions_of()`.
  - `scaling_symmetries()` reports a symmetry as an action —
    `t -> lamda*t, k_2 -> k_2/lamda` — checked against the equations.
  - `unit_table()` is the reduction's symbols with what each denotes, what it
    measures and what it is measured in.  `num_units_and_dimensions()` counts
    them: a reduction coins `r` units measuring however many dimensions.
  - Also `dimension_of`, `dimension_matrix`, `symbols_by_dimension`,
    `dimensionless_expressions`, `exponent_matrix_hnf` and
    `scaling_symmetry_rows`.

### Figures

  - `desr.figures.flowchart_figure` draws a reduction as nine numbered boxes
    of matrices, page-text wide and as tall as it needs.
  - `desr.figures.symbol_map_figure` draws it as a chain of five systems and
    the four maps between them.  Its width is measured from what is in it,
    so a small system gives a figure about one page-text wide; `size` sets
    it by hand.
  - A dependent variable with an initial condition is shown where it starts.
    The symbol graph's nodes carry `initial_value`, and the parameter that is
    an initial value carries `initial_value_of` and is drawn as
    `s_0 = s(0)`.  A reduction that refuses the initial conditions still has
    a graph, which records the reason as `initial_conditions_refused`.
  - `desr.symbol_graph` is the exponent graph both are built on, with
    `ODETranslator.symbol_graph` and `draw_symbol_graph` as the way in.
  - Neither figure computes anything.  Every matrix, monomial, dimension and
    substitution on either page comes from a getter, so a figure drawn for a
    model desr has never seen is as right as the library is.

### Renames

  - The option `identify_indep_var` is `rescale_clock`, on `translate`,
    `translate_general`, `translate_dep_var` and `expected_symbol_count`.
    The step takes an invariant `k*t` as the clock; it no longer identifies
    an invariant with `t`.  There is no alias.
  - `NumericTranslation` is `NumericTranslator`, and is built from a reduced
    system rather than from a system and a translator.
    `ODESystem.numeric_translator()` is the short way to one.
  - `symbols_that_must_not_be_zero` and
    `reduced_symbols_that_must_not_be_zero` are
    `forward_symbols_that_must_not_be_zero` and
    `reverse_symbols_that_must_not_be_zero`, named for the direction rather
    than for the symbol set.  The old `reduced_` name claimed the reduced
    system's symbols and returned the column names, which include the columns
    a reduction spends.
  - `translate_parameter_substitutions` is gone.  `substitutions()` gives the
    same dict, in the same order, wherever the parameter scheme applies, and
    holds under every scheme, where the old method refused all but one.  It
    takes no system: it reports on the one the translator was built from.
    There is no alias.
  - `reorder_variables`, `default_order_variables`, `expected_variable_count`
    and `equation_variables` are `reorder_symbols`, `default_order_symbols`,
    `expected_symbol_count` and `constraint_symbols`.  Each orders, counts or
    collects symbols, parameters included, and a variable is a symbol that
    varies.  There are no aliases.
  - `column_monomials` is `forward_monomials`, beside `reverse_monomials`.
  - `indep_var_invariant` is `indep_var_invariants`, and returns all of them.
  - `units_and_dimensions` is `num_units_and_dimensions`, because it counts.
  - `r` keeps working, and `num_scaling_symmetries` says what it is.

### The short ways

  - `system.reduce_scaling_symmetries()` is
    `ODETranslator(system).translate()`, and
    `system.translator()` is the translator.  Each is exactly the lines it
    stands for.
  - `ConflictingParameterValues` and `TexParseError` are exported from the
    package, with the two numeric exceptions, so every exception the
    library defines can be caught with one import.
  - Symbols are made with `to_symbol` throughout.  `sympy.var`, which
    also writes each name into a module's globals, is no longer used.

### Packaging

  - `desr` is on PyPI: `pip install desr`.  `pyproject.toml` declares the build
    system, and the metadata carries classifiers, keywords and the licence as
    an SPDX expression.

  - numpy, scipy and networkx are requirements, for `desr.numerics` and the
    symbol graph.  matplotlib is not: the figures need it, and drawing
    without it says so.  `import desr` loads none of the four, and CI checks
    a bare install.
  - `desr.figures` ships with the package.

Every change since 2.0.3:
[v2.0.3...v3.0.0](https://github.com/ofloveandhate/desr/compare/v2.0.3...v3.0.0).
