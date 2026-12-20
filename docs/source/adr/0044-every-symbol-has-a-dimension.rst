0044: Every symbol has a dimension read from the scaling matrix, and declared physical dimensions change no matrix
==================================================================================================================

:Status: Accepted
:Decided: 2026-11-12

Context
-------

A scaling symmetry rescales each symbol by a power of a factor, and the powers for a symbol
are its column of the scaling matrix :math:`A`: its weight.  Read multiplicatively, a weight
is a dimension.  These dimensions come from the equations, and there are :math:`r` of them.
The dimensions a modeller means, such as time and concentration, are among them, since a
dimensionally consistent system is invariant under its own changes of unit, but there are
often fewer: some symmetries of the equations are not changes of unit.  Which directions are
physical is something only the modeller can say.

Decision
--------

- ``dimensions_of()`` gives every symbol's structural dimension, with no input:

  .. math::

     [s] = \prod_{i=1}^{r} D_i^{A_{i,s}},

  where the direction :math:`D_i` is named after a symbol that lives in it alone at weight
  :math:`\pm 1`, weight :math:`+1` preferred.  For Michaelis–Menten,
  :math:`[k_1] = 1/([e_0][t])`, and :math:`[c] = [s] = [e_0]` follows from the equations
  without a declaration.  An invariant has dimension 1, since :math:`A` annihilates its exponents.
- ``set_dimension(symbol, dimension)`` declares a physical dimension, and
  ``physical_dimensions_of()`` writes every symbol's dimension in the declared names where
  the declarations reach and in desr's own names where they do not.  On Michaelis–Menten,
  declaring ``t`` as time and ``e_0`` as concentration determines all seven symbols;
  declaring only ``t`` leaves ``e_0: [e_0]``.
- The declarations are consistent exactly when every structural invariant is physically
  dimensionless.  The check and the derivation are one computation, the solve for a map
  :math:`\varphi` with :math:`\varphi(\text{weight}(s)) = \text{declared}(s)`; when it has no
  solution the declarations are refused, with a message saying that some combination left
  unchanged by every scaling was given a dimension.
- Declaring changes no matrix.  :math:`A`, the multiplier and the reduction are the same
  before and after.
- ``ODETranslator.num_units_and_dimensions()`` gives the number of dimensions as ``None``
  until the declarations reach every direction, since two directions nobody named might be
  one dimension.
- ``scaling_symmetries()`` writes each row of :math:`A` as the action it is,
  ``t -> lambda_1*t, k_2 -> k_2/lambda_1``.
- A dimension is a product of names with integer powers.  A sum, or a fractional power, is
  refused.

:math:`[x]` is the dimension of :math:`x`, not its unit.

Rejected
--------

- Reporting a dimension the declarations do not reach as 1.  Setting the free parameters of
  the solve to zero called a concentration dimensionless when nobody had said what one of
  the directions was.
- Reporting such a dimension as ``None``.  desr knows it exactly, in its own names, and
  ``None`` said less than that.
- Taking the declarations as input to the scaling.  A change of unit is already one of the
  scalings the equations admit, so declaring which directions are physical adds a reading
  and narrows nothing.
- ``num_dimensions``, a further name for a rank.  It undercounted, without saying so, when
  the declarations did not reach every direction.

Consequences
------------

Dimensions are there for every system without input, and a few declarations determine the
rest.  A wrong declaration, or equations that are not dimensionally consistent, show up as a
refusal.  Because no matrix changes, a declaration cannot change a reduction.

Enforced by
-----------

- ``tests/test_ode_system.py::TestPhysicalDimensions::test_naming_changes_nothing``
- ``tests/test_ode_system.py::TestStructuralDimensions``
- ``tests/test_ode_system.py::TestDimensionMatrix::test_it_annihilates_the_exponent_matrix_too``
- ``tests/test_ode_system.py::TestScalingSymmetries``
- ``tests/test_ode_system.py::TestDimensionOfAMonomial``
- ``tests/test_full_row_rank.py::TestASystemWithNoScalingSymmetry::test_every_symbol_is_dimensionless``

See also
--------

:doc:`/explanations/dimensions`
