0061: A same-dimension requirement is one relation per call, and requirements accumulate
=========================================================================================

:Status: Accepted
:Decided: 2026-12-16

Context
-------

Some facts about dimensions are known only to the modeller: the equations do not say that a
threshold is measured in the units of the concentration it is compared with.  Such a fact
narrows the scaling symmetries to those under which both sides scale alike.  As a monomial,
:math:`[\mathrm{lhs}] = [\mathrm{rhs}]` says that :math:`\mathrm{lhs}/\mathrm{rhs}` is
invariant, so it adds that monomial's exponents to the exponent matrix as one more column.

Decision
--------

``require_same_dimension(lhs, rhs)`` states one requirement, shaped like
``add_constraint(lhs, rhs)``.

- Either side is an expression in the system's symbols and defined names, or a number.  A
  number is dimensionless, so ``require_same_dimension('x', 1)`` makes ``x``
  dimensionless.
- A defined name stands for its definition, and both sides are written out wherever the
  scaling is computed.
- A requirement is a relation, as a constraint is.  Requirements accumulate across calls,
  a symbol may appear in as many as it needs, and ``dimension_requirements`` lists them as
  ``(lhs, rhs)`` pairs.
- A name the system does not have is refused.  So is a side that is 0, or that a
  substitution makes 0: 0 has no dimension.
- It requires a dimension, a scaling weight, and not a unit, a reference quantity of a
  dimension.

``is_dimensionless(monomial)`` asks whether every scaling of the system leaves a monomial
alone, which is ``dimension_of(monomial) == 1``.

Rejected
--------

- ``require_same_unit({x: expr})``, in v1.0.0 to v3.0.0, which held its requirements in a
  dict keyed by symbol.  A second call replaced the first; a symbol could carry one
  requirement, and a dict literal with a key twice kept the last without a word; a plain
  Python number raised ``AttributeError``; a requirement on a defined parameter made
  ``maximal_scaling_matrix()`` refuse the system.  It was named for units while requiring a
  dimension, which its own error message called it.

Consequences
------------

Requirements compose as constraints do, and ``subs`` carries them with the rest of the
system.

Enforced by
-----------

- ``tests/test_same_dimension.py::TestTheSidesHaveOneDimension``
- ``tests/test_same_dimension.py::TestRequirementsAccumulate``
- ``tests/test_same_dimension.py::TestDefinitions``
- ``tests/test_same_dimension.py::TestRefusals``
- ``tests/test_same_dimension.py::TestIsDimensionless``

See also
--------

:doc:`/explanations/dimensions`
