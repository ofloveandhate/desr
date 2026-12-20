0058: A system is first-order and explicit, and its independent variable is the one it is written in
=====================================================================================================

:Status: Accepted
:Decided: 2026-12-14

Context
-------

A system's text says which variable it is written in, through its derivatives.  Text can
also say things a first-order explicit system cannot hold: a derivative inside a rate, an
equation for the independent variable other than :math:`\mathrm{d}t/\mathrm{d}t = 1`, two
equations for one symbol, a second derivative, or derivatives in several variables.
Read loosely, each gives a different system without an error.

Decision
--------

A system is first-order and explicit: each dependent variable has one equation,
:math:`\mathrm{d}x/\mathrm{d}t = f`, whose right-hand side contains no derivative.

- In plain equations, the lines say the independent variable.  ``dx/ds = ...`` alone
  makes a system in :math:`s`.  Beside a line in :math:`t`, ``da/db = 3`` is read as a
  relation between the parameters ``da`` and ``db``, a constraint, and refused if the
  system does not have them.  Lines in several variables, none of them :math:`t`, are
  refused by name, with ``indep_var`` as the way to say which.
- In TeX every derivative is in one variable, and ``\frac{dx}{dt}`` is a derivative only
  as a whole left-hand side; anywhere else a ``\frac`` is a fraction.
- A rate that reads as a derivative is refused, by a narrow guard: ``dy`` and ``dt``
  together, where :math:`y` and :math:`t` are the system's own.
- An equation for the independent variable other than :math:`\mathrm{d}t/\mathrm{d}t = 1`
  is refused; ``1.0`` is accepted, since it is ``1``.
- Two equations for one symbol are refused.
- A higher-order equation is refused.  desr does not convert it to a first-order system.

Rejected
--------

- Reading ``\frac`` as a derivative wherever it begins a side.
- A broad guard that refuses any name beginning with ``d``.  Names such as ``da`` and
  ``db`` are legitimate parameters.
- Building every system in :math:`t` and treating the variable it is written in as a
  parameter.
- Checking the clock's equation with a bare ``assert``.

Consequences
------------

A system is either read as written or refused with a message naming what is wrong.
Higher-order equations, and partial differential equations, need a reader of their own,
and would change the interface when they come.

Enforced by
-----------

- ``tests/test_ode_system.py::TestEquationsSayTheirIndependentVariable::test_the_lines_say_which_it_is``
- ``tests/test_ode_system.py::TestEquationsSayTheirIndependentVariable::test_beside_a_line_in_t_a_ratio_of_parameters_is_a_constraint``
- ``tests/test_ode_system.py::TestEquationsSayTheirIndependentVariable::test_lines_in_two_variables_and_none_in_t_are_refused_by_name``
- ``tests/test_tex_parsing.py::TestAFractionIsADerivativeOnlyAsAWholeLeftHandSide``
- ``tests/test_tex_parsing.py::TestTheTexSaysItsIndependentVariable``
- ``tests/test_refusals.py::TestTheIndependentVariablesOwnEquation::test_any_other_rate_is_refused_in_a_dict``
- ``tests/test_refusals.py::TestTheIndependentVariablesOwnEquation::test_stating_that_it_is_1_changes_nothing``
- ``tests/test_names.py::TestTwoEquationsForOneSymbol``
