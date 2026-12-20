0005: The normal Hermite multiplier is the default, and another may be supplied
===============================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

A Hermite multiplier of a matrix with more columns than its rank is not unique.  It is
unique up to right multiplication by

.. math::

   \begin{bmatrix} I_r & 0 \\ M & U \end{bmatrix}, \qquad U \text{ unimodular}

(:cite:`Hubert2013c`, Proposition 2.3(i)): column operations among the scale-invariant
columns, and adding multiples of them to the auxiliary columns, keep :math:`A V = [H, 0]`.
Each such multiplier gives other scale-invariants and auxiliaries.

Decision
--------

- Unless one is supplied, :math:`V` is the normal Hermite multiplier, the unique one with
  (a) :math:`H` in column Hermite normal form, (b) :math:`V_n` in column Hermite normal
  form, and (c) :math:`V_i` reduced against the pivot rows of :math:`V_n`
  (Proposition 2.3(ii)).
- ``is_normal_hermite_multiplier`` checks (a) to (c).
- ``ODETranslator(system, hermite_multiplier=V)`` takes another, if it is unimodular and
  :math:`A V` is in column Hermite normal form.  It need not be normal.

The normal multiplier is unique, so a system has one default reduction whatever routine
computed it.  Hubert & Labahn note that its triangular :math:`V_n` exhibits the preferred
rational sections and allows the parameter reduction scheme (Sect. 2.2).

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

The default reduction of a system depends only on the system and its symbol order
(:doc:`0031-parameters-then-the-independent-variable-then-the-dependents`).  A reduction
other than the default is reached from it by column operations, or by supplying a
multiplier.

Enforced by
-----------

- ``tests/test_matrix_normal_forms.py::TestHermiteMethods::test_normal_hermite_multiplier_example``
- ``tests/test_matrix_normal_forms.py::TestHermiteMethods::test_a_valid_but_unnormalised_multiplier_is_refused``
- ``tests/test_hubert_labahn.py::TestExample24::test_the_paper_multiplier_is_recognised_as_normal``
- ``tests/test_hubert_labahn.py::TestExample24::test_desr_computes_the_paper_multiplier``
