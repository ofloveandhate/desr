0011: The exponent matrix was called power_matrix
=================================================

:Status: Superseded by :doc:`0021-a-name-says-what-the-thing-is`
:Decided: Reconstructed

Context
-------

The scaling symmetries of a system are read from a matrix with a row for each symbol and a
column for each term of the equations, taken relative to its equation's left-hand side:
for :math:`\mathrm{d}x/\mathrm{d}t = a x - b` the columns hold the exponents of
:math:`a t` and :math:`b t / x`.  Hubert & Labahn call it the matrix of exponents.

Decision
--------

``ODESystem.power_matrix`` returned it.  The name was in releases 0.1 to 1.1.0.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

"Power" is also a physical dimension, energy per unit time, and desr works with
dimensions.  The method is now ``exponent_matrix``, desr's name for the matrix of
exponents, under :doc:`0021-a-name-says-what-the-thing-is`: a matrix is named for what it
holds, and "exponent" says what its entries are without a second meaning.  The old name
has no alias.

Enforced by
-----------

- ``tests/test_vocabulary.py::TestRenamedNamesAreGone::test_power_matrix_is_exponent_matrix``
