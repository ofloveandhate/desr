0004: desr reported the mirror of Hubert & Labahn's Hermite normal form, with the parameters last
=================================================================================================

:Status: Superseded by :doc:`0032-desr-reports-hubert-and-labahns-hermite-normal-form`
:Decided: Reconstructed

Context
-------

There are two conventions for the column Hermite normal form, each the mirror of the other,
related by reversing the order of the rows and of the nonzero columns.  Hubert & Labahn's
(:cite:`Hubert2013c`, Definition 2.1) puts the pivot of each column at its last nonzero
entry.  Havas, Majewski and Matthews' (:cite:`Havas1998`) puts it at the first.

Decision
--------

desr reported the Havas–Majewski–Matthews form, which came with the routine that computed
it (:doc:`0003-the-hermite-form-was-computed-by-a-pure-python-routine`): the pivot of each
column its first nonzero entry, zeros above it, and the pivot row reduced to the left.  The
symbols were ordered (independent variable, dependents, parameters), and the units a
reduction normalised came from the end of the order.  The form was in releases 0.1 to
1.1.0.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

desr's output could not be compared with Hubert & Labahn's, whose theory it implements.
For their Example 6.6, release 1.1.0 gives the scale-invariants ``t*z_1**3`` and
``z_1**5*z_2``, the second being their ``z_1**2*z_2/t`` times the first, and the auxiliary
``z_1**4*z_2`` where they have ``t*z_1**2``; the documentation reached their answer only
through a column operation applied by hand.  The check of a normal multiplier was written
for neither convention: on Example 2.4 it accepted 6 of 18 multipliers that are not normal,
and refused the one Hubert & Labahn print.

Enforced by
-----------

- ``tests/test_hubert_labahn.py::TestTheConventionItself::test_desr_no_longer_accepts_the_mirror``
- ``tests/test_hubert_labahn.py::TestTheConventionItself::test_the_two_forms_span_the_same_lattice``
