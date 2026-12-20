0003: The Hermite normal form was computed by a pure-Python lattice-reduction routine
=====================================================================================

:Status: Superseded by :doc:`0022-flint-computes-the-hermite-normal-form`
:Decided: Reconstructed

Context
-------

A reduction needs the Hermite normal form of integer matrices and the unimodular multiplier
that produces it: the scaling matrix is found from one, and the scale-invariants and
auxiliaries are read from the other.

Decision
--------

desr computed the Hermite normal form with ``lllhermite`` from a vendored module,
``desr/diophantine.py``: a pure-Python implementation of Havas, Majewski and Matthews'
method, which uses lattice basis reduction to keep the multiplier's entries small
(:cite:`Havas1998`).  The form was in releases 0.1 to 1.1.0.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

The routine brought its own convention for the normal form
(:doc:`0004-desr-reported-the-mirror-of-the-hermite-form`).  Being Python, it was slower
than a compiled one.  It could also return a triangularisation that was not the canonical
normal form: its sign normalisation could leave an entry above a pivot unreduced, and
nothing reduced it afterwards.

Enforced by
-----------

- ``tests/test_normal_forms_by_definition.py::TestColumnHermiteNormalFormByLLL::test_by_definition``
