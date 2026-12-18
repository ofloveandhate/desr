0013: The translator was called ODETranslation
==============================================

:Status: Superseded by :doc:`0021-a-name-says-what-the-thing-is`
:Decided: Reconstructed

Context
-------

The class that holds a scaling matrix and its Hermite multiplier, and produces the
reduced system, was introduced in 2016 together with its module,
``desr/ode_translation.py``.

Decision
--------

The class was called ``ODETranslation``, after its module.  The name was in releases 0.1
to 1.1.0.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

"Translation" names an act, and the object is not the act: it is the thing that
translates, and what the act produces is the reduced system, another ``ODESystem``.  The
class is
now ``ODETranslator``, under :doc:`0021-a-name-says-what-the-thing-is`, with no alias; the
module keeps its name, since translation is what it is about.

Enforced by
-----------

- ``tests/test_vocabulary.py::TestRenamedNamesAreGone::test_odetranslation_is_odetranslator``
