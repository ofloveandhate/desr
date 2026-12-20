0035: A reduced system is an ordinary ODESystem that carries the record of how it was made
==========================================================================================

:Status: Accepted
:Decided: 2026-10-30
:Amended by: :doc:`0063-kind-role-and-auxiliary-are-separate-columns-of-a-symbol-table`

Context
-------

Being reduced is a relation between two systems, not a property of one.  A reduced system's
equations do not say what its symbols stand for, which reduction made it, or which symbols
are auxiliaries, and nothing can work these out from the equations alone.  Asking the
translator afterwards answers for the reduction the translator would make now: its
multiplier and naming scheme can be changed after it has produced a system.  Prior to this
decision, the facts were worked out after the fact, and that gave wrong numbers with no
error.  Matching the layout of a reduced system by counting its symbols read a value from
the wrong column (the enzyme
chain's ``x`` came back as 4.5 where it was 0.9), and a normalised general reduction has as
many symbols as the parameter reduction of the same system, so a scheme guessed from the
count was wrong.

Decision
--------

A reduction returns an ``ODESystem`` like any other, and stores what it cannot re-derive:

- ``original_system``, a copy of the system reduced;
- ``named_symbols``, each reduced symbol as a monomial in the original symbols;
- ``symbol_kinds``, keyed as ``named_symbols`` is;
- ``normalisations``, the original symbols that the substitutions give as 1 in the units
  the reduction chose;
- ``auxiliary_names``, ``scheme`` and ``num_scaling_symmetries``;
- ``forward_monomials``, what every column of the multiplier stands for, whatever the
  reduction did with it.  Their exponent vectors are the multiplier :math:`V` itself, so
  the whole change of variables travels with the result, square and unimodular.

``named_symbols`` stays in the caller's symbols and does not apply the normalisation.  For
Michaelis–Menten it gives ``nu_1: c/e_0`` and ``normalisations`` gives ``e_0: 1``; writing
``nu_1 = c`` would hold only in the units the reduction chose.

The records are copies, so a later column operation on the translator leaves a reduced
system already made as it was.  Where a system is not a reduction, a record with nothing to
be relative to is ``None`` (``original_system``, ``named_symbols``, ``symbol_kinds``,
``forward_monomials``, ``scheme``), and one whose true answer is "none" is empty
(``normalisations``, ``auxiliary_names``).  ``None`` and empty are kept apart because a
reader that cannot tell "no record" from "an empty record" falls back to counting.

Rejected
--------

- A ``ReducedSystem`` subclass.  It gives the label without the content, and every builder
  and ``copy()`` would have to choose between two classes.
- Declaring a system reduced by hand, ``is_reduced=True`` on the constructors (v1.0.0 to
  v3.0.0).  Such a system carried none of the record.  ``is_reduced`` remains a property,
  true for a system a reduction made.
- Reading the facts from the translator when they are needed, for the reason above.

Consequences
------------

A reduced system can be passed on alone: ``NumericTranslator(reduced)`` needs nothing
else, and ``subs`` carries the records through a renaming.  Every field ``copy()`` forgets
would empty silently, so ``copy()`` is tested against the whole of the object's state.

Enforced by
-----------

- ``tests/test_vocabulary.py::TestStoredProvenance::test_an_original_system_has_no_provenance``
- ``tests/test_vocabulary.py::TestStoredProvenance::test_the_provenance_survives_a_copy``
- ``tests/test_vocabulary.py::TestStoredProvenance::test_the_general_scheme_records_itself_and_its_auxiliaries``
- ``tests/test_ode_translation.py::TestTheTranslatorRemembersItsSystem::test_a_reduction_carries_the_system_it_reduced``
- ``tests/test_substitution.py::TestReducedRecords``
- ``tests/test_numerics.py::TestTheNumericTranslatorNeedsOnlyTheReduction::test_the_matrices_come_from_the_record``
