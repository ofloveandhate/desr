Design decisions
================

Each record here explains one decision in desr's design, or one group of connected
decisions: what was decided, and the mathematical or computational reasons for it.  The
rest of the documentation describes desr as it is; these records say why it is that way,
and what was considered and turned down.

A record gives its status and the date the decision was made, then five sections:

Context
   The problem, and what forced a choice.  How things stood before the decision is marked
   as such, "prior to this decision", so that it is not read as how they stand now.

Decision
   What was chosen, stated so that it can be checked against the code.

Rejected
   Each alternative, and why it was turned down.

Consequences
   What follows from the decision, including what it makes harder.

Enforced by
   The tests that fail if the decision is undone.

Where an explanation page covers the topic, a sixth section, See also, points to it.

A record's status is Accepted, Withdrawn, or Superseded by the record that replaced it,
and the replacing record names the one it supersedes.  A superseded record is kept, so that
a name or an interface met in a released version of desr can be traced to what replaced it
and why.

An accepted record is not rewritten.  A later decision that changes part of it without
undoing it is a new record, which names the one it amends.  The amended record stays
Accepted and names the record that amends it.  Only typos, links and references to
renamed tests are corrected in place.

Records of decisions from desr's first years, 2016 to 2018, are reconstructed from the code
and its history, and carry no date.  Records are numbered in the order the decisions were
made, the reconstructed ones first.

The records are in two lists by status: those accepted, which describe desr as it is, and
those superseded or withdrawn, which describe what it was.

Accepted
--------

.. toctree::
   :maxdepth: 1

   0001-the-reduction-is-hubert-and-labahns
   0002-translation-is-exact
   0005-the-normal-hermite-multiplier-is-the-default
   0007-initial-conditions-and-constraints-enter-the-exponent-matrix
   0008-a-reaction-network-is-read-into-a-mass-action-system
   0012-the-system-holds-its-scaling-and-the-translator-the-choices
   0015-every-reduction-can-be-undone
   0016-scale-invariants-are-chosen-by-column-operations
   0017-the-dependent-variable-scheme-deletes-the-clocks-row-and-column
   0021-a-name-says-what-the-thing-is
   0022-flint-computes-the-hermite-normal-form
   0023-original-values-are-recovered-only-from-enough-known-values
   0024-chosen-scale-invariants-must-be-part-of-an-integer-basis
   0025-a-parameter-is-a-symbol-with-no-equation
   0026-every-name-read-from-text-is-a-symbol
   0027-import-desr-gives-the-whole-workflow
   0028-the-tex-reader-refuses-what-it-cannot-read-surely
   0030-the-naming-scheme-is-a-dict
   0031-parameters-then-the-independent-variable-then-the-dependents
   0032-desr-reports-hubert-and-labahns-hermite-normal-form
   0033-parameters-and-variables-are-symbols
   0034-a-reduced-symbols-kind-is-read-from-its-monomial
   0035-a-reduced-system-carries-the-record-of-how-it-was-made
   0036-the-multiplier-decides-the-scheme
   0037-a-column-is-named-by-its-monomial-or-its-index
   0038-a-number-stated-for-a-symbol-is-its-value
   0039-what-must-not-be-zero-is-read-off-the-multiplier
   0040-the-symbol-graph-is-the-multiplier-as-a-graph
   0041-a-translator-is-built-from-the-system-it-translates
   0042-normalisation-is-a-choice-of-units
   0043-numeric-translator-is-built-from-a-reduced-system
   0044-every-symbol-has-a-dimension
   0045-each-fact-in-a-figure-has-a-channel-of-its-own
   0046-a-name-follows-a-quantity
   0047-figures-compute-nothing
   0048-the-scaling-matrix-has-full-row-rank
   0049-changes-to-the-scale-invariants-are-made-on-the-translator
   0050-translator-and-reduce-scaling-symmetries-are-shorthands
   0051-the-original-time-is-recovered-from-its-monomial
   0052-initial-conditions-follow-one-rule-under-every-scheme
   0053-the-constructor-takes-forms-that-pair-each-rate-with-its-symbol
   0054-every-report-answers-for-the-reduction-translate-performs
   0055-four-kinds-of-statement
   0056-subs-is-one-simultaneous-map
   0057-a-change-of-scale-invariants-is-carried-out-even-when-it-moves-the-clock
   0058-a-system-is-first-order-and-explicit
   0059-one-set-of-default-names-under-every-scheme
   0060-names-are-kept-as-written
   0061-a-same-dimension-requirement-is-one-relation
   0062-two-systems-are-equal-when-they-state-the-same-thing
   0063-kind-role-and-auxiliary-are-separate-columns-of-a-symbol-table

Superseded or withdrawn
-----------------------

.. toctree::
   :maxdepth: 1

   0003-the-hermite-form-was-computed-by-a-pure-python-routine
   0004-desr-reported-the-mirror-of-the-hermite-form
   0006-the-constructor-took-parallel-lists
   0010-parameters-were-constant-variables
   0011-the-exponent-matrix-was-called-power-matrix
   0013-the-translator-was-called-odetranslation
   0014-the-translator-held-only-the-matrices-and-took-the-system
   0018-the-general-scheme-normalised-nothing-and-kept-the-clock
   0019-default-names-depended-on-the-scheme
   0020-the-naming-scheme-was-a-positional-tuple
   0029-definitions-were-substituted-away-when-tex-was-read
