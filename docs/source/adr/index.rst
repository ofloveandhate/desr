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

Records of decisions from desr's first years, 2016 to 2018, are reconstructed from the code
and its history, and carry no date.  Records are numbered in the order the decisions were
made, the reconstructed ones first.

.. toctree::
   :maxdepth: 1
   :glob:

   0*
