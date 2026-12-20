0008: A chemical reaction network is read into a mass-action ODESystem, and reduced like any other system
=========================================================================================================

:Status: Accepted
:Decided: Reconstructed

Context
-------

Systems from chemical kinetics are often stated as reactions among complexes of species.
Under mass action the rates follow from the reactions, and writing them out by hand is
where mistakes enter.  Why desr reads reaction networks is not recorded.

Decision
--------

- ``ChemicalSpecies``, ``Complex`` (species with their stoichiometric coefficients),
  ``Reaction`` (a source complex to a product complex) and ``ChemicalReactionNetwork``
  describe a network.  ``ChemicalReactionNetwork.from_diagram`` reads one reaction to a
  line, ``x + y -> z``, with an empty side for the zero complex.  A two-way arrow,
  ``x + y <-> z``, is the two reactions, one each way.
- ``to_ode_system()`` writes the mass-action equations.  With :math:`y_j` the source
  complex of reaction :math:`j`, its rate is :math:`v_j = k_j x^{y_j}`; with :math:`N` the
  stoichiometric matrix, whose column :math:`j` is the product complex minus the source
  complex,

  .. math::

     \frac{dx}{dt} = N v.

  Each rate constant is a parameter, named ``k_i_j`` by the positions of the reaction's
  source and product complexes.
- The result is an ``ODESystem``.  Nothing after it knows that it came from a network.

Rejected
--------

No alternatives are recorded.  This record is reconstructed from the code and its history.

Consequences
------------

Every rate is a polynomial in the species and the rate constants, and the equation of a
species has one term for each reaction that changes its amount.  Two reactions between
the same two complexes share a rate constant, since the name is the pair.  A reversible
reaction is two reactions, so each direction has a rate constant of its own.

Enforced by
-----------

- ``tests/test_chemical_reaction_network.py::TestChemicalReactionNetwork::test_crn_harrington``
- ``tests/test_chemical_reaction_network.py::TestSpeciesNames::test_michaelis_menten_as_a_kineticist_writes_it``
- ``tests/test_chemical_reaction_network.py::TestSpeciesNames::test_a_catalyst_is_conserved_species_wise``
- ``tests/test_chemical_reaction_network.py::TestTheTwoWayArrow::test_it_is_the_two_reactions``
- ``tests/test_chemical_reaction_network.py::TestTheTwoWayArrow::test_each_direction_has_its_own_rate_constant``
- ``tests/test_example_networks.py::TestTheNetworksAreTheirReactions::test_the_hand_written_equations_are_the_mass_action_ones``
- ``tests/test_example_networks.py::TestTheExampleReactionNetworks::test_every_one_of_them_reduces``
