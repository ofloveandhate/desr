from unittest import TestCase

import sympy

from desr.chemical_reaction_network import (ChemicalReactionNetwork, ChemicalSpecies,
                                            Complex, Reaction)
from desr.ode_system import ODESystem


class TestChemicalReactionNetwork(TestCase):
    ''' Test cases for the ChemicalReactionNetwork class '''

    def test_crn_harrington(self):
        ''' Example 2.8 from Harrington - Joining and decomposing '''
        species = list(map(ChemicalSpecies, sympy.var('x1 x2')))
        x1, x2 = species

        complex0 = Complex()
        complex1 = Complex({x1: 1})
        complex2 = Complex({x2: 1})
        complexes = (complex0, complex1, complex2)

        r01 = Reaction(complex0, complex1)
        r12 = Reaction(complex1, complex2)
        r21 = Reaction(complex2, complex1)
        r20 = Reaction(complex2, complex0)
        reactions = [r01, r12, r21, r20]

        reaction_network = ChemicalReactionNetwork(species, complexes, reactions)

        system = reaction_network.to_ode_system()

        answer = ODESystem.from_equations('dx1/dt = k_0_1 - k_1_2*x1 + k_2_1*x2\ndx2/dt = k_1_2*x1 - k_2_0*x2 - k_2_1*x2')

        self.assertEqual(system, answer)

    def test_crn_harrington2(self):
        ''' Example 1 from Harrington board notes - Joining and decomposing '''
        species = list(map(ChemicalSpecies, sympy.var('x1 x2')))
        x1, x2 = species

        complex0 = Complex({x1: 1, x2: 1})
        complex1 = Complex({x2: 2})
        complex2 = Complex({x1: 1})
        complex3 = Complex({x2: 1})
        complexes = (complex0, complex1, complex2, complex3)

        r1 = Reaction(complex0, complex1)
        r2 = Reaction(complex3, complex2)
        reactions = [r1, r2]

        reaction_network = ChemicalReactionNetwork(species, complexes, reactions)

        system = reaction_network.to_ode_system()

        answer = ODESystem.from_equations('dx1/dt = -k_0_1*x1*x2 + k_3_2*x2\ndx2/dt = k_0_1*x1*x2 - k_3_2*x2')

        self.assertEqual(system, answer)


class TestSpeciesNames(TestCase):
    '''
    A species name is a name, not a sympy builtin.

    `from_diagram` called `sympy.sympify` rather than the library's own
    `sympify_expression`, so `E + S -> E + P` -- the first diagram an enzyme kineticist is
    likely to write -- died with "unsupported operand type(s) for +: 'Exp1' and
    'SingletonRegistry'".
    '''

    def species_of(self, diagram):
        network = ChemicalReactionNetwork.from_diagram(diagram)
        return tuple(str(s) for s in network.chemical_species)

    def test_the_canonical_catalysed_reaction_parses(self):
        self.assertEqual(('E', 'S', 'P'), self.species_of('E + S -> E + P'))

    def test_michaelis_menten_as_a_kineticist_writes_it(self):
        species = self.species_of('E + S -> C \n C -> E + S \n C -> E + P')
        self.assertEqual(('E', 'S', 'C', 'P'), species)

    def test_the_other_single_letter_singletons(self):
        self.assertEqual(('I', 'N', 'O'), self.species_of('I + N -> O'))
        self.assertEqual(('Q', 'C'), self.species_of('Q -> C'))

    def test_greek_letter_names(self):
        self.assertEqual(('beta', 'gamma'), self.species_of('beta -> gamma'))

    def test_a_catalyst_is_conserved_species_wise(self):
        '''
        E appears on both sides, so the network itself gives it dE/dt = 0.  That is a
        conserved dependent variable, not a parameter: it has an equation, and the equation
        says zero.
        '''
        system = ChemicalReactionNetwork.from_diagram('E + S -> E + P').to_ode_system()
        E = sympy.Symbol('E')
        self.assertIn(E, system.dependents)
        self.assertNotIn(E, system.parameters)
        self.assertEqual(0, system.derivative_dict[E])


class TestTheTwoWayArrow(TestCase):
    '''
    A reversible reaction is two reactions, one each way, each with its own rate constant
    under mass action.  `A <-> B` is read as those two, the same as writing two lines.
    '''

    def test_it_is_the_two_reactions(self):
        one_line = ChemicalReactionNetwork.from_diagram('E + S <-> C\nC -> E + P')
        two_lines = ChemicalReactionNetwork.from_diagram('E + S -> C\nC -> E + S\nC -> E + P')
        self.assertEqual(repr(two_lines), repr(one_line))
        self.assertEqual(two_lines.to_ode_system(), one_line.to_ode_system())

    def test_each_direction_has_its_own_rate_constant(self):
        system = ChemicalReactionNetwork.from_diagram('A <-> B').to_ode_system()
        k_ab, k_ba = sympy.symbols('k_0_1 k_1_0')
        A, B = sympy.symbols('A B')
        self.assertEqual(set(system.parameters), {k_ab, k_ba})
        self.assertEqual(0, sympy.expand(system.derivative_dict[A] - (k_ba * B - k_ab * A)))

    def test_a_line_without_one_arrow_is_refused_and_says_how_to_write_it(self):
        for line in ('A <- B', 'A -> B -> C', 'A <-> B -> C', 'A B'):
            with self.subTest(line=line):
                with self.assertRaisesRegex(ValueError, 'one arrow, -> or <->'):
                    ChemicalReactionNetwork.from_diagram(line)


class TestBuildingASystemLeavesNoNamesBehind(TestCase):
    '''
    A symbol is made with the library's own `to_symbol`.  It used to be made with
    `sympy.var`, which also writes the name into the calling module's globals.
    '''

    def test_the_species_and_rate_constants_are_not_written_into_the_module(self):
        import desr.chemical_reaction_network as module
        before = set(vars(module))
        system = ChemicalReactionNetwork.from_diagram(
            'qqa + qqb -> qqc\nqqc -> qqa').to_ode_system()
        self.assertIn('qqa', {str(symbol) for symbol in system.symbols})
        self.assertEqual(before, set(vars(module)))

    def test_a_system_built_with_the_default_clock_leaves_none_either(self):
        import desr.ode_system as module
        before = set(vars(module))
        ODESystem.from_equations(['dqqx/dt = -qqk*qqx'])
        self.assertEqual(before, set(vars(module)))
