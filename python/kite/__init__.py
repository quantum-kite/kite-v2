"""
        ##############################################################################
        #                        KITE | Release  1.1                                 #
        #                                                                            #
        #                        Kite home: quantum-kite.com                         #
        #                                                                            #
        #  Developed by: Simao M. Joao, Joao V. Lopes, Tatiana G. Rappoport,         #
        #  Misa Andelkovic, Lucian Covaci, Aires Ferreira, 2018-2022                 #
        #                                                                            #
        ##############################################################################
"""

import numpy as np
import h5py as hp
import numbers
import warnings

from scipy.sparse import coo_matrix
from scipy.spatial import cKDTree

# Spectral bounds for the Chebyshev rescaling. Documented as public API in
# docs/api/kite.md but never imported here, so kite.estimate_bounds raised
# AttributeError. The implementation no longer needs pybinding: it scans the
# Bloch Hamiltonian the lattice already defines.
from .bounds import estimate_bounds, clean_band_extrema, gershgorin_bound

# The C++ accumulation for the block-stepping calculations advances in blocks of
# MEMORY and the inner loop always runs the full block, so a moment count that is
# not a multiple of it writes past the end of gamma. MEMORY is defined in
# Src/Generic.hpp and is #ifndef-guarded, so a build can override it with
# -DMEMORY=N; this copy cannot see that flag, which is why
# tests/compile_time_constants_regression.py asserts the two stay in step.
KITE_MEMORY = 16


def _require_moment_count(calculation, requested, stride):
    """Reject a moment count the C++ accumulation cannot step through.

    Two constraints, set by how the loop advances. Pair-stepping calculations
    go `n += 2` and need an even count; block-stepping ones go `n += MEMORY`
    and need a multiple of it, because the inner loop always runs the whole
    block and would otherwise write past the end of the matrix.

    Raised here, in the user's terms, rather than left to KITEx: this layer
    knows which calculation was asked for and can name the nearest counts that
    work. KITEx checks again on the way in, because a hand-written HDF5 never
    passes through here.
    """
    for num_moments in (requested if isinstance(requested, (list, tuple)) else [requested]):
        if isinstance(num_moments, bool) or not isinstance(num_moments, (int, np.integer)):
            raise SystemExit(
                f"{calculation}: num_moments must be a positive whole number, got "
                f"{num_moments!r}.")
        if num_moments <= 0:
            raise SystemExit(
                f"{calculation}: num_moments must be a positive whole number, got "
                f"{num_moments}.")
        if stride == 2:
            if num_moments % 2:
                raise SystemExit(
                    f"{calculation}: num_moments must be EVEN, got {num_moments}. "
                    f"The nearest values that work are {num_moments - 1} and "
                    f"{num_moments + 1}.")
        elif num_moments % KITE_MEMORY:
            low = (num_moments // KITE_MEMORY) * KITE_MEMORY
            raise SystemExit(
                f"{calculation}: num_moments must be a multiple of {KITE_MEMORY}, "
                f"got {num_moments}. The nearest values that work are {low} and "
                f"{low + KITE_MEMORY}.")


# Class that introduces Structural Disorder into the initially built lattice.
# The exported dataset StructuralDisorder has the following groups:
# - Concentration: concentration of disorder,
# - Position: If instead of concentration one want's to select an exact position of disorder,
# - NumBondDisorder: number of bond changes,
# - NumOnsiteDisorder: number of onsite energy,
# The disorder is represented through nodes, where each node represents and maps a single orbital.
# - NumNodes: total number of orbitals included in the disorded,
# - NodePosition: orbital associated with the node,
# - NodeFrom, and NodeTo: bond from and to with 2 columns and NumBondDisorder rows, where the second column is complex
# conjugated hopping,
# - Hopping: values of the new hopping, with 2 columns and NumBondDisorder rows where the hoppings in different
# columns are conjugated values,
# - NodeOnsite: array of nodes that have onsite disorder,
# - U0: value of the onsite disorder.
class StructuralDisorder:
    def __init__(self, lattice, concentration=0, position=None):

        if (concentration != 0 and not(position is None)) or (position is None and concentration == 0):
            SystemExit('Either select concentration which results in random distribution or '
                       'the exact position of the defect!')

        self._lattice = lattice

        vectors = np.asarray(self._lattice.vectors)
        self._space_size = vectors.shape[0]

        if position is None:
            position = np.zeros(self._space_size)
            self._exact_position = False
        else:
            self._exact_position = True

        self._concentration = concentration
        self._position = np.asmatrix(position)

        self._num_bond_disorder_per_type = 0
        self._num_onsite_disorder_per_type = 0

        self._orbital_from = []
        self._orbital_to = []
        self._orbital_onsite = []

        self._idx_node = 0
        self._disorder_hopping = []
        self._disorder_onsite = []

        self._nodes_from = []
        self._nodes_to = []
        self._nodes_onsite = []

        # only used for scaling
        self._sub_from = []
        self._sub_to = []
        self._sub_onsite = []
        self._rel_idx_onsite = []
        self._rel_idx_to = []
        self._rel_idx_from = []
        self._onsite = []
        self._hopping = []

        self._orbital_vacancy = []
        self._orbital_vacancy_cell = []
        self._vacancy_sub = []

        self._num_nodes = 0
        self._nodes_map = dict()
        self._node_orbital = []
        num_orbitals = np.zeros(lattice.nsub, dtype=np.uint64)
        for name, sub in lattice.sublattices.items():
            # num of orbitals at each sublattice is equal to size of onsite energy
            num_energies = np.asarray(sub.energy).shape[0]
            num_orbitals[sub.alias_id] = num_energies
        self._num_orbitals_total = np.sum(np.asarray(num_orbitals))
        self._num_orbitals = np.asarray(num_orbitals)
        self._num_orbitals_before = np.cumsum(np.asarray(num_orbitals)) - num_orbitals
        self._lattice = lattice

        vectors = np.asarray(self._lattice.vectors)
        self._space_size = vectors.shape[0]

    def add_vacancy(self, *disorder):
        num_vacancy_disorder = 0
        for dis in disorder:
            if len(disorder) == 1:
                relative_index = [0, 0]
                dis = [relative_index, dis]

            # check if it's just concentration or sublatt
            num_vacancy_disorder += 1
            self.add_local_vacancy_disorder(*dis)

            if len(disorder) > 2:
                raise SystemExit('Vacancy disorder should be added in a form:'
                                 '\n sublattice name,'
                                 '\n or in a form of:'
                                 '\n ([rel. unit cell], sublattice_name)')

    def add_structural_disorder(self, *disorder):
        self._nodes_map = dict()

        num_bond_disorder_per_type = 0
        num_onsite_disorder_per_type = 0
        for dis in disorder:
            if len(dis) == 5:
                num_bond_disorder_per_type += 1
                self.add_local_bond_disorder(*dis)
            else:
                if len(dis) == 3:
                    num_onsite_disorder_per_type += 1
                    self.add_local_onsite_disorder(*dis)
                else:
                    raise SystemExit('Disorder should be added in a form of bond disorder:'
                                     '\n([rel. unit cell from], sublattice_from, [rel. unit cell to], sublattice_to, '
                                     'value),'
                                     '\n or in a form of disorder onsite energy:'
                                     '\n ([rel. unit cell], sublattice_name, '
                                     'onsite energy)')

        self._num_bond_disorder_per_type = num_bond_disorder_per_type
        self._num_onsite_disorder_per_type = num_onsite_disorder_per_type
        sorted_node_orb = sorted(self._nodes_map, key=lambda x: self._nodes_map[x])
        sorted_nodes = [self._nodes_map[x] for x in sorted_node_orb]

        sorted_dict = dict(zip(sorted_node_orb, sorted_nodes))
        self._nodes_map = sorted_dict
        self._node_orbital = sorted_node_orb

    def map_the_orbital(self, orb, nodes_map):
        idx_node = len(nodes_map)
        if not (orb in nodes_map):
            nodes_map[orb] = idx_node
            idx_node += 1
        self._nodes_map = nodes_map

        return idx_node

    def add_local_vacancy_disorder(self, relative_index, sub):
        orbital_vacancy = []
        orbital_vacancy_cell = []
        names, sublattices = zip(*self._lattice.sublattices.items())

        if sub not in names:
            raise SystemExit('Desired initial sublattice doesn\'t exist in the chosen lattice! ')

        indx = names.index(sub)
        lattice_sub = sublattices[indx]

        sub_id = lattice_sub.alias_id

        it = np.nditer(lattice_sub.energy, flags=['multi_index'])

        while not it.finished:
            orbit = int(self._num_orbitals_before[sub_id] + it.multi_index[0])
            if orbit not in orbital_vacancy:
                orbital_vacancy.append(orbit)
            it.iternext()

        self._orbital_vacancy.extend(orbital_vacancy)
        self._vacancy_sub.extend(sub)

    def add_local_bond_disorder(self, relative_index_from, from_sub, relative_index_to, to_sub, hoppings):

        # save the info used for manual scaling
        self._sub_from.append(from_sub)
        self._sub_to.append(to_sub)
        self._rel_idx_to.append(relative_index_to)
        self._rel_idx_from.append(relative_index_from)
        self._hopping.append(np.atleast_1d(hoppings))

        orbital_from = []
        orbital_to = []
        orbital_hop = []

        if not (np.all(np.abs(np.asarray(relative_index_from)) < 2) and
                np.all(np.abs(np.asarray(relative_index_to)) < 2)):
            raise SystemExit('When using structural disorder, only the distance between nearest unit cells are '
                             'supported, make the bond in the bond disorder shorter! ')

        names, sublattices = zip(*self._lattice.sublattices.items())

        if from_sub not in names:
            raise SystemExit('Desired initial sublattice doesnt exist in the chosen lattice!')
        if to_sub not in names:
            raise SystemExit('Desired final sublattice doesnt exist in the chosen lattice!')

        indx_from = names.index(from_sub)
        lattice_sub_from = sublattices[indx_from]

        indx_to = names.index(to_sub)
        lattice_sub_to = sublattices[indx_to]

        from_sub_id = lattice_sub_from.alias_id
        to_sub_id = lattice_sub_to.alias_id

        nodes_map = self._nodes_map

        nodes_from = []
        nodes_to = []

        h = np.nditer(hoppings, flags=['multi_index'])
        while not h.finished:
            relative_move_from = np.dot(np.asarray(relative_index_from) + 1,
                                        3 ** np.linspace(0, self._space_size - 1, self._space_size, dtype=np.int32))
            relative_move_to = np.dot(np.asarray(relative_index_to) + 1,
                                      3 ** np.linspace(0, self._space_size - 1, self._space_size, dtype=np.int32))

            if isinstance(hoppings, np.ndarray):
                orb_from = int(relative_move_from +
                               (self._num_orbitals_before[from_sub_id] + h.multi_index[0]) * 3 ** self._space_size)
                orb_to = int(relative_move_to +
                             (self._num_orbitals_before[to_sub_id] + h.multi_index[1]) * 3 ** self._space_size)

                self.map_the_orbital(orb_from, nodes_map)
                self.map_the_orbital(orb_to, nodes_map)

                orbital_from.append(orb_from)
                orbital_to.append(orb_to)

                nodes_from.append(nodes_map[orb_from])
                nodes_to.append(nodes_map[orb_to])

                # conjugate
                orbital_from.append(orb_to)
                orbital_to.append(orb_from)

                nodes_from.append(nodes_map[orb_to])
                nodes_to.append(nodes_map[orb_from])

                orbital_hop.append(h[0])
                orbital_hop.append(np.conj(np.transpose(h[0])))

            else:
                orb_from = int(relative_move_from + self._num_orbitals_before[from_sub_id] * 3 ** self._space_size)
                orb_to = int(relative_move_to + self._num_orbitals_before[to_sub_id] * 3 ** self._space_size)

                self.map_the_orbital(orb_from, nodes_map)
                self.map_the_orbital(orb_to, nodes_map)

                orbital_from.append(orb_from)
                orbital_to.append(orb_to)

                nodes_from.append(nodes_map[orb_from])
                nodes_to.append(nodes_map[orb_to])

                # conjugate
                orbital_from.append(orb_to)
                orbital_to.append(orb_from)

                nodes_from.append(nodes_map[orb_to])
                nodes_to.append(nodes_map[orb_from])

                orbital_hop.append(h[0])
                orbital_hop.append((h[0].conjugate()))

            h.iternext()

        self._orbital_from.append(orbital_from)
        self._orbital_to.append(orbital_to)

        self._disorder_hopping.append(orbital_hop)

        self._nodes_from.append(nodes_from)
        self._nodes_to.append(nodes_to)

        if len(nodes_map) > self._num_nodes:
            self._num_nodes = len(nodes_map)

    def add_local_onsite_disorder(self, relative_index, sub, value):

        # save the info used for manual scaling
        self._sub_onsite.append(sub)
        self._rel_idx_onsite.append(relative_index)
        self._onsite.append(np.atleast_1d(value))

        orbital_onsite = []
        orbital_onsite_en = []

        nodes_map = self._nodes_map

        names, sublattices = zip(*self._lattice.sublattices.items())

        if sub not in names:
            raise SystemExit('Desired initial sublattice doesnt exist in the chosen lattice! ')

        indx_sub = names.index(sub)
        lattice_sub = sublattices[indx_sub]

        sub_id = lattice_sub.alias_id

        nodes_onsite = []

        h = np.nditer(value, flags=['multi_index'])
        while not h.finished:
            relative_move = np.dot(np.asarray(relative_index) + 1,
                                   3 ** np.linspace(0, self._space_size - 1, self._space_size, dtype=np.int32))

            if isinstance(value, np.ndarray):
                orb = int(relative_move + (self._num_orbitals_before[sub_id] + h.multi_index[0]) * 3 ** self._space_size)

                self.map_the_orbital(orb, nodes_map)

                orbital_onsite_en.append(h[0])

                nodes_onsite.append(nodes_map[orb])
                orbital_onsite.append(orb)
            else:
                orb = int(relative_move + self._num_orbitals_before[sub_id] * 3 ** self._space_size)

                self.map_the_orbital(orb, nodes_map)

                orbital_onsite_en.append(h[0])
                nodes_onsite.append(nodes_map[orb])
                orbital_onsite.append(orb)
            h.iternext()

        self._orbital_onsite.append(orbital_onsite)

        self._disorder_onsite.append(orbital_onsite_en)

        self._nodes_onsite.append(nodes_onsite)

        if len(nodes_map) > self._num_nodes:
            self._num_nodes = len(nodes_map)


# Class that introduces Disorder into the initially built lattice.
# The informations about the disorder are the type, mean value, and standard deviation. The function that you could use
# in the bulding of the lattice is add_disorder. The class method takes care of the shape of the disorder chosen (it
# needs to be same as the number of orbitals at a given atom), and takes care of the conversion to the c++ orbital-only
# format.
class Disorder:
    def __init__(self, lattice):
        # type of the disorder, can be 'Gaussian', 'Uniform' and 'Deterministic'.
        self._type = []
        # type_id of the disorder, can be 'Gaussian': 1, 'Uniform': 2 and 'Deterministic': 3.
        self._type_id = []
        # mean value of the disorder.
        self._mean = []
        # standard deviation of the disorder.
        self._stdv = []
        # orbital that has the chosen disorder.
        self._orbital = []
        # sublattice that has the chosen disorder.
        self._sub_name = []

        num_orbitals = np.zeros(lattice.nsub, dtype=np.uint64)
        for name, sub in lattice.sublattices.items():
            # num of orbitals at each sublattice is equal to size of onsite energy
            num_energies = np.asarray(sub.energy).shape[0]
            num_orbitals[sub.alias_id] = num_energies
        self._num_orbitals_total = np.sum(np.asarray(num_orbitals))
        self._num_orbitals = np.asarray(num_orbitals)
        self._num_orbitals_before = np.cumsum(np.asarray(num_orbitals)) - num_orbitals
        self._lattice = lattice

    # class method that introduces the disorder to the lattice
    def add_disorder(self, sublattice, dis_type, mean_value, standard_deviation=0.):
        # make lists
        if not (isinstance(sublattice, list)):
            sublattice = [sublattice]
        if not (isinstance(dis_type, list)):
            dis_type = [dis_type]
            mean_value = [mean_value]
            standard_deviation = [standard_deviation]

        self.add_local_disorder(sublattice, dis_type, mean_value, standard_deviation)

    def add_local_disorder(self, sublattice_name, dis_type, mean_value, standard_deviation):

        vectors = np.asarray(self._lattice.vectors)
        space_size = vectors.shape[0]

        names, sublattices = zip(*self._lattice.sublattices.items())
        chosen_orbitals_single = -1 * np.ones((self._num_orbitals_total, len(dis_type)))  # automatically set to -1

        orbital_dis_mean = []
        orbital_dis_stdv = []
        orbital_dis_type_id = []

        for idx_sub, sub_name in enumerate(sublattice_name):
            if sub_name not in names:
                raise SystemExit('Desired sublattice doesnt exist in the chosen lattice! ')
            indx = names.index(sub_name)
            lattice_sub = sublattices[indx]
            size_orb = self._num_orbitals[lattice_sub.alias_id]

            hopping = {'relative_index': np.zeros(space_size, dtype=np.int32), 'from_id': lattice_sub.alias_id,
                       'to_id': lattice_sub.alias_id, 'mean_value': lattice_sub.energy}

            # number of orbitals before i-th sublattice, where is is the array index
            orbitals_before = self._num_orbitals_before

            orbital_from = []
            orbital_dis_mean = []
            orbital_dis_stdv = []
            orbital_dis_type_id = []

            dis_number = {'Gaussian': 1, 'Uniform': 2, 'Deterministic': 3, 'gaussian': 1, 'uniform': 2,
                          'deterministic': 3}
            for index, it in enumerate(mean_value):
                if len(mean_value) > 1:
                    chosen_orbitals_single[idx_sub, index] = orbitals_before[hopping['from_id']] + index
                else:
                    chosen_orbitals_single[idx_sub, index] = hopping['from_id']
                orbital_dis_mean.append(it)
                orbital_dis_stdv.append(standard_deviation[index])
                if dis_type[index] in dis_number:
                    orbital_dis_type_id.append(dis_number[dis_type[index]])
                    if dis_type[index] == 'Deterministic' or dis_type[index] == 'deterministic':
                        if standard_deviation[index] != 0:
                            raise SystemExit(
                                'Standard deviation of deterministic disorder must be 0.')
                else:
                    raise SystemExit(
                        'Disorder not present! Try between Gaussian, Deterministic, and Uniform case insensitive ')

            if not (all(np.asarray(i).shape == size_orb for i in [dis_type, mean_value, standard_deviation])):
                print('Shape of disorder', len(dis_type), len(mean_value), len(standard_deviation),
                      'is different than the number of orbitals at sublattice ', sublattice_name, 'which is', size_orb,
                      '\n')
                raise SystemExit('All parameters should have the same length! ')

        self._type_id.extend(orbital_dis_type_id)
        self._mean.extend(orbital_dis_mean)
        self._stdv.extend(orbital_dis_stdv)

        if len(self._orbital) == 0:
            self._orbital = chosen_orbitals_single
        else:
            self._orbital = np.column_stack((self._orbital, chosen_orbitals_single))


class Modification:
    def __init__(self, **kwargs):
        self._magnetic_field = kwargs.get('magnetic_field', None)
        self._flux = kwargs.get('flux', None)

    @property
    def magnetic_field(self):  # magnetic_field:
        """Returns true if magnetic field is on, else False."""
        return self._magnetic_field

    @property
    def flux(self):  # flux:
        """Returns the number of multiples of flux quantum."""
        return self._flux


def _count_velocity_operators(operator_strings):
    """Count velocity commutators in a custom.Vertex's dot-separated operator
    strings, e.g. "rx.vy" -> 1, "vx.vy.rx" -> 2, "vxy" -> 2, "l0" -> 0.

    A "v" token carries one direction index per commutator: "vx" is [H, x] and
    "vxy" is [[H, x], y], which Src/Simulation/Custom/SimulationRankOne.cpp
    (act_with_stream) builds by pushing every character after the "v" into
    velocity_components. What is counted here is therefore the number of
    direction indices, not the number of tokens -- the same thing
    Src/Tools/Gamma2D.cpp counts as indices.at(i).size().

    KITE's raw velocity building block is [H, r] (no factor of i, see custom_one's
    docstring) -- every "v" token contributes one missing factor of i relative to the
    textbook Hermitian velocity operator. The PARITY of the total count across a
    vertex determines whether the physically meaningful trace Tr[T_n(H)*A] is real
    (even count) or purely imaginary (odd count); this is exactly the same quantity
    Tools/Gamma2D.cpp computes (as `num_velocities`) for the built-in
    conductivity_dc/conductivity_optical family, just auto-detected here from the
    vertex definition instead of the caller passing an explicit direction list.

    Requires every term of the vertex to have the SAME count -- a vertex mixing terms
    with different velocity-operator counts would not have a single well-defined
    parity/Hermiticity character, and is rejected rather than silently guessed at.
    """
    counts = []
    for opstring in operator_strings:
        tokens = opstring.split('.') if opstring else []
        counts.append(sum(len(tok) - 1 for tok in tokens if tok.lower().startswith('v')))
    if len(set(counts)) > 1:
        raise ValueError(
            "custom.Vertex mixes terms with different numbers of velocity ('v') "
            f"operators ({sorted(set(counts))}) -- the vertex must have a single, "
            "well-defined Hermiticity parity across all of its terms."
        )
    return counts[0] if counts else 0


_DIRECTIONS = {'x': 0, 'y': 1, 'z': 2}


def _lambda_vertex_from(operators, coefs, beta):
    """Build the diamagnetic vertex Lambda = dA/dk_beta from the measured vertex A.

    The (Lambda + Gamma)/omega structure of the optical conductivity is not a
    generic two-operator response. It exists because the perturbation is a vector
    potential and the measured operator itself depends on it through the Peierls
    substitution, which fixes Lambda uniquely once A and beta are given -- it is
    not a second operator the caller gets to choose. Handing the choice to the
    caller is what this helper exists to prevent: a Lambda that is not dA/dk_beta
    does not give a small error, it gives a spurious i*(dLambda)/omega pole, and
    omega is smallest exactly where an in-gap plateau is read.

    In KITE's token grammar the derivative is a product rule on the velocity
    tokens: a "v" token carries one direction index per commutator, so "vx" is
    [H, x] and differentiating it with respect to k_beta gives "vx"+beta, the
    double commutator [[H, x], beta]. A term carrying no velocity token does not
    depend on the gauge field and differentiates to zero, so it is dropped: for
    A = l0 (an Edelstein-type spin density) Lambda vanishes entirely, the 1/omega
    stays, and the diamagnetic term is simply absent.

    Terms with more than one velocity token need the full multi-term product rule
    and are refused rather than guessed at.

    Returns (operators, coefs) for the Lambda vertex, or (None, None) when every
    term differentiates to zero.
    """
    lam_ops, lam_coefs = [], []
    for coef, opstring in zip(coefs, operators):
        tokens = opstring.split('.') if opstring else []
        v_positions = [i for i, tok in enumerate(tokens) if tok.lower().startswith('v')]
        if len(v_positions) > 1:
            raise ValueError(
                f"the term {opstring!r} carries {len(v_positions)} velocity tokens. "
                "Building Lambda for such a term needs the multi-term product rule, "
                "which is not implemented; it is refused rather than guessed at. "
                "Use a measured operator whose terms carry at most one velocity token."
            )
        if not v_positions:
            continue  # no gauge-field dependence: this term contributes nothing
        i = v_positions[0]
        tokens = list(tokens)
        tokens[i] = tokens[i] + beta
        lam_ops.append('.'.join(tokens))
        lam_coefs.append(coef)

    if not lam_ops:
        return None, None
    return lam_ops, lam_coefs


class Calculation:

    @property
    def get_dos(self):
        """Returns the requested DOS functions."""
        return self._dos

    @property
    def get_ldos(self):
        """Returns the requested LDOS functions."""
        return self._ldos

    @property
    def get_ldos_map(self):
        """Returns the requested LDOS functions."""
        return self._ldos_map

    @property
    def get_spectral_map(self):
        """Returns the requested LDOS functions."""
        return self._spectral_map

    @property
    def get_arpes(self):
        """Returns the requested ARPES functions."""
        return self._arpes

    @property
    def get_gaussian_wave_packet(self):
        """Returns the requested wave packet time evolution function, with a gaussian wavepacket mutiplied with different
        plane waves."""
        return self._gaussian_wave_packet

    @property
    def get_localized_wave_packet(self):
        """Returns the requested wave packet time evolution function, with a localized or 
        gaussian wavepacket with spectrum filtering
        ."""
        return self._localized_wave_packet

    @property
    def get_conductivity_dc(self):
        """Returns the requested DC conductivity functions."""
        return self._conductivity_dc

    @property
    def get_conductivity_optical(self):
        """Returns the requested optical conductivity functions."""
        return self._conductivity_optical

    @property
    def get_conductivity_optical_nonlinear(self):
        """Returns the requested nonlinear optical conductivity functions."""
        return self._conductivity_optical_nonlinear

    @property
    def get_singleshot_conductivity_dc(self):
        """Returns the requested singleshot DC conductivity functions."""
        return self._singleshot_conductivity_dc

    @property
    def get_custom_one(self):
        """Returns the trace with custom operators."""
        return self._custom_one

    @property
    def get_custom_one_local(self):
        """Returns the requested local-custom functions."""
        return self._custom_one_local

    @property
    def get_custom_two(self):
        """Returns the trace with custom operators."""
        return self._custom_two

    @property
    def get_custom_optical(self):
        """Returns the requested custom-operator optical conductivity functions."""
        return self._custom_optical

    @property
    def get_custom_two_local(self):
        """Returns the local contributions to the trace with custom operators."""
        return self._custom_two_local

    @property
    def get_custom_ss_two(self):
        """Returns the trace with custom operators."""
        return self._custom_ss_two

    def __init__(self, configuration=None):

        if configuration is not None and not isinstance(configuration, Configuration):
            raise TypeError("You're forwarding a wrong type!")

        self._scaling_factor = configuration.energy_scale
        self._energy_shift = configuration.energy_shift
        self._dos                            = []
        self._ldos                           = []
        self._ldos_map                       = []
        self._spectral_map                   = []
        self._arpes                          = []
        self._conductivity_dc                = []
        self._conductivity_optical           = []
        self._conductivity_optical_nonlinear = []
        self._gaussian_wave_packet           = []
        self._localized_wave_packet          = []
        self._singleshot_conductivity_dc     = []
        self._orbital_index_collection       = {}
        self._custom_operator_collection     = {}
        self._custom_one                     = []
        self._custom_one_local               = []
        self._custom_two                     = []
        self._custom_two_local               = []
        self._custom_ss_two                  = []
        self._custom_optical                 = []

        self._avail_dir_full = {'xx': 0, 'yy': 1, 'zz': 2, 'xy': 3, 'xz': 4, 'yx': 5, 'yz': 6, 'zx': 7, 'zy': 8}
        self._avail_dir_nonl = {'xxx': 0, 'xxy': 1, 'xxz': 2, 'xyx': 3, 'xyy': 4, 'xyz': 5, 'xzx': 6, 'xzy': 7,
                                'xzz': 8, 'yxx': 9, 'yxy': 10, 'yxz': 11, 'yyx': 12, 'yyy': 13, 'yyz': 14, 'yzx': 15,
                                'yzy': 16, 'yzz': 17, 'zxx': 18, 'zxy': 19, 'zxz': 20, 'zyx': 21, 'zyy': 22, 'zyz': 23,
                                'zzx': 24, 'zzy': 25, 'zzz': 26}
        self._avail_dir_sngl = {'xx': 0, 'yy': 1, 'zz': 2}

    def dos(self, num_points, num_moments, num_random, num_disorder=1):
        """Calculate the density of states as a function of energy

        Parameters
        ----------
        num_points : int
            Number of energy point inside the spectrum at which the DOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_random : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder : int
            Number of different disorder realisations.
        """

        _require_moment_count('dos', num_moments, 2)
        self._dos.append({'num_points': num_points, 'num_moments': num_moments, 'num_random': num_random,
                          'num_disorder': num_disorder})

    def _validate_ldos_operators(self, caller, operators):
        """Shared validation for ldos()/ldos_map()'s operators= argument:
        every label must be registered, and its matrix must be Hermitian
        (within a numerical tolerance) so that Tr[O*Im G(r,r,E)] is the
        real-valued local spectral density the physical picture assumes --
        a non-Hermitian O has no such guarantee and is rejected outright
        rather than silently producing a complex/ill-defined result."""
        for label in operators:
            if label not in self._custom_operator_collection:
                raise ValueError(
                    "{}: operator label '{}' was never registered via "
                    "add_orbital_coupling.".format(caller, label))
            matrix = np.asarray(self._custom_operator_collection[label])
            if matrix.shape[0] != matrix.shape[1]:
                raise ValueError(
                    "{}: operator '{}' is not square (shape {}).".format(
                        caller, label, matrix.shape))
            if not np.allclose(matrix, matrix.conj().T, atol=1e-10):
                raise ValueError(
                    "{}: operator '{}' is not Hermitian (O != O^dagger). "
                    "Tr[O*Im G(r,r,E)] is only guaranteed real-valued for a "
                    "Hermitian O.".format(caller, label))

    def ldos(self, energy, num_moments, position, sublattice, num_disorder=1, operators=None):
        """Calculate the local density of states as a function of energy

        Parameters
        ----------
        energy : list or np.array
            List of energy points at which the LDOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_disorder : int
            Number of different disorder realisations.
        position : list
            Relative index of the unit cell where the LDOS will be calculated.
        sublattice : str or list
            Name of the sublattice at which the LDOS will be calculated.
        operators : list of str, optional
            Labels of operators, previously registered via add_orbital_index/add_orbital_coupling
            (the same mechanism used by custom_one/custom_two/gaussian_wave_packet), for which the
            local operator-weighted spectral density rho_O(r,E) = -1/pi * Tr[O*Im G(r,r,E)] will be
            computed at every requested ``position`` in addition to the plain LDOS. This reuses the
            same reconstruction pipeline (Jackson-kernel Chebyshev delta-function expansion) as the
            plain LDOS above, unmodified, so it carries the identical -1/pi normalization already
            applied there -- rho_O reduces exactly to the ordinary per-orbital LDOS when O is a
            single-orbital projector. Unlike the always-non-negative plain LDOS, rho_O is signed in
            general (only guaranteed non-negative when O itself is positive semidefinite). Each
            label must be Hermitian (O = O^dagger; validated at registration) and expressible as a
            single on-site matrix, identical at every site -- it cannot represent a quantity that
            couples different lattice sites (see add_orbital_coupling's documentation). Results are
            written to ``/Calculation/ldos/lMU_Operators/<label>``.

            Label namespace: these are the same labels registered via add_orbital_coupling and used
            by ``operators=`` on ``ldos_map``/``gaussian_wave_packet`` -- an arbitrary string
            beginning with "l" (e.g. "l0", "lsz", "lproj"). This is a different namespace from the
            positional ``l0``-``l9`` labels used inside a ``custom_one``/``custom_two`` vertex
            string (e.g. ``custom.Vertex(moments, [[1.0, "l0"]])``): there, the label's trailing
            digit is a 0-indexed lookup into the HDF5-group iteration order of registered custom
            operators, not a name -- using the wrong digit there silently reads the wrong operator
            (or, historically, has caused an out-of-bounds access) rather than raising an error. The
            ``operators=`` parameter here has no such positional constraint: any registered label
            string may be used, and mismatches raise a ValueError at registration time (see above).

            Comparing exact (this method) against ``ldos_map``'s stochastic result for the "same"
            calculation requires matching them like-for-like: the two methods do not share energy
            broadening (this method's resolution comes from ``num_moments`` and the reconstruction
            kernel; ``ldos_map``'s comes from its own ``sigma_``/``coef`` Gaussian or window width)
            or disorder/twist realizations (each draws its own independent random disorder unless
            you explicitly fix the same seeds on both), so a numerical mismatch between the two is
            not by itself evidence of a bug unless the broadening and disorder setup are first
            aligned.

            Cost note: this applies equally to comparing ``operators`` output against the plain
            LDOS from *this same call* -- KITEx dispatches the operator-weighted calculation
            separately from the plain one, with its own disorder realization when
            ``num_disorder`` > 1, not a shared one.
        """
        operators = operators or []
        self._validate_ldos_operators('ldos', operators)

        _require_moment_count('ldos', num_moments, 2)
        self._ldos.append({'energy': energy, 'num_moments': num_moments, 'position': np.asmatrix(position),
                           'sublattice': sublattice, 'num_disorder': num_disorder, 'operators': operators})

    def ldos_map(self, energy_, sigma_, vectors_, coef = "gaussian", operators=None):
        """Calculate the local density of states as a function of energy

        Parameters
        ----------
        energy : float
            Target energy where the map is evaluated.
        sigma : float
            Width of the Gaussian that approximates the Dirac-Delta
        num_vectors : int
            Number of different random vectors.
        kernel : string
            Choose the coefficients to be used. These will be translated into numbers which will be read by c++.
        operators : list of str, optional
            Labels of operators, previously registered via add_orbital_index/add_orbital_coupling,
            for which the local operator-weighted map rho_O(r,E) = -1/pi * Tr[O*Im G(r,r,E)] will be
            computed over the whole lattice in addition to the plain LDOS map. This is a stochastic
            (random-vector) estimate, like the plain map, and is signed in general -- only guaranteed
            non-negative when O itself is positive semidefinite, unlike the plain map. Same
            on-site-only restriction and Hermiticity requirement (validated at registration) as
            ``ldos``'s ``operators`` parameter. Results are written to
            ``/Calculation/ldos_map/Map_Operators/<label>``.

            Cost note: multiple labels share one stochastic run (all requested operators are
            evaluated from the same propagated random vectors), but enabling ``operators`` at all
            is not free relative to the plain map -- KITEx dispatches the operator-weighted map as
            its own separate calculation, with its own random-vector propagation and its own
            disorder realization, independent of the plain map's. Requesting both in the same run
            costs two independent stochastic calculations, not one shared one.
        """

        coef_dict = {"gaussian": 0, "window": 1}
        coef_id = coef_dict[coef.lower()]

        operators = operators or []
        self._validate_ldos_operators('ldos_map', operators)

        self._ldos_map.append({'energy': energy_, 'sigma': sigma_, 'vectors': vectors_, 'coef_id': coef_id,
                               'operators': operators})

    def spectral_map(self, energy_, sigma_, vectors_, coef = "gaussian"):
        """Calculate the local density of states as a function of energy

        Parameters
        ----------
        energy : float
            Target energy where the map is evaluated.
        sigma : float
            Width of the Gaussian that approximates the Dirac-Delta
        num_vectors : int
            Number of different random vectors.
        kernel : string
            Choose the coefficients to be used. These will be translated into numbers which will be read by c++.
        """

        coef_dict = {"gaussian": 0, "window": 1}
        coef_id = coef_dict[coef.lower()]

        self._spectral_map.append({'energy': energy_, 'sigma': sigma_, 'vectors': vectors_, 'coef_id': coef_id})

    def arpes(self, k_vector, weight, num_moments, num_disorder=1):
        """Calculate the spectral contribution for given k-points and weights.

        Parameters
        ----------
        k_vector : List
            List of k-points in Cartesian units, as given by lattice.reciprocal_vectors().
            Results come back in the same units.
        weight : List
            List of orbital weights used for ARPES.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_disorder : int
            Number of different disorder realisations.
        """

        _require_moment_count('arpes', num_moments, 2)
        self._arpes.append({'k_vector': k_vector, 'weight': weight, 'num_moments': num_moments, 'num_disorder': num_disorder})

    def gaussian_wave_packet(self, num_points, num_moments, timestep=None, k_vector=None, spinor=None,
                             width=None, mean_value=None, num_disorder=1, operators=None,
                             timestep_physical=None, **kwargs):
        """Calculate the time evolution function of a wave packet

        Parameters
        ----------
        num_points : int
            Number of time points for the time evolution.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        timestep : float, optional
            Timestep in rescaled time, the argument the Bessel expansion propagates
            with. Give either this or `timestep_physical`, not both.
        timestep_physical : float, optional
            The same step in physical time (hbar = 1), converted on export as
            `timestep = timestep_physical * EnergyScale`. Give either this or
            `timestep`, not both. This is usually the one you want: it is the
            step in the time your results are quoted in, and it does not move
            when `spectrum_range` or the disorder changes the energy scale.
            Reach for `timestep` only when you are setting the propagation
            step of the Bessel expansion directly.
        k_vector : np.array
            Different wave vectors, components corresponding to vectors b0 and b1.
        spinor : np.array
            Amplitude on each orbital of the unit cell, one spinor per k
            vector. Seeded as given, with no projection onto the eigenstates
            of H(k), so unless it is an eigenvector the packet starts with
            weight in several bands.
        width : float
            Width of the gaussian.
        mean_value : [float, float]
            Mean value of the gaussian envelope.
        num_disorder : int
            Number of different disorder realisations.
        operators : list of str, optional
            Labels of operators, previously registered via add_orbital_index/add_orbital_coupling
            (the same mechanism used by custom_one/custom_two), whose expectation value should be
            tracked at every timestep of the propagation -- e.g. ``operators=['l0', 'l1', 'l2']``
            for a 3-component spin, orbital-angular-momentum, or quadrupole operator set. Each
            label's expectation value is written to ``/Calculation/gaussian_wave_packet/<label>``
            in the output file. As with custom_one/custom_two, labels are positional, not
            arbitrary names -- see add_orbital_coupling's documentation.

        """
        operators = operators or []
        for label in operators:
            if label not in self._custom_operator_collection:
                raise ValueError(
                    "gaussian_wave_packet: operator label '{}' was never registered via "
                    "add_orbital_coupling.".format(label))

        missing = [name for name, value in (('k_vector', k_vector), ('spinor', spinor),
                                            ('width', width), ('mean_value', mean_value))
                   if value is None]
        if missing:
            raise ValueError(
                "gaussian_wave_packet: missing required argument(s): {}.".format(
                    ", ".join(missing)))
        if (timestep is None) == (timestep_physical is None):
            raise ValueError(
                "gaussian_wave_packet: give exactly one of `timestep` (rescaled units, "
                "the argument of the Bessel expansion KITE propagates with) or "
                "`timestep_physical` (physical time, hbar = 1), not both and not neither.")
        # A length-1 sequence was accepted here before the two forms existed, and the
        # conversion below divides, so it has to keep working: coerce to a scalar.
        given, given_name = ((timestep, 'timestep') if timestep is not None
                             else (timestep_physical, 'timestep_physical'))
        given = np.asarray(given, dtype=float)
        if given.size != 1:
            raise ValueError(
                "gaussian_wave_packet: `{}` must be a single number, got {} values. One "
                "wave packet is propagated per calculation, with one step.".format(
                    given_name, given.size))
        given = float(given.reshape(-1)[0])
        # A step that is zero, negative or not finite exports without complaint and
        # KITEx runs to completion on it: zero freezes the series at t = 0, a nan
        # propagates through the whole Bessel expansion, and both exit 0. Refuse here,
        # which is the only place that still knows what the user asked for.
        if not np.isfinite(given) or given <= 0:
            raise ValueError(
                "gaussian_wave_packet: `{}` must be a finite positive number, got {!r}. "
                "A non-positive or non-finite step is accepted by the whole chain and "
                "produces a result that looks normal and is not.".format(
                    given_name, given))
        if timestep is not None:
            timestep = given
        else:
            timestep_physical = given

        self._gaussian_wave_packet.append(
            {'num_points': num_points, 'num_moments': num_moments,
             'timestep': timestep, 'timestep_physical': timestep_physical, 'num_disorder': num_disorder, 'spinor': spinor, 'width': width, 'k_vector': k_vector,
             'mean_value': mean_value, 'operators': operators})

    def localized_wave_packet(self,
                              time,
                              num_measures,
                              initial_pos,
                              num_moments = 0,
                              width = -1.,
                              energy_window = [0.,0.],
                              initial_wavevector = None, 
                              probes = None,
                              sample_start = -1,
                              sample_L = -1
                    ):
        """Calculate the time evolution function of a localized wave packet with spectrum filtering

        Parameters
        ----------
        time : float
            Total dimensionless time over which the wave packet is evolved.
            Together with 'num_measures', it determines the time step between measurements.
        num_measures : int
            Number of times the evolved state is probed.
        num_moments: int
            Number of Chebyshev moments to calculate for the spectral function of the propagated state.
        initial_pos : np.array
            Initial position of the localized wave packet in lattice coordinates. [n_x, n_y[, n_z], n_orbital]
        width : float
            Width of the gaussian envelope in real space.
        initial_wavevector : np.array
            Wavevector the gaussian is centered around, in reciprocal lattice coordinates.
        energy_window : np.array 
            Localized packet will be filtered to only keep eigenstates with energy inside this window.
        probes : np.array
            List of positions expressed in lattice coordinates where the propagator is calculated.
        sample_start : The disordered sample is situated from x = sample_start to x = sample_start + sample_L,
            sitting between clean leads.
        sample_L : Length of the disordered sample.
        """

        self._localized_wave_packet.append({'time': time, 
                                            'num_measures': num_measures,
                                            'num_moments': num_moments,
                                            'initial_pos': initial_pos,
                                            'width': width, 
                                            'initial_wavevector': initial_wavevector,
                                            'energy_window': energy_window,
                                            'probes': probes,
                                            'sample_start': sample_start,
                                            'sample_L': sample_L})

    def conductivity_dc(self, direction, num_points, num_moments, num_random, num_disorder=1, temperature=0):
        """Calculate the DC conductivity for a given direction

        Parameters
        ----------
        direction : str
            direction in xyz coordinates along which the conductivity is calculated.
            Supports 'xx', 'yy', 'zz', 'xy', 'xz', 'yx', 'yz', 'zx', 'zy'.
        num_points : int
            Number of energy point inside the spectrum at which the DOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_random : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder : int
            Number of different disorder realisations.
        temperature : float
            Value of the temperature at which we calculate the response.
        """
        if direction not in self._avail_dir_full:
            print('The desired direction is not available. Choose from a following set: \n',
                  self._avail_dir_full.keys())
            raise SystemExit('Invalid direction!')
        else:
            _require_moment_count('conductivity_dc', num_moments, KITE_MEMORY)
            self._conductivity_dc.append(
                {'direction': self._avail_dir_full[direction], 'num_points': num_points, 'num_moments': num_moments,
                 'num_random': num_random, 'num_disorder': num_disorder,
                 'temperature': temperature})

    def conductivity_optical(self, direction, num_points, num_moments, num_random, num_disorder=1, temperature=0):
        """Calculate optical conductivity for a given direction

        Parameters
        ----------
        direction : string
            direction in xyz coordinates along which the conductivity is calculated.
            Supports 'xx', 'yy', 'zz', 'xy', 'xz', 'yx', 'yz', 'zx', 'zy'.
        num_points : int
            Number of energy point inside the spectrum at which the DOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_random : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder : int
            Number of different disorder realisations.
        temperature : float
            Value of the temperature at which we calculate the response.
        """
        if direction not in self._avail_dir_full:
            print('The desired direction is not available. Choose from a following set: \n',
                  self._avail_dir_full.keys())
            raise SystemExit('Invalid direction!')
        else:
            _require_moment_count('conductivity_optical', num_moments, KITE_MEMORY)
            self._conductivity_optical.append(
                {'direction': self._avail_dir_full[direction], 'num_points': num_points, 'num_moments': num_moments,
                 'num_random': num_random, 'num_disorder': num_disorder,
                 'temperature': temperature})

    def conductivity_optical_nonlinear(self, direction, num_points, num_moments, num_random, num_disorder=1,
                                       temperature=0, **kwargs):
        """Calculate nonlinear optical conductivity for a given direction

        Parameters
        ----------
        direction : string
            direction in xyz coordinates along which the conductivity is calculated.
            Supports all the combinations of the direction x, y and z with length 3 like 'xxx','zzz', 'xxy', 'xxz' etc.
        num_points : int
            Number of energy point inside the spectrum at which the DOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_random : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder : int
            Number of different disorder realisations.
        temperature : float
            Value of the temperature at which we calculate the response.
        """

        if direction not in self._avail_dir_nonl:
            print('The desired direction is not available. Choose from a following set: \n',
                  self._avail_dir_nonl.keys())
            raise SystemExit('Invalid direction!')
        else:
            special = kwargs.get('special', 0)

            _require_moment_count('conductivity_optical_nonlinear', num_moments, KITE_MEMORY)
            self._conductivity_optical_nonlinear.append(
                {'direction': self._avail_dir_nonl[direction], 'num_points': num_points,
                 'num_moments': num_moments, 'num_random': num_random, 'num_disorder': num_disorder,
                 'temperature': temperature, 'special': special})

    def singleshot_conductivity_dc(self, energy, direction, eta, num_moments, num_random, num_disorder=1, **kwargs):
        """Calculate the DC conductivity using KITEx for a fiven direction and energy

        Parameters
        ----------
        energy : ndarray or float
            Array or a single value of energies at which singleshot_conductivity_dc will be calculated.
        direction : string
            direction in xyz coordinates along which the conductivity is calculated.
            Supports 'xx', 'yy', 'zz'.
        eta : Float
            Parameter that affects the broadening of the kernel function.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_random : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder : int
            Number of different disorder realisations.
        **kwargs: Optional arguments preserve_disorder.

        """

        preserve_disorder = kwargs.get('preserve_disorder', False)
        if direction not in self._avail_dir_sngl:
            print('The desired direction is not available. Choose from a following set: \n',
                  self._avail_dir_sngl.keys())
            raise SystemExit('Invalid direction!')
        else:
            self._singleshot_conductivity_dc.append(
                {'energy': (np.atleast_1d(energy)),
                 'direction': self._avail_dir_sngl[direction],
                 'eta': np.atleast_1d(eta), 'num_moments': np.atleast_1d(num_moments),
                 'num_random': num_random, 'num_disorder': num_disorder,
                 'preserve_disorder': np.atleast_1d(preserve_disorder)})

    def add_orbital_index(self, label_, idx_):
        self._orbital_index_collection[label_] = idx_
        # print(self._orbital_index_collection)

    def add_orbital_coupling(self, start_, last_, c_, label_):
        if not label_ or label_[0] != "l":
            raise ValueError("The Label must begin with 'l' and cannot be empty.")
        else:
            if label_ not in self._custom_operator_collection.keys():
                orb_num = len(self._orbital_index_collection.keys())
                self._custom_operator_collection[label_] = np.zeros((orb_num, orb_num), dtype = 'complex')
            row = self._orbital_index_collection[last_ ]
            col = self._orbital_index_collection[start_]
            self._custom_operator_collection[label_][row, col] = c_

    def custom_one(self, stream_, num_random_, num_disorder_):
        """Calculate the rank one (Tr[Tn Ja]) custom operator trace

        KITE's raw "vx"/"vy" building block is [H, r] (no factor of i) -- missing the
        i/hbar prefactor of the textbook Hermitian velocity operator. Whether the
        resulting vertex A is Hermitian or anti-Hermitian therefore depends on the
        PARITY of how many "v" tokens it's built from, and this determines whether
        Tr[T_n(H)*A] comes out real or purely imaginary -- both physically meaningful,
        just requiring the C++ Hermitization step (which cannot tell real from
        imaginary noise on its own) to know which one to keep. This is auto-detected
        here by counting "v" tokens directly in the vertex string, exactly as
        Tools/Gamma2D.cpp already does for the built-in conductivity_dc/
        conductivity_optical family (`factor = 1 - (num_velocities % 2) * 2`) -- no
        manual bookkeeping or compensating "i" in the vertex coefficients is needed.

        Parameters
        ----------
        stream_: [list]
            List of operators
        num_moments_ : int
            Number of Moments used for each spectral expansion.
        num_random_ : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder_ : int
            Number of different disorder realisations.
        """
        coefs       = []
        operators   = []
        if not stream_.stream:
            raise ValueError("The vertex cannot be empty.")
        for operator_sequence in stream_.stream:
            if not isinstance(operator_sequence, list):
                raise TypeError("The operator sequence must be a list")
            if not isinstance(operator_sequence[0], numbers.Number):
                raise ValueError("The first element must be a numeric type")
            coefs.append(operator_sequence[0]) # numerical factor
            operators.append(operator_sequence[1]) # operator streams
        num_velocities = _count_velocity_operators(operators)
        _require_moment_count('custom_one', stream_.moment, 2)
        self._custom_one.append({'num_moments': stream_.moment, 'num_random' : num_random_, 'num_disorder' : num_disorder_, 'operators' : operators, 'coefs' : coefs, 'num_velocities': num_velocities})

    def custom_one_local(self, stream_, energy_, position_, sublattice_, num_disorder_=1):
        """Calculate the local density of states as a function of energy

        Parameters
        ----------
        energy : list or np.array
            List of energy points at which the LDOS will be calculated.
        num_moments : int
            Number of polynomials in the Chebyshev expansion.
        num_disorder : int
            Number of different disorder realisations.
        position : list
            Relative index of the unit cell where the LDOS will be calculated.
        sublattice : str or list
            Name of the sublattice at which the LDOS will be calculated.
        """
        coefs       = []
        operators   = []
        if not stream_.stream:
            raise ValueError("The vertex cannot be empty.")
        for operator_sequence in stream_.stream:
            if not isinstance(operator_sequence, list):
                raise TypeError("The operator sequence must be a list")
            if not isinstance(operator_sequence[0], numbers.Number):
                raise ValueError("The first element must be a numeric type")
            coefs.append(operator_sequence[0]) # numerical factor
            operators.append(operator_sequence[1]) # operator streams
        num_velocities = _count_velocity_operators(operators)
        _require_moment_count('custom_one_local', stream_.moment, 2)
        self._custom_one_local.append({'energy': energy_, 'num_moments': stream_.moment, 'position': np.asmatrix(position_), 'sublattice': sublattice_, 'num_disorder': num_disorder_, 'operators' : operators, 'coefs' : coefs, 'num_velocities': num_velocities})

    def custom_two(self, stream_, num_random_, num_disorder_, num_points_, temperature_):
        """Calculate the rank two (Tr[Tn Ja Tm Jb]) custom operator trace

        See custom_one's docstring for why the number of "v"-type (velocity) tokens
        in a vertex matters: KITE's raw "v" is missing a factor of i, so the total
        count across BOTH vertices A and B (auto-detected here, summed) determines
        the Hermiticity parity of the resulting Gamma_mn matrix, exactly as
        Tools/Gamma2D.cpp already computes for the built-in conductivity_dc/
        conductivity_optical family.

        Parameters
        ----------
        stream_: [list]
            List of operators
        num_moments_ : int
            Number of Moments used for each spectral expansion.
        num_random_ : int
            Number of random vectors to use for the stochastic evaluation of trace.
        num_disorder_ : int
            Number of different disorder realisations.
        num_points: int
            Number of points in the energy
        temperature : float
            Value of the temperature at which we calculate the response.
        """
        # Check for Equal number of moments
        if (len(stream_) != 2):
            raise ValueError("Stream has to have two streams, [A, B]")

        coefs       = []
        operators   = []
        num_velocities = 0
        for i, vertex in enumerate(stream_):
            if not vertex.stream:
                raise ValueError("The vertex cannot be empty.")
            coefs.append([])
            operators.append([])
            for operator_sequence in vertex.stream:
                if not isinstance(operator_sequence, list):
                    raise TypeError("The operator sequence must be a list")
                if not isinstance(operator_sequence[0], numbers.Number):
                    raise ValueError("The first element must be a numeric type")
                coefs[i].append(operator_sequence[0]) # numerical factor
                operators[i].append(operator_sequence[1]) # operator streams
            num_velocities += _count_velocity_operators(operators[i])

        _require_moment_count('custom_two', [stream_[0].moment, stream_[1].moment], KITE_MEMORY)
        self._custom_two.append({'rank' : len(stream_), 'num_moments': [stream_[0].moment, stream_[1].moment], 'num_random' : num_random_, 'num_disorder' : num_disorder_, 'operators' : operators, 'coefs' : coefs, 'temperature': temperature_, 'num_points' : num_points_, 'num_velocities': num_velocities})


    def conductivity_optical_custom(self, vertex_a, direction, num_points, num_random,
                                    num_disorder=1, temperature=0):
        """Linear optical conductivity sigma(omega) with a custom measured operator.

        Computes the frequency-dependent response of an arbitrary Hermitian operator
        A to a vector potential along `direction`, i.e. the custom-operator analogue
        of :meth:`conductivity_optical`. Post-process the output with KITE-tools.

        What the caller chooses, and what they do not
        ---------------------------------------------
        You give A and beta. You do not give the second vertex and you do not give
        the diamagnetic vertex, because neither is free:

        * The perturbation is a vector potential, so the operator it couples to is
          the velocity, and the second vertex is v_beta exactly. An operator that is
          not a velocity has no field conjugate to it; the response to it is a
          different object with no 1/omega and no diamagnetic term, and it is not
          what this function computes.
        * The diamagnetic vertex is Lambda = dA/dk_beta, fixed by A and beta
          together. It is built here (see :func:`_lambda_vertex_from`). Supplying a
          Lambda that is not that derivative does not give a small error: the two
          terms are summed before being divided by (omega + i*eta), so a mismatch
          appears as a spurious pole that grows as omega falls -- largest exactly
          inside a gap, where an in-gap response is read.

        Terms of A carrying no velocity token differentiate to zero. For A = l0 the
        diamagnetic term is therefore absent altogether, which is correct and not an
        omission.

        Parameters
        ----------
        vertex_a : kite.custom.Vertex
            The measured Hermitian operator A, e.g. the spin current
            ``Vertex(M, [[0.5, "vx.l0"], [0.5, "l0.vx"]])``. Its ``moment`` sets the
            number of Chebyshev moments for both expansions.
        direction : str
            The direction beta of the vector potential, one of ``"x"``, ``"y"``,
            ``"z"``. The second vertex is v_beta.
        num_points : int
            Number of frequency points.
        num_random : int
            Number of random vectors for the stochastic trace.
        num_disorder : int
            Number of disorder realisations.
        temperature : float
            Temperature, in the same energy units as the Hamiltonian.
        """
        if direction not in _DIRECTIONS:
            raise ValueError(
                f"direction must be one of {sorted(_DIRECTIONS)}, got {direction!r}")
        if not getattr(vertex_a, 'stream', None):
            raise ValueError("The measured vertex A cannot be empty.")

        # This calculation occupies the single custom_one and custom_two request
        # slots, because it is assembled from them. Refuse here, with the reason,
        # rather than let one silently overwrite the other at export.
        if self._custom_one or self._custom_two:
            raise SystemExit(
                "conductivity_optical_custom is assembled from a rank-one and a "
                "rank-two custom request, so it occupies both slots and cannot be "
                "combined with custom_one or custom_two in the same run. Use a "
                "separate configuration file for those.")
        if self._custom_optical:
            raise SystemExit(
                "Only a single function request of each type is currently allowed. "
                "Please use another configuration file for the same functionality.")

        coefs_a, operators_a = [], []
        for operator_sequence in vertex_a.stream:
            if not isinstance(operator_sequence, list):
                raise TypeError("The operator sequence must be a list")
            if not isinstance(operator_sequence[0], numbers.Number):
                raise ValueError("The first element must be a numeric type")
            coefs_a.append(operator_sequence[0])
            operators_a.append(operator_sequence[1])

        operators_b, coefs_b = ['v' + direction], [1.0]

        n_a = _count_velocity_operators(operators_a)
        n_gamma = n_a + _count_velocity_operators(operators_b)

        lam_ops, lam_coefs = _lambda_vertex_from(operators_a, coefs_a, direction)
        if lam_ops is not None:
            n_lambda = _count_velocity_operators(lam_ops)
            # The two objects are summed before the division by omega, so they must
            # carry the same power of i or the sum is meaningless -- there is no
            # component extraction afterwards that repairs a mismatch. This holds
            # identically for a Lambda built by the product rule (n_lambda = n_a + 1
            # = n_gamma); the assertion is here because nothing downstream would
            # notice if a future change broke it.
            if n_lambda != n_gamma:
                raise ValueError(
                    f"the diamagnetic vertex carries {n_lambda} velocity operators "
                    f"and the vertex pair carries {n_gamma}. They are summed before "
                    "the division by the frequency, so they must agree.")

        _require_moment_count('conductivity_optical_custom',
                              [vertex_a.moment, vertex_a.moment], KITE_MEMORY)

        if lam_ops is not None:
            self._custom_one.append({
                'num_moments': vertex_a.moment, 'num_random': num_random,
                'num_disorder': num_disorder, 'operators': lam_ops,
                'coefs': lam_coefs, 'num_velocities': n_lambda})

        self._custom_two.append({
            'rank': 2, 'num_moments': [vertex_a.moment, vertex_a.moment],
            'num_random': num_random, 'num_disorder': num_disorder,
            'operators': [operators_a, operators_b], 'coefs': [coefs_a, coefs_b],
            'temperature': temperature, 'num_points': num_points,
            'num_velocities': n_gamma})

        self._custom_optical.append({
            'direction': _DIRECTIONS[direction], 'num_points': num_points,
            'temperature': temperature, 'num_velocities': n_gamma,
            'has_lambda': int(lam_ops is not None)})

    def custom_two_local(self, stream_, positions_):
        """Calculate the rank two (Tr[Tn Ja Tm Jb]) custom operator trace
        Parameters
        ----------
        stream_: [list]
            List of operators
        positions_: array(number of positions, D + 1)
            List of positions
        """
        if (len(stream_) != 2):
            raise ValueError("Stream has to have two streams, [A, B]")
        coefs       = []
        operators   = []
        for i, vertex in enumerate(stream_):
            if not vertex.stream:
                raise ValueError("The vertex cannot be empty.")
            coefs.append([])
            operators.append([])
            for operator_sequence in vertex.stream:
                if not isinstance(operator_sequence, list):
                    raise TypeError("The operator sequence must be a list")
                if not isinstance(operator_sequence[0], numbers.Number):
                    raise ValueError("The first element must be a numeric type")
                coefs[i].append(operator_sequence[0]) # numerical factor
                operators[i].append(operator_sequence[1]) # operator streams

        _require_moment_count('custom_two_local', [stream_[0].moment, stream_[1].moment], KITE_MEMORY)
        self._custom_two_local.append({'rank' : len(stream_), 'num_moments': [stream_[0].moment, stream_[1].moment], 'positions' : positions_, 'operators' : operators, 'coefs' : coefs})


    def custom_singleshot_two(self, stream_, num_random_, num_disorder_, gamma_, sigma_, energies_):
        """Calculate the rank two (Tr[Tn Ja Tm Jb]) custom operator trace
        """
        if (len(stream_) != 2):
            raise ValueError("Stream has to have two streams, [A, B]")
        coefs       = []
        operators   = []
        for i, vertex in enumerate(stream_):
            if not vertex.stream:
                raise ValueError("The vertex cannot be empty.")
            coefs.append([])
            operators.append([])
            for operator_sequence in vertex.stream:
                if not isinstance(operator_sequence, list):
                    raise TypeError("The operator sequence must be a list")
                if not isinstance(operator_sequence[0], numbers.Number):
                    raise ValueError("The first element must be a numeric type")
                coefs[i].append(operator_sequence[0]) # numerical factor
                operators[i].append(operator_sequence[1]) # operator streams

        self._custom_ss_two.append({'rank' : len(stream_), 'num_random' : num_random_, 'num_disorder' : num_disorder_, 'operators' : operators, 'coefs' : coefs, 'energies': energies_, 'gamma' : gamma_, 'sigma' : sigma_})

class Configuration:
    def __init__(self, divisions=(1, 1, 1), length=(1, 1, 1), boundaries=('open', 'open', 'open'),
                 is_complex=False, precision=1, spectrum_range=None, seed_h=0, seed_v=0, angles=(0, 0, 0), custom_local=False,
                 custom_local_print=False, custom_potential=0):
        r"""Define basic parameters used in the calculation

       Parameters
       ----------
       divisions : int, tuple(int, int), tuple(int, int, int)
           Number of decomposition parts of the system.
       length : int, tuple(int, int), tuple(int, int, int)
           Number of unit cells in each direction.
       boundaries : str, tuple(str, str), tuple(str, str, srt)
           Periodic boundary conditions each direction:
               "periodic"
               "open"
               "twisted" -- this option needs the extra argument angles=[phi_1,..,phi_DIM] where phi_i \in [0, 2*M_PI]
               "random"
       is_complex : bool
           Boolean that reflects whether the type of Hamiltonian is complex or not.
       precision : int
            Integer which defines the precision of the number used in the calculation. Float - 0, double - 1,
            long double - 2.
       spectrum_range : Optional[tuple(float, float)]
            Energy scale which defines the scaling factor of all the energy related parameters. The scaling is done
            automatically in the background after this definition. If the term is not specified, a rough estimate of the
            bounds is found.
        custom_potential: Flag to use local potential
       seed_h : int
           Seed for the random numbers used to build the Hamiltonian: disorder placement
           (vacancies, structural defects, Anderson disorder) and random boundary twists.
           Default is 0, which means "don't care" -- KITE picks a fresh random seed from the
           operating system every run, so results are not reproducible. Set any positive
           integer to make the disorder in this run reproducible: running the same HDF5 file
           again (unchanged decomposition/build) regenerates the exact same disorder.
       seed_v : int
           Seed for the random numbers used in stochastic trace calculations (e.g. the LDOS
           map): the random probe vectors used to estimate the trace, unrelated to physical
           disorder. Default is 0 ("don't care", not reproducible), same as seed_h. Set any
           positive integer to make these stochastic estimates reproducible.
       """

        if spectrum_range:
            self._energy_scale = (spectrum_range[1] - spectrum_range[0]) / 2
            self._energy_shift = (spectrum_range[1] + spectrum_range[0]) / 2
        else:
            self._energy_scale = None
            self._energy_shift = None

        # promote to lists
        if not (isinstance(length, list)):
            length = [length]
        if not (isinstance(divisions, list)):
            divisions = [divisions]
        if not (isinstance(boundaries, list)):
            boundaries = [boundaries]

        self._is_complex = int(is_complex)
        self._precision = precision
        self._divisions = divisions
        self._boundaries = boundaries
        self._Twists = np.array(angles, dtype=np.float64)
        self._custom_local = custom_local
        for name, value in (("seed_h", seed_h), ("seed_v", seed_v)):
            if not isinstance(value, int) or isinstance(value, bool) or not (0 <= value < 2 ** 32):
                raise ValueError(
                    f"{name} must be an integer in [0, 2**32) (0 means 'pick a random seed'); "
                    f"got {value!r}"
                )
        self._seed_h = seed_h
        self._seed_v = seed_v
        self._print_custom_local = custom_local_print
        self._check_custom_potential = custom_potential

        self._length = length
        self._htype = np.float32
        self.set_type()

    def set_type(self, ):
        if self._is_complex == 0:
            if self._precision == 0:
                self._htype = np.float32
            elif self._precision == 1:
                self._htype = np.float64
            elif self._precision == 2:
                self._htype = np.float128
            else:
                raise SystemExit('Precision should be 0, 1 or 2')
        else:
            if self._precision == 0:
                self._htype = np.complex64
            elif self._precision == 1:
                self._htype = np.complex128
            elif self._precision == 2:
                self._htype = np.complex256

    @property
    def energy_scale(self):
        """Returns the energy scale of the hopping parameters."""
        return self._energy_scale

    @property
    def energy_shift(self):
        """Returns the energy shift of the hopping parameters around which the spectrum is centered."""
        return self._energy_shift

    @property
    def comp(self):  # -> is_complex:
        """Returns 0 if hamiltonian is real and 1 elsewise."""
        return self._is_complex

    @property
    def prec(self):  # -> precision:
        """Returns 0, 1, 2 if precision if float, double, and long double respectively."""
        return self._precision

    @property
    def div(self):  # -> divisions:
        """Returns the number of decomposed elements of matrix in x, y and/or z direction. Their product gives the total
        number of threads spawn."""
        return self._divisions

    @property
    def bound(self):  # -> boundaries:
        """Returns the boundary conditions in each direction, 0 - no boundary condtions, 1 - peridoc bc. """
        Bounds_tmp = np.zeros(len(self._boundaries), dtype=np.float64)
        BoundTwists = np.zeros(len(self._boundaries), dtype=np.float64)
        for i, b in enumerate(self._boundaries):
            if b == "open":
                Bounds_tmp[i] = 0
            elif b == "periodic":
                Bounds_tmp[i] = 1
            elif b == "twisted":
                Bounds_tmp[i] = 1
                BoundTwists[i] = self._Twists[i]
            elif b == "random":
                Bounds_tmp[i] = 2
            elif b and isinstance(b, bool):
                warnings.warn("Use 'periodic' instead of 'True' for specifying the boundary.",
                              LoudDeprecationWarning, stacklevel=2)
                Bounds_tmp[i] = 1
            elif not b and isinstance(b, bool):
                warnings.warn("Use 'open' instead of 'False' for specifying the boundary.",
                              LoudDeprecationWarning, stacklevel=2)
                Bounds_tmp[i] = 0
            else:
                print("Badly Defined Boundaries!")
                exit()
        return Bounds_tmp, BoundTwists

    @property
    def leng(self):  # -> length:
        """Return the number of unit cell repetitions in each direction. """
        return self._length

    @property
    def type(self):  # -> type:
        """Return the type of the Hamiltonian complex or real, and float, double or long double. """
        return self._htype

    @property
    def custom_pot(self):  # -> potential
        """Return custom potential flag"""
        return self._custom_local

    @property
    def seed_h(self):
        """Return seed used for calculations"""
        return self._seed_h

    @property
    def seed_v(self):
        """Return seed used for calculations"""
        return self._seed_v

    @property
    def print_custom_pot(self):  # -> potential
        """Return print custom potential flag"""
        return self._print_custom_local


def config_system(lattice, config, calculation, modification=None, **kwargs):
    """Export the lattice and related parameters to the *.h5 file

    Parameters
    ----------
    lattice : pb.Lattice
        Pybinding lattice object that carries the info about the unit cell vectors, unit cell cites, hopping terms and
        onsite energies.
    config : Configuration
        Configuration object, basic parameters defining size, precision, energy scale and number of decomposition parts
        in the calculation.
    calculation : Calculation
        Calculation object that defines the requested functions for the calculation.
    modification : Modification = None
        If specified modification object, has the magnetic field selection, either in terms of field, or in the number
        of flux quantum through the selected system.
    **kwargs: Optional arguments like filename, Disorder or Disorder_structural.

    """

    print('##############################################################################')
    print('#                        KITE | Release  1.1                                 #')
    print('#                        Kite home: quantum-kite.com                         #')
    print('#                                                                            #')
    print('#                        Copyright 2022, KITE                                #')
    print('##############################################################################')

    # hamiltonian is complex 1 or real 0
    complx = int(config.comp)
    localEn = config.custom_pot
    printlocalEn = config.print_custom_pot

    # check if there's complex hopping or magnetic field but identifier is_complex is 0
    imag_part = 0
    # loop through all hoppings
    for name, hop in lattice.hoppings.items():
        imag_part += np.linalg.norm(np.asarray(hop.energy).imag)
    if imag_part > 0 and complx == 0:
        print('Complex hoppings are added but is_complex identifier is 0. Automatically turning is_complex to 1!')
        config._is_complex = 1
        config.set_type()

    # set default value
    if not modification:
        modification = Modification(magnetic_field=False)

    # check if magnetic field is On
    if (modification.magnetic_field or modification.flux) and complx == 0:
        print('Magnetic field is added but is_complex identifier is 0. Automatically turning is_complex to 1!')
        config._is_complex = 1
        config.set_type()

    if calculation.get_arpes and complx == 0:
        print('ARPES is requested but is_complex identifier is 0. Automatically turning is_complex to 1!')
        config._is_complex = 1
        config.set_type()

    if (calculation.get_gaussian_wave_packet or calculation.get_localized_wave_packet) and complx == 0:
        print('Wavepacket is requested but is_complex identifier is 0. Automatically turning is_complex to 1!')
        config._is_complex = 1
        config.set_type()


    # hamiltonian is complex 1 or real 0
    complx = int(config.comp)

    filename = kwargs.get('filename', 'kite_config.h5')

    disorder = kwargs.get('disorder', None)
    disorder_structural = kwargs.get('disorder_structural', None)
    print('\n##############################################################################\n')
    print('SCALING:\n')
    # if bounds are not specified, find a rough estimate
    if not config.energy_scale:

        # Diagonalises the Bloch Hamiltonian the lattice already defines and adds
        # the disorder on top. `modification` is a named parameter, never in
        # **kwargs.
        try:
            e_min, e_max = estimate_bounds(
                lattice, disorder=disorder,
                disorder_structural=disorder_structural,
                magnetic_field=bool(modification.magnetic_field
                                    or modification.flux))
        except Exception as exc:
            # Only the scan can realistically fail. Retry on Gershgorin, which
            # still carries the disorder and the margin -- never fall back to a
            # bound dropping either, since a narrow range diverges and exits 0.
            print('Band-edge scan failed ({}); using the Gershgorin row sum.'
                  .format(type(exc).__name__))
            e_min, e_max = estimate_bounds(
                lattice, disorder=disorder,
                disorder_structural=disorder_structural,
                magnetic_field=True)
        print('Using default bounds: ({:.2f}, {:.2f}) eV.'.format(e_min, e_max))

        config._energy_scale = (e_max - e_min) / 2.0
        config._energy_shift = (e_max + e_min) / 2.0
    else:
        print('\nManual scaling was chosen. \n')
    print('\n##############################################################################\n')
    print('BOUNDARY CONDITIONS:\n')

    vectors = np.asarray(lattice.vectors)
    space_size = vectors.shape[0]
    vectors = vectors[:, 0:space_size]

    # KITEx specializes KPM_Vector for D=2 and D=3; D=1 falls through to the
    # primary template, whose methods are empty stubs (Vector/KPM_Vector.cpp).
    # It runs, reports success, and returns every moment zero.
    if space_size == 1:
        raise SystemExit(
            'One-dimensional lattices are not implemented in KITEx.\n'
            '  KITEx specializes its Chebyshev vector for 2D and 3D only. A 1D\n'
            '  system would run to completion and return identically zero moments\n'
            '  with no error, so it is rejected here instead.\n'
            '\n'
            '  Build it as a 2D lattice that leaves the second direction\n'
            '  uncoupled -- KITE then averages the trace over all the copies at\n'
            '  once. For a chain, hop along x only:\n'
            '\n'
            '      lattice = kite.lattice.Lattice(a1=[1, 0], a2=[0, 1])\n'
            '      lattice.add_sublattices([\'A\', [0, 0], 0.0])\n'
            '      lattice.add_hoppings([[-1, 0], \'A\', \'A\', -t])   # x only\n'
            '      configuration = kite.Configuration(..., length=[8192, 16], ...)\n'
            '\n'
            '  Keep the repeated direction short and the chains long.')

    # The map drivers are compiled only for a complex Hamiltonian --
    # SimulationLDoS.cpp:78 and SimulationSpectral.cpp:82 both wrap their body
    # in `if constexpr (is_tt<std::complex, T>::value)`. Real runs write no Map.
    complex_only = []
    if calculation.get_ldos_map:
        complex_only.append('ldos_map')
    if calculation.get_spectral_map:
        complex_only.append('spectral_map')
    if complex_only and not config.comp:
        raise SystemExit(
            '{} {} a complex Hamiltonian.\n'
            '  These drivers seed a random-PHASE vector, so KITEx compiles them\n'
            '  only for a complex scalar type. With is_complex=False the run\n'
            '  reports success and writes no map, so it is rejected here instead.\n'
            '\n'
            '  Pass is_complex=True to kite.Configuration(). The model itself may\n'
            '  stay real; this only widens the scalar type KITEx is built with,\n'
            '  at the cost of twice the memory for the Chebyshev vectors.'
            .format(' and '.join(complex_only),
                    'requires' if len(complex_only) == 1 else 'require'))

    # iterate through all the sublattices and add onsite energies to hoppings list
    # count num of orbitals and read the atom positions.
    hoppings = []
    # get number of orbitals at each atom.
    num_orbitals = np.zeros(lattice.nsub, dtype=np.int64)
    # get all atom positions to the position array.
    position_atoms = np.zeros([lattice.nsub, space_size], dtype=np.float64)
    for name, sub in lattice.sublattices.items():
        # num of orbitals at each sublattice is equal to size of onsite energy
        num_energies = np.asarray(sub.energy).shape[0]
        num_orbitals[sub.alias_id] = num_energies
        # position_atoms is a list of vectors of size space_size
        position_atoms[sub.alias_id, :] = sub.position[0:space_size]
        # define hopping dict from relative hopping index from and to id (relative number of sublattice in relative
        # index lattice) and onsite
        # energy shift is substracted from onsite potential, this is later added to the hopping dictionary,
        # hopping terms shouldn't be substracted
        hopping = {'relative_index': np.zeros(space_size, dtype=np.int32), 'from_id': sub.alias_id,
                   'to_id': sub.alias_id, 'hopping_energy': sub.energy - config.energy_shift}
        hoppings.append(hopping)

    # num_orbitals = np.asarray(num_orbitals)
    position_atoms = np.array(position_atoms)
    # repeats the positions of atoms based on the number of orbitals
    position = np.repeat(position_atoms, num_orbitals, axis=0)

    # Every registered custom operator (custom_one/custom_two/ldos/ldos_map/
    # gaussian_wave_packet) must span the FULL orbital basis of this lattice,
    # not just however many orbital names happened to be registered via
    # add_orbital_index() before its first add_orbital_coupling() call --
    # add_orbital_coupling() sizes the matrix from len(_orbital_index_collection)
    # at that moment (see its implementation), so a user who registers only
    # part of the basis, or adds more named orbitals after the first coupling
    # call, silently gets an undersized matrix. The C++ kernels (e.g.
    # SimulationLDOSOperator.cpp) index every operator with a,b in
    # [0, NOrbitals), so an undersized matrix is an out-of-bounds read there,
    # not a Python-level error -- reject it here, at export time, where the
    # true orbital count is known.
    total_orbitals = int(np.sum(num_orbitals))

    # add_orbital_index() accepts any integer index with no uniqueness, range,
    # or contiguity check. Two different orbital names mapped to the same
    # index alias every add_orbital_coupling() call that targets either name
    # into the SAME matrix entry -- the resulting operator is still correctly
    # SIZED (so the shape check below can't catch it), just silently wrong,
    # since one name's coupling overwrites another's. Require the index map
    # to be a bijection onto 0..total_orbitals-1 before any operator is used.
    if calculation._orbital_index_collection:
        indices = list(calculation._orbital_index_collection.values())
        if len(set(indices)) != len(indices):
            seen = {}
            for name, idx in calculation._orbital_index_collection.items():
                seen.setdefault(idx, []).append(name)
            dupes = {idx: names for idx, names in seen.items() if len(names) > 1}
            raise ValueError(
                "add_orbital_index() registered more than one orbital name at "
                "the same index -- {}. Each index must map to exactly one "
                "orbital, or couplings targeting the aliased names silently "
                "overwrite the same operator matrix entry.".format(dupes))
        if sorted(indices) != list(range(total_orbitals)):
            raise ValueError(
                "add_orbital_index() registered indices {}, but this lattice "
                "has {} orbitals total -- indices must be exactly "
                "0..{}, each used once.".format(
                    sorted(indices), total_orbitals, total_orbitals - 1))

    for label, operator in calculation._custom_operator_collection.items():
        operator = np.asarray(operator)
        if operator.shape != (total_orbitals, total_orbitals):
            raise ValueError(
                "Custom operator '{label}' has shape {shape}, but this "
                "lattice has {n} orbitals total -- every registered operator "
                "must be a ({n}, {n})-shaped matrix spanning the full orbital "
                "basis. This usually means add_orbital_index() was not "
                "called for every orbital before add_orbital_coupling() "
                "first used this label.".format(
                    label=label, shape=operator.shape, n=total_orbitals))

    # Hermiticity is checked when ldos()/ldos_map() is first called, but a
    # label's matrix can still be mutated by a later add_orbital_coupling()
    # call before export -- re-validate the FINAL matrix for every label an
    # LDOS/LDOS-map request actually uses. Deliberately scoped to those
    # labels only: custom_one/custom_two/gaussian_wave_packet operators can
    # legitimately be non-Hermitian intermediates (e.g. velocity operators),
    # so this check must not apply to every registered operator indiscriminately.
    ldos_operator_labels = set()
    for req in list(calculation._ldos) + list(calculation._ldos_map):
        ldos_operator_labels.update(req.get('operators') or [])
    for label in ldos_operator_labels:
        operator = np.asarray(calculation._custom_operator_collection[label])
        if not np.allclose(operator, operator.conj().T, atol=1e-10):
            raise ValueError(
                "Operator '{}' is not Hermitian (O != O^dagger) at export "
                "time. It passed Hermiticity validation when registered with "
                "ldos()/ldos_map(), but a later add_orbital_coupling() call "
                "mutated it into a non-Hermitian matrix -- Tr[O*Im G(r,r,E)] "
                "is only guaranteed real-valued for a Hermitian O.".format(label))

    # iterate through all the hoppings and add hopping energies to hoppings list
    for name, hop in lattice.hoppings.items():
        hopping_energy = hop.energy
        for term in hop.terms:
            hopping = {'relative_index': term.relative_index[0:space_size], 'from_id': term.from_id,
                       'to_id': term.to_id, 'hopping_energy': hopping_energy}
            hoppings.append(hopping)
            # if the unit cell is [0, 0]
            if np.linalg.norm(term.relative_index[0:space_size]) == 0:
                hopping = {'relative_index': term.relative_index[0:space_size], 'from_id': term.to_id,
                           'to_id': term.from_id, 'hopping_energy': np.conj(np.transpose(hopping_energy))}
                hoppings.append(hopping)
            # if the unit cell [i, j] is different than [0, 0] and also -[i, j] hoppings with opposite direction
            if np.linalg.norm(term.relative_index[0:space_size]):
                hopping = {'relative_index': -term.relative_index[0:space_size], 'from_id': term.to_id,
                           'to_id': term.from_id, 'hopping_energy': np.conj(np.transpose(hopping_energy))}
                hoppings.append(hopping)

    orbital_from = []
    orbital_to = []
    orbital_hop = []
    # number of orbitals before i-th sublattice, where is is the array index
    orbitals_before = np.cumsum(num_orbitals) - num_orbitals
    # iterate through all hoppings, and define unique orbital hoppings
    # orbital_to in unit cell [i, j] is defined  as [i, j] x [1, 3] + relative_orbital_num*3**2 2D
    # orbital_to in unit cell [i, j, k] is defined  as [i, j, k] x [1, 3, 9] + relative_orbital_num*3**3 3D
    # relative index of orbital_from is unique as only hoppings from the orbitals in the initial unit cell are exported
    for h in hoppings:
        # The destination packs as orbital * 3**D + sum_d (n_d + 1) * 3**d, so
        # the cell field is exactly D base-3 digits. A component of 2 carries
        # into the digit above -- for the last direction, the ORBITAL field --
        # giving a valid file describing a different Hamiltonian. The
        # structural-disorder path already refuses this; this one did not.
        relative_index = np.asarray(h['relative_index'])
        if np.any(np.abs(relative_index) > 1):
            raise SystemExit(
                'Hopping out of range: relative_index {} reaches beyond the '
                'first-neighbour unit cell.\n'
                '  KITE can only represent hoppings whose relative_index has '
                'every component in -1, 0, +1.\n'
                '  This is a property of the file format, not a tunable limit: '
                'the destination cell is stored as D base-3 digits, so a '
                'component of 2 overflows into the orbital field and silently '
                'produces a different Hamiltonian.\n'
                '  Raising NGHOSTS does not help -- that is the halo depth, not '
                'the width of the address.\n'
                '  Use a larger unit cell so the bond becomes a '
                'first-neighbour one.'.format(relative_index.tolist()))

        hopping_energy = h['hopping_energy']
        it = np.nditer(hopping_energy, flags=['multi_index'])
        while not it.finished:
            relative_move = np.dot(h['relative_index'] + 1,
                                   3 ** np.linspace(0, space_size - 1, space_size, dtype=np.int32))
            # if hopping_energy.size > 1:
            orbital_from.append(orbitals_before[h['from_id']] + it.multi_index[0])
            orbital_to.append(relative_move + (orbitals_before[h['to_id']] + it.multi_index[1]) * 3 ** space_size)
            # else:
            #     orbital_from.append(h['from_id'])
            #     orbital_to.append(relative_move + h['to_id'] * 3 ** space_size)

            orbital_hop.append(it[0] if complx else np.real(it[0]))

            it.iternext()

    # extract t - hoppings where each row corresponds to hopping from row number orbital and d - for each hopping it's
    # unique identifier
    t_list = []
    d_list = []
    # make a sparse matrix from orbital_hop, and (orbital_from, orbital_to) as it's easier to take nonzero hoppings from
    # sparse matrix
    matrix = coo_matrix((orbital_hop, (orbital_from, orbital_to)),
                        shape=(np.max(orbital_from) + 1, np.max(orbital_to) + 1))
    # num_hoppings is a vector where each value corresponds to num of hoppings from orbital equal to it's index
    num_hoppings = np.zeros(matrix.shape[0])
    # iterate through all rows of matrix, number of row = number of orbital from

    for i in range(matrix.shape[0]):
        # all hoppings from orbital i
        row_mat = matrix.getrow(i)
        # number of hoppings from orbital i
        num_hoppings[i] = row_mat.size

        t_list.append(row_mat.data)
        d_list.append(row_mat.indices)

    # fix the size of hopping and distance matrices, where the number of columns is max number of hoppings
    max_hop = int(np.max(num_hoppings))
    d = np.zeros((matrix.shape[0], max_hop))
    t = np.zeros((matrix.shape[0], max_hop), dtype=matrix.data.dtype)
    for i_row, d_row in enumerate(d_list):
        t_row = t_list[i_row]
        d[i_row, :len(d_row)] = d_row
        t[i_row, :len(t_row)] = t_row

    f = hp.File(filename, 'w')

    f.create_dataset('IS_COMPLEX', data=complx, dtype='u4')
    # precision of hamiltonian float, double, long double
    f.create_dataset('PRECISION', data=config.prec, dtype='u4')
    # number of repetitions in each of the directions
    leng = config.leng
    if len(leng) != space_size:
        raise SystemExit('Select number of unit cells accordingly with the number of dimensions of your system!')
    f.create_dataset('L', data=leng, dtype='u4')
    # periodic boundary conditions, 0 - no, 1 - yes.
    bound, Twists = config.bound
    if len(bound) != space_size:
        raise SystemExit('Select boundary condition accordingly with the number of dimensions of your system!')
    if len(bound) == 3:
        bound_Name = [" ", " ", " "]
        for i in range(len(bound)):
            if bound[i] == 0:
                bound_Name[i] = "Open"
            if bound[i] == 1:
                if Twists[0]==0 and Twists[1] == 0 and Twists[2] == 0:
                    bound_Name[i] = "Periodic"
                else:
                    bound_Name[i] = "Fixed Twisted"
            if bound[i] == 2:
                bound_Name[i] = "Random Twisted"
        print('\nBoundary conditions along the lattice vectors are set to:\n ')
        print("a1:",bound_Name[0],"    a2:",bound_Name[1],"    a3:",bound_Name[2], '\n')

    if len(bound) == 2:
        bound_Name = [" ", " "]
        for i in range(len(bound)):
            if bound[i] == 0:
                bound_Name[i] = "Open"
            if bound[i] == 1:
                if Twists[0]==0 and Twists[1] == 0:
                    bound_Name[i] = "Periodic"
                else:
                    bound_Name[i] = "Fixed Twisted"
            if bound[i] == 2:
                bound_Name[i] = "Random Twisted"
        print('\nBoundary conditions along the lattice vectors are set to:\n ')
        print("a1:",bound_Name[0],"    a2:",bound_Name[1], '\n')
    f.create_dataset('Boundaries', data=bound, dtype='u4')
    f.create_dataset('BoundaryTwists', data=Twists, dtype=float) # JPPP Values of the Fixed Boundary Twists


    print('\n##############################################################################\n')
    print('DECOMPOSITION:\n')
    domain_dec = config.div
    if len(domain_dec) != space_size:
        # worst case 1 selected 3D case
        domain_dec.extend([1, 1])
        print('WARNING: Select number of decomposition parts accordingly with the number of dimensions '
              'of your system! They are chosen automatically to be {}.'.format(domain_dec[0:space_size]))
    # number of divisions of the in each direction of hamiltonian. nx x ny = num_threads
    print('\nChosen number of decomposition parts is:', domain_dec[0:space_size], '.'
          '\nINFO: this product will correspond to the total number of threads. '
          '\nYou should choose at most the number of processor cores you have.'
          '\nWARNING: System size need\'s to be an integer multiple of \n'
          '[TILE * ', domain_dec, '] '
          '\nwhere TILE is selected when compiling the C++ code. \n')

    f.create_dataset('Divisions', data=domain_dec[0:space_size], dtype='u4')
    # space dimension of the lattice 1D, 2D, 3D
    f.create_dataset('DIM', data=space_size, dtype='u4')
    # lattice vectors. Size is same as DIM
    # Single precision on purpose: the vectors set bond directions and the cell
    # area to about seven significant figures, far finer than any model
    # parameter. KITEx reads the field as double (LatticeStructure.cpp:25).
    f.create_dataset('LattVectors', data=vectors, dtype=np.float32)
    # position for each atom
    f.create_dataset('OrbPositions', data=position, dtype=np.float64)
    # total number of orbitals
    f.create_dataset('NOrbitals', data=np.sum(num_orbitals), dtype='u4')
    # scaling factor for the hopping parameters
    f.create_dataset('EnergyScale', data=config.energy_scale, dtype=np.float64)
    # shift factor for the hopping parameters
    f.create_dataset('EnergyShift', data=config.energy_shift, dtype=np.float64)
    # seed for hamiltonian
    f.create_dataset('Seed0', data=config.seed_h, dtype='u4')
    # seed for random vectors
    f.create_dataset('Seed1', data=config.seed_v, dtype='u4')
    # Hamiltonian group
    grp = f.create_group('Hamiltonian')
    # Hamiltonian group
    grp.create_dataset('NHoppings', data=num_hoppings, dtype='u4')
    # distance
    grp.create_dataset('d', data=d, dtype='i4')
    # custom pot
    grp.create_dataset('CustomLocalEnergy', data=localEn, dtype=int)
    # custom pot
    grp.create_dataset('PrintCustomLocalEnergy', data=printlocalEn, dtype=int)
    # custom pot redux
    grp.create_dataset('CustomLocalPotential', data=config._check_custom_potential, dtype=int)

    if complx:
        # hoppings
        grp.create_dataset('Hoppings', data=(t.astype(config.type)) / config.energy_scale)
    else:
        # hoppings
        grp.create_dataset('Hoppings', data=(t.real.astype(config.type)) / config.energy_scale)
    # magnetic field
    if modification.magnetic_field or modification.flux:
        print('\n##############################################################################\n')
        print('MAGNETIC FIELD:\n')

        # find the minimum commensurate magnetic field
        hbar = 6.58211899 * 10 ** -16  #: [eV*s]
        phi0 = 2 * np.pi * hbar  #: [V*s] flux quantum
        # np.cross stopped accepting 2-component vectors in NumPy 2.5 (deprecated in
        # 2.0). Padding to three components is the replacement NumPy itself names, and
        # reproduces exactly what it used to return for them -- the z-component
        # a1_x*a2_y - a1_y*a2_x -- so a 2D lattice gets the same area it always did.
        # The 3D case is unaffected: padding a 3-vector to 3 leaves it alone.
        a1, a2 = (np.pad(np.asarray(v, dtype=float), (0, 3 - len(v)))
                  for v in (vectors[0, :], vectors[1, :]))
        unit_cell_area = np.linalg.norm(np.cross(a1, a2)) * 1e-18
        magnetic_field_min = phi0 / (leng[1] * unit_cell_area)
        print('For a selected system size, minimum field is: ', magnetic_field_min)

        multiply_bmin = 0
        if modification.magnetic_field:
            multiply_bmin = int(round(modification.magnetic_field / magnetic_field_min))

            if multiply_bmin == 0:
                raise SystemExit('The system is to small for a desired field.')
            print('Closest_field to the one you selected is {:.2f} T'.format(
                multiply_bmin * magnetic_field_min))

        if modification.flux:
            # multiply_bmin = int(round(modification.flux * leng[1]))
            multiply_bmin = float(modification.flux * leng[1])
            # if multiply_bmin == 0:
            #     raise SystemExit('The system is to small for a desired field.')
            # print('Closest_field to the one you selected is {:.2f} T which in the terms of flux quantum is {:.2f}'.
                  # format(multiply_bmin * magnetic_field_min, multiply_bmin / leng[1]))
            print('Selected field is {:.2f} T'.format(multiply_bmin * magnetic_field_min))
        # grp.create_dataset('MagneticFieldMul', data=int(multiply_bmin), dtype='u4')
        grp.create_dataset('MagneticFieldMul', data=multiply_bmin, dtype='f8')
        print('\n##############################################################################\n')

    grp_dis = grp.create_group('Disorder')

    if disorder:
        # Never given an add_disorder() call, _orbital stays an empty list and
        # the comparison below raises a TypeError naming neither cause.
        if len(np.asarray(disorder._orbital).shape) < 2:
            raise SystemExit(
                'Disorder: the Disorder object passed to config_system has no '
                'disorder in it.\n'
                '  Call add_disorder() on it before exporting, for example:\n'
                "      disorder.add_disorder('A', 'Uniform', 0.0, 0.1)\n"
                '  Or omit the disorder= argument entirely for a clean system.')
        present = disorder._orbital > -1
        len_orb = np.max(np.sum(present, axis=0))
        disorder._orbital = disorder._orbital[0:len_orb, :]

        grp_dis.create_dataset('OnsiteDisorderModelType', data=disorder._type_id, dtype=np.int32)
        grp_dis.create_dataset('OrbitalNum', data=disorder._orbital, dtype=np.int32)
        # no need to substract config.energy_scale from mean value as it's already subtracted once from onsite energy
        grp_dis.create_dataset('OnsiteDisorderMeanValue',
                               data=(np.array(disorder._mean)) / config.energy_scale,
                               dtype=np.float64)
        grp_dis.create_dataset('OnsiteDisorderMeanStdv', data=np.array(disorder._stdv) / config.energy_scale,
                               dtype=np.float64)
    else:
        grp_dis.create_dataset('OnsiteDisorderModelType', (1, 0))
        grp_dis.create_dataset('OrbitalNum', (1, 0))
        grp_dis.create_dataset('OnsiteDisorderMeanValue', (1, 0))
        grp_dis.create_dataset('OnsiteDisorderMeanStdv', (1, 0))

    grp_dis_vac = grp.create_group('Vacancy')
    idx_vacancy = 0
    grp_dis = grp.create_group('StructuralDisorder')

    if disorder_structural:

        if isinstance(disorder_structural, list):
            num_dis = len(disorder_structural)
        else:
            num_dis = 1
            disorder_structural = [disorder_structural]

        for idx in range(num_dis):

            disorder_struct = disorder_structural[idx]

            fixed_positions = disorder_struct._position

            system_l = config._length
            Lx = system_l[0]
            Ly = 1
            Lz = 1

            if len(system_l) == 2:
                Ly = system_l[1]
            elif len(system_l) == 3:
                Ly = system_l[1]
                Lz = system_l[2]

            for item in fixed_positions:
                if item.shape[1] != space_size:
                    raise SystemExit('The position of the structural disorder should be selected with the '
                                     'relative index of length {}'.format(space_size))

            # Check if pos cell is valid
            if space_size == 1:
                if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx for item in fixed_positions):
                    raise SystemExit('The position of the structural disorder should be selected within the relative '
                                     'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                     'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))
            if space_size == 2:
                if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                           for item in fixed_positions):
                    raise SystemExit('The position of the structural disorder should be selected within the relative '
                                     'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                     'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

            if space_size == 3:
                if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                           and 0 <= np.squeeze(np.asarray(item))[2] < Lz for item in fixed_positions):
                    raise SystemExit('The position of the structural disorder should be selected within the relative '
                                     'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                     'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

            # fixed_positions_index = [i, j, k] x [1, Lx, Lx*Ly]
            fixed_positions_index = np.asarray(np.dot(fixed_positions, np.array([1, Lx, Lx * Ly], dtype=np.int32)[0:space_size]),
                                    dtype=np.int32).reshape(-1)

            num_orb_vac = len(disorder_struct._orbital_vacancy)
            num_positions = len(fixed_positions_index)
            if num_orb_vac > 0:
                grp_dis_type = grp_dis_vac.create_group('Type{val}'.format(val=idx_vacancy))

                grp_dis_type.create_dataset('Orbitals', data=np.asarray(disorder_struct._orbital_vacancy,
                                                                                dtype=np.int32))

                if disorder_struct._exact_position:
                    grp_dis_type.create_dataset('FixPosition',
                                                data=np.asarray(fixed_positions_index,
                                                dtype=np.int32))
                else:
                    grp_dis_type.create_dataset('Concentration', data=disorder_struct._concentration,
                                                dtype=np.float64)
                grp_dis_type.create_dataset('NumOrbitals', data=num_orb_vac, dtype=np.int32)
                idx_vacancy += 1

            num_bond_disorder = 2 * disorder_struct._num_bond_disorder_per_type
            num_onsite_disorder = disorder_struct._num_onsite_disorder_per_type
            if num_bond_disorder or num_onsite_disorder:

                for idx_from, idx_to in zip(disorder_struct._rel_idx_from, disorder_struct._rel_idx_to):
                    distance_rel = np.asarray(idx_from) - np.asarray(idx_to)

                    rel_norm = np.linalg.norm(distance_rel)
                    if rel_norm > 1:
                        print('WARNING: hopping distance inside structural disorder exceed the nearest neighbour! \n'
                              'The NGHOST flag inside the C++ code has at least to be equal to the norm of '
                              'the relative distance, \n'
                              'which in this case is between cells {} and {}'.format(idx_from, idx_to))

                # Type idx
                grp_dis_type = grp_dis.create_group('Type{val}'.format(val=idx))

                if disorder_struct._exact_position:

                    grp_dis_type.create_dataset('FixPosition',
                                                data=np.asarray(fixed_positions_index,
                                                dtype=np.int32))

                else:
                    # Concentration of this type
                    grp_dis_type.create_dataset('Concentration', data=np.asarray(disorder_struct._concentration),
                                                dtype=np.float64)
                # Number of bond disorder
                grp_dis_type.create_dataset('NumBondDisorder',
                                            data=np.asarray(num_bond_disorder),
                                            dtype=np.int32)
                # Number of onsite disorder
                grp_dis_type.create_dataset('NumOnsiteDisorder',
                                            data=np.asarray(num_onsite_disorder),
                                            dtype=np.int32)

                # Node of the bond disorder from
                grp_dis_type.create_dataset('NodeFrom', data=np.asarray(disorder_struct._nodes_from).flatten(),
                                            dtype=np.int32)
                # Node of the bond disorder to
                grp_dis_type.create_dataset('NodeTo', data=np.asarray(disorder_struct._nodes_to).flatten(),
                                            dtype=np.int32)
                # Node of the onsite disorder
                grp_dis_type.create_dataset('NodeOnsite', data=np.asarray(disorder_struct._nodes_onsite),
                                            dtype=np.int32)

                # Num nodes
                grp_dis_type.create_dataset('NumNodes', data=disorder_struct._num_nodes, dtype=np.int32)
                # Orbital mapped for this node
                grp_dis_type.create_dataset('NodePosition', data=np.asarray(disorder_struct._node_orbital),
                                            dtype=np.uint32)

                # Onsite disorder energy
                grp_dis_type.create_dataset('U0',
                                            data=np.asarray(disorder_struct._disorder_onsite).real.astype(
                                                 config.type) / config.energy_scale)
                # Bond disorder hopping
                disorder_hopping = disorder_struct._disorder_hopping
                if complx:
                    # hoppings
                    grp_dis_type.create_dataset('Hopping',
                                                data=np.asarray(disorder_hopping).astype(
                                                     config.type).flatten() / config.energy_scale)
                else:
                    # hoppings
                    grp_dis_type.create_dataset('Hopping',
                                                data=np.asarray(disorder_hopping).real.astype(
                                                     config.type).flatten() / config.energy_scale)

    # Calculation function defined with num_moments, num_random vectors, and num_disorder etc. realisations
    grpc = f.create_group('Calculation')
    if calculation.get_dos:
        grpc_p = grpc.create_group('dos')

        moments, random, point, dis, temp, direction = [], [], [], [], [], []
        for single_dos in calculation.get_dos:
            moments.append(single_dos['num_moments'])
            random.append(single_dos['num_random'])
            point.append(single_dos['num_points'])
            dis.append(single_dos['num_disorder'])

        if len(calculation.get_dos) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=moments, dtype=np.int32)
        grpc_p.create_dataset('NumRandoms', data=random, dtype=np.int32)
        grpc_p.create_dataset('NumPoints', data=point, dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=dis, dtype=np.int32)

    if calculation.get_ldos:
        grpc_p = grpc.create_group('ldos')

        single_ldos = calculation.get_ldos[0]
        moments = single_ldos['num_moments']
        energy = single_ldos['energy']
        position = single_ldos['position']
        sublattice = single_ldos['sublattice']
        dis = single_ldos['num_disorder']

        if len(calculation.get_ldos) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')

        position = np.squeeze(position)
        len_pos = np.array(position).shape[0]

        if isinstance(sublattice, list):
            len_sub = len(sublattice)
        else:
            len_sub = 1
            sublattice = [sublattice]

        if len_pos != len_sub and (len_pos != 1 and len_sub != 1):
            raise SystemExit('Number of sublattices and number of positions should either have the same '
                             'length or should be specified as a single value! Choose them accordingly.')

        # get the names and sublattices from the lattice
        names, sublattices_all = zip(*lattice.sublattices.items())

        # convert relative index and sublattice to orbital number
        orbitals = []
        system_l = config._length
        Lx = system_l[0]
        Ly = 1
        Lz = 1

        if len(system_l) == 2:
            Ly = system_l[1]
        elif len(system_l) == 3:
            Ly = system_l[1]
            Lz = system_l[2]

        for item in position:
            if item.shape[1] != space_size:
                raise SystemExit('The probing position for the LDOS should be selected with the '
                                 'relative index of length {}'.format(space_size))

        # Check if pos cell is valid
        if space_size == 1:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx for item in position):
                raise SystemExit('The probing position for the LDOS should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))
        if space_size == 2:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                       for item in position):
                raise SystemExit('The probing position for the LDOS should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

        if space_size == 3:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                       and 0 <= np.squeeze(np.asarray(item))[2] < Lz for item in position):
                raise SystemExit('The probing position for the LDOS should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

        # fixed_positions_index = [i, j, k] x [1, Lx, Lx*Ly]
        fixed_positions = np.asarray(np.dot(position, np.array([1, Lx, Lx * Ly], dtype=np.int32)[0:space_size]),
                          dtype=np.int32).reshape(-1)
        # num_positions_ldos = fixed_positions.shape[0]
        for sub in sublattice:

            if sub not in names:
                raise SystemExit('Desired sublattice for LDOS calculation doesn\'t exist in the chosen lattice! ')

            indx = names.index(sub)
            lattice_sub = sublattices_all[indx]
            sub_id = lattice_sub.alias_id
            it = np.nditer(lattice_sub.energy, flags=['multi_index'])

            # orbit_idx = [i, j, k] x [1, Lx, Lx*Ly] + orbital * Lx*Ly*Lz
            while not it.finished:
                orbit = int(orbitals_before[sub_id] + it.multi_index[0])
                orbitals.append(orbit)
                it.iternext()
        # num_orbitals = np.asarray(orbitals).shape[0]
        if len(calculation.get_ldos) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=moments, dtype=np.int32)
        grpc_p.create_dataset('Energy', data=(np.asarray(energy) - config.energy_shift) / config.energy_scale, dtype=np.float32)
        if len_sub != len_pos:
            grpc_p.create_dataset('Orbitals', data=np.tile(np.asarray(orbitals),len_pos).reshape(-1), dtype=np.int32)
            grpc_p.create_dataset('FixPosition', data=np.repeat(np.asarray(fixed_positions),len_sub), dtype=np.int32)
        else:
            grpc_p.create_dataset('Orbitals', data=np.asarray(orbitals), dtype=np.int32)
            grpc_p.create_dataset('FixPosition', data=np.asarray(fixed_positions), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=dis, dtype=np.int32)

        operator_labels = single_ldos['operators']
        if operator_labels:
            grpc_p.create_dataset('Operators', data=operator_labels, dtype=hp.string_dtype(encoding='utf-8'))
            grpc_p.create_dataset('OperatorPositions', data=np.asarray(fixed_positions), dtype=np.int32)
            grpc_op = grpc.create_group('ldos/CustomOperators')
            for label in operator_labels:
                operator = calculation._custom_operator_collection[label]
                grpc_op.create_dataset(label, data=np.asarray(operator).astype(config.type))

    if calculation.get_ldos_map:
        grpc_p = grpc.create_group('ldos_map')
        grpc_p.create_dataset('Energy', data = np.asarray(calculation._ldos_map[0]['energy']), dtype = np.float64)
        grpc_p.create_dataset('Sigma', data = np.asarray(calculation._ldos_map[0]['sigma']), dtype = np.float64)
        grpc_p.create_dataset('NumVectors', data = np.asarray(calculation._ldos_map[0]['vectors']), dtype = np.int32)
        grpc_p.create_dataset('Coef_ID', data = np.asarray(calculation._ldos_map[0]['coef_id']), dtype = np.int32)

        operator_labels = calculation._ldos_map[0]['operators']
        if operator_labels:
            grpc_p.create_dataset('Operators', data=operator_labels, dtype=hp.string_dtype(encoding='utf-8'))
            grpc_op = grpc.create_group('ldos_map/CustomOperators')
            for label in operator_labels:
                operator = calculation._custom_operator_collection[label]
                grpc_op.create_dataset(label, data=np.asarray(operator).astype(config.type))

    if calculation.get_spectral_map:
        grpc_p = grpc.create_group('spectral_map')
        grpc_p.create_dataset('Energy', data = np.asarray(calculation._spectral_map[0]['energy']), dtype = np.float64)
        grpc_p.create_dataset('Sigma', data = np.asarray(calculation._spectral_map[0]['sigma']), dtype = np.float64)
        grpc_p.create_dataset('NumVectors', data = np.asarray(calculation._spectral_map[0]['vectors']), dtype = np.int32)
        grpc_p.create_dataset('Coef_ID', data = np.asarray(calculation._spectral_map[0]['coef_id']), dtype = np.int32)

    if calculation.get_arpes:
        grpc_p = grpc.create_group('arpes')

        moments, k_vector, dis, spinor = [], [], [], []
        for single_arpes in calculation.get_arpes:
            moments.append(single_arpes['num_moments'])
            k_vector.append(single_arpes['k_vector'])
            dis.append(single_arpes['num_disorder'])
            spinor.append(single_arpes['weight'])


        # Get the k vectors written in terms of the reciprocal lattice vectors
        k_vector = np.asmatrix(np.asarray(k_vector))
        k_vector_rel = k_vector@vectors.transpose()/np.pi/2

        if len(calculation.get_arpes) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=moments, dtype=np.int32)
        grpc_p.create_dataset('k_vector', data=np.asmatrix(np.asarray(k_vector_rel)), dtype=np.float32)
        grpc_p.create_dataset('NumDisorder', data=dis, dtype=np.int32)
        grpc_p.create_dataset('OrbitalWeights', data=np.asmatrix(np.asarray(spinor)).astype(config.type))

    if calculation.get_gaussian_wave_packet:
        grpc_p = grpc.create_group('gaussian_wave_packet')

        num_moments, num_points, num_disorder, spinor, width, k_vector, \
                                                                        mean_value = [], [], [], [], [], [], []
        # Only one of the two is set by the user; the other is derived here, once the
        # energy scale is final -- it is not known when the calculation is declared,
        # because an unset spectrum_range is estimated further up.
        timestep, timestep_physical = [], []
        for single_gauss_wavepacket in calculation.get_gaussian_wave_packet:
            num_moments.append(single_gauss_wavepacket['num_moments'])
            num_points.append(single_gauss_wavepacket['num_points'])
            num_disorder.append(single_gauss_wavepacket['num_disorder'])
            spinor.append(single_gauss_wavepacket['spinor'])
            width.append(single_gauss_wavepacket['width'])
            k_vector.append(single_gauss_wavepacket['k_vector'])
            mean_value.append(single_gauss_wavepacket['mean_value'])
            step = single_gauss_wavepacket['timestep']
            step_physical = single_gauss_wavepacket['timestep_physical']
            if step is None:
                step = step_physical * config.energy_scale
            else:
                step_physical = step / config.energy_scale
            timestep.append(step)
            timestep_physical.append(step_physical)
        if len(calculation.get_gaussian_wave_packet) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=num_moments, dtype=np.int32)
        grpc_p.create_dataset('NumPoints', data=num_points, dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=num_disorder, dtype=np.int32)
        grpc_p.create_dataset('mean_value', data=mean_value, dtype=np.int32)
        grpc_p.create_dataset('width', data=width, dtype=np.float32)
        # One amplitude per orbital of the unit cell. KITEx sizes the buffer
        # Zero(r.Orb, n_k) and reads into it (SimulationGaussianWavePacket.cpp:113),
        # so a mismatched row seeds the wrong orbitals instead of failing.
        spinor_arr = np.asmatrix(np.asarray(spinor)).astype(config.type)
        if spinor_arr.shape[1] != total_orbitals:
            raise SystemExit(
                'gaussian_wave_packet: spinor has {} component(s) but the lattice '
                'has {} orbital(s) per unit cell.\n'
                '  The spinor gives the amplitude on each orbital of one unit cell, '
                'so it must have exactly one entry per orbital, in the order the '
                'sublattices were added.\n'
                '  Got shape {}.'.format(
                    spinor_arr.shape[1], total_orbitals, tuple(spinor_arr.shape)))
        grpc_p.create_dataset('spinor', data=spinor_arr)
        grpc_p.create_dataset('k_vector', data=np.asmatrix(np.asarray(k_vector)), dtype=np.float32)
        grpc_p.create_dataset('timestep', data=timestep, dtype=np.float32)
        # KITEx reads `timestep` only; this one is for post-processing, so the physical
        # time axis does not have to be rebuilt by hand from EnergyScale. float64 because
        # nothing in C++ reads it, and it is the axis analytic comparisons are made on.
        grpc_p.create_dataset('timestep_physical', data=timestep_physical, dtype=np.float64)

        operator_labels = calculation.get_gaussian_wave_packet[0]['operators']
        if operator_labels:
            grpc_p.create_dataset('Operators', data=operator_labels, dtype=hp.string_dtype(encoding='utf-8'))
            grpc_op = grpc.create_group('gaussian_wave_packet/CustomOperators')
            for label in operator_labels:
                operator = calculation._custom_operator_collection[label]
                grpc_op.create_dataset(label, data=np.asarray(operator).astype(config.type))

    if calculation.get_localized_wave_packet:
        grpc_p = grpc.create_group('localized_wave_packet')

        initial_pos = np.asarray(calculation.get_localized_wave_packet[0]['initial_pos'])
        width = calculation.get_localized_wave_packet[0]['width']
        wavevector = calculation.get_localized_wave_packet[0]['initial_wavevector']
        if width > 0 and wavevector is None:
            raise SystemExit('Provide a valid wavevector for the gaussian wave packet.')
        if wavevector is None:
            wavevector = np.zeros(len(initial_pos) - 1)
        if np.array(wavevector).shape != (len(initial_pos) - 1,):
            raise SystemExit(
                f"InitialWaveVector must have {len(initial_pos) - 1} components, "
                f"but got shape {wavevector.shape}."
            )

        grpc_p.create_dataset('Time', 
                              data = np.asarray(calculation.get_localized_wave_packet[0]['time']), 
                              dtype = np.float32
        )
        grpc_p.create_dataset('Measurements', 
                              data = np.asarray(calculation.get_localized_wave_packet[0]['num_measures']), 
                              dtype = np.uint32
        )
        grpc_p.create_dataset('InitialPos', 
                              data=initial_pos.astype(np.float32)
        )
        grpc_p.create_dataset('NumSpectralMoments', 
                              data = np.asarray(calculation.get_localized_wave_packet[0]['num_moments']), 
                              dtype = np.uint32
        )
        grpc_p.create_dataset('Width', 
                              data = np.asarray(width), 
                              dtype = np.float32
        )
        grpc_p.create_dataset('InitialWaveVector', 
                              data=np.asarray(wavevector)
                              .astype(np.float32)
        )

        energy_window = calculation.get_localized_wave_packet[0]['energy_window']

        grpc_p.create_dataset('EnergyWindow', 
                            data=np.asarray(energy_window)
                            .astype(np.float32)
        )

        probes = calculation.get_localized_wave_packet[0]['probes']

        if probes is None:
            probes = np.empty((0, len(initial_pos)), dtype=np.uint64)
        else:
            probes = np.asarray(probes, dtype=np.uint64)

            if probes.ndim == 1:
                probes = probes.reshape(1, -1)

            if probes.shape[1] != len(initial_pos):
                raise SystemExit(
                    f"Each probe must have {len(initial_pos)} coordinates, "
                    f"but got shape {probes.shape}."
                )

        n_probes = probes.shape[0]

        grpc_p.create_dataset(
            'NumProbes',
            data=np.asarray(n_probes),
            dtype=np.uint64
        )

        if n_probes > 0:
            grpc_p.create_dataset(
                'ProbeCoordinates',
                data=probes.T,
                dtype=np.uint64
            )

        sample_start = int(calculation.get_localized_wave_packet[0]['sample_start'])
        sample_L = int(calculation.get_localized_wave_packet[0]['sample_L'])

        if sample_start < 0 or sample_L < 0:
            raise SystemExit(
                "For localized_wave_packet with clean leads, provide valid "
                "sample_start and sample_L values."
            )

        grpc_p.create_dataset(
            'SampleStart',
            data=np.asarray(sample_start),
            dtype=np.uint64
        )

        grpc_p.create_dataset(
            'SampleLength',
            data=np.asarray(sample_L),
            dtype=np.uint64
        )

    if calculation.get_conductivity_dc:
        grpc_p = grpc.create_group('conductivity_dc')

        moments, random, point, dis, temp, direction = [], [], [], [], [], []
        for single_cond_dc in calculation.get_conductivity_dc:
            moments.append(single_cond_dc['num_moments'])
            random.append(single_cond_dc['num_random'])
            point.append(single_cond_dc['num_points'])
            dis.append(single_cond_dc['num_disorder'])
            temp.append(single_cond_dc['temperature'])
            direction.append(single_cond_dc['direction'])

        if len(calculation.get_conductivity_dc) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=np.asarray(moments), dtype=np.int32)
        grpc_p.create_dataset('NumRandoms', data=np.asarray(random), dtype=np.int32)
        grpc_p.create_dataset('NumPoints', data=np.asarray(point), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=np.asarray(dis), dtype=np.int32)
        grpc_p.create_dataset('Temperature', data=np.asarray(temp) / config.energy_scale, dtype=np.float64)
        grpc_p.create_dataset('Direction', data=np.asarray(direction), dtype=np.int32)

    if calculation.get_conductivity_optical:
        grpc_p = grpc.create_group('conductivity_optical')

        moments, random, point, dis, temp, direction = [], [], [], [], [], []
        for single_cond_opt in calculation.get_conductivity_optical:
            moments.append(single_cond_opt['num_moments'])
            random.append(single_cond_opt['num_random'])
            point.append(single_cond_opt['num_points'])
            dis.append(single_cond_opt['num_disorder'])
            temp.append(single_cond_opt['temperature'])
            direction.append(single_cond_opt['direction'])

        if len(calculation.get_conductivity_optical) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=np.asarray(moments), dtype=np.int32)
        grpc_p.create_dataset('NumRandoms', data=np.asarray(random), dtype=np.int32)
        grpc_p.create_dataset('NumPoints', data=np.asarray(point), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=np.asarray(dis), dtype=np.int32)
        grpc_p.create_dataset('Temperature', data=np.asarray(temp) / config.energy_scale, dtype=np.float64)
        grpc_p.create_dataset('Direction', data=np.asarray(direction), dtype=np.int32)

    if calculation.get_conductivity_optical_nonlinear:
        grpc_p = grpc.create_group('conductivity_optical_nonlinear')

        moments, random, point, dis, temp, direction, special = [], [], [], [], [], [], []
        for single_cond_opt_non in calculation.get_conductivity_optical_nonlinear:
            moments.append(single_cond_opt_non['num_moments'])
            random.append(single_cond_opt_non['num_random'])
            point.append(single_cond_opt_non['num_points'])
            dis.append(single_cond_opt_non['num_disorder'])
            temp.append(single_cond_opt_non['temperature'])
            direction.append(single_cond_opt_non['direction'])
            special.append(single_cond_opt_non['special'])

        if len(calculation.get_conductivity_optical_nonlinear) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=np.asarray(moments), dtype=np.int32)
        grpc_p.create_dataset('NumRandoms', data=np.asarray(random), dtype=np.int32)
        grpc_p.create_dataset('NumPoints', data=np.asarray(point), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=np.asarray(dis), dtype=np.int32)
        grpc_p.create_dataset('Temperature', data=np.asarray(temp) / config.energy_scale, dtype=np.float64)
        grpc_p.create_dataset('Direction', data=np.asarray(direction), dtype=np.int32)
        grpc_p.create_dataset('Special', data=np.asarray(special), dtype=np.int32)

    if calculation.get_singleshot_conductivity_dc:
        grpc_p = grpc.create_group('singleshot_conductivity_dc')

        moments, random, dis, energies, eta, direction, preserve_disorder = [], [], [], [], [], [], []

        for single_singlshot_cond in calculation.get_singleshot_conductivity_dc:

            energy_ = single_singlshot_cond['energy']
            eta_ = single_singlshot_cond['eta']
            preserve_disorder_ = single_singlshot_cond['preserve_disorder']
            moments_ = single_singlshot_cond['num_moments']

            # get the lengts
            len_en = energy_.size
            len_eta = eta_.size
            len_preserve_dis = preserve_disorder_.size
            len_moments = moments_.size

            lengths = np.array([len_en, len_eta, len_preserve_dis, len_moments])

            # find the max length
            max_length = np.max(lengths)

            # check if lenghts are consistent
            if (len_en != max_length and len_en != 1) or (len_eta != max_length and len_eta != 1) or \
                    (len_preserve_dis != max_length and len_preserve_dis != 1) or \
                    (len_moments != max_length and len_moments != 1):
                raise SystemExit('Number of moments, eta, energy and preserve_disorder should either have the same '
                                 'length or specified as a single value! Choose them accordingly.')

            # make all lists equal in length
            if len_en == 1:
                energy_ = np.repeat(energy_, max_length)
            if len_eta == 1:
                eta_ = np.repeat(eta_, max_length)
            if len_preserve_dis == 1:
                preserve_disorder_ = np.repeat(preserve_disorder_, max_length)
            if len_moments == 1:
                moments_ = np.repeat(moments_, max_length)

            moments.append(moments_)
            energies.append(energy_)
            eta.append(eta_)
            random.append(single_singlshot_cond['num_random'])
            dis.append(single_singlshot_cond['num_disorder'])
            direction.append(single_singlshot_cond['direction'])
            preserve_disorder.append(preserve_disorder_)

        if len(calculation.get_singleshot_conductivity_dc) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=np.asarray(moments), dtype=np.int32)
        grpc_p.create_dataset('NumRandoms', data=np.asarray(random), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=np.asarray(dis), dtype=np.int32)
        grpc_p.create_dataset('Energy', data=(np.asarray(energies) - config.energy_shift) / config.energy_scale,
                              dtype=np.float64)
        grpc_p.create_dataset('Gamma', data=np.asarray(eta) / config.energy_scale, dtype=np.float64)
        grpc_p.create_dataset('Direction', data=np.asarray(direction), dtype=np.int32)
        grpc_p.create_dataset('PreserveDisorder', data=np.asarray(preserve_disorder).astype(int), dtype=np.int32)

    if calculation.get_custom_one:
        grpc_p = grpc.create_group('CustomOne')
        grpc_op = grpc.create_group('CustomOne/CustomOperators')
        grpc_p.create_dataset('NumVectors', data = np.asarray(calculation._custom_one[0]['num_random']), dtype = np.int32)
        grpc_p.create_dataset('NumDisorder', data = np.asarray(calculation._custom_one[0]['num_disorder']), dtype = np.int32)
        grpc_p.create_dataset('NumMoments', data = np.asarray(calculation._custom_one[0]['num_moments']), dtype = np.int32)
        grpc_p.create_dataset('NumVelocities', data = np.asarray(calculation._custom_one[0]['num_velocities']), dtype = np.int32)

        grpc_p.create_dataset('Coefficients', data = np.asarray(calculation._custom_one[0]['coefs']).astype(np.complex64))
        grpc_p.create_dataset('NumCoefficients', data = len(calculation._custom_one[0]['coefs']), dtype = np.int32)
        grpc_p.create_dataset('Operators', data = calculation._custom_one[0]['operators'], dtype = hp.string_dtype(encoding='utf-8'))

        for label, operator in calculation._custom_operator_collection.items():
            grpc_op.create_dataset(label, data = np.asarray(operator).astype(config.type))

    if calculation.get_custom_one_local:
        grpc_p = grpc.create_group('CustomOneLocal')
        grpc_op = grpc.create_group('CustomOneLocal/CustomOperators')

        single_local = calculation._custom_one_local[0]
        moments = single_local['num_moments']
        energy = single_local['energy']
        position = single_local['position']
        sublattice = single_local['sublattice']
        dis = single_local['num_disorder']
        coeffs = single_local['coefs']
        operat = single_local['operators']
        num_velocities_local = single_local['num_velocities']

        if len(calculation.get_custom_one_local) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')

        position = np.squeeze(position)
        len_pos = np.array(position).shape[0]

        if isinstance(sublattice, list):
            len_sub = len(sublattice)
        else:
            len_sub = 1
            sublattice = [sublattice]

        if len_pos != len_sub and (len_pos != 1 and len_sub != 1):
            raise SystemExit('Number of sublattices and number of positions should either have the same '
                             'length or should be specified as a single value! Choose them accordingly.')

        names, sublattices_all = zip(*lattice.sublattices.items())

        orbitals = []
        system_l = config._length
        Lx = system_l[0]
        Ly = 1
        Lz = 1

        if len(system_l) == 2:
            Ly = system_l[1]
        elif len(system_l) == 3:
            Ly = system_l[1]
            Lz = system_l[2]

        for item in position:
            if item.shape[1] != space_size:
                raise SystemExit('The probing position for the Local-Custom should be selected with the '
                                 'relative index of length {}'.format(space_size))

        if space_size == 1:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx for item in position):
                raise SystemExit('The probing position for the Local-Custom should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))
        if space_size == 2:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                       for item in position):
                raise SystemExit('The probing position for the Local-Custom should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

        if space_size == 3:
            if not all(0 <= np.squeeze(np.asarray(item))[0] < Lx and 0 <= np.squeeze(np.asarray(item))[1] < Ly
                       and 0 <= np.squeeze(np.asarray(item))[2] < Lz for item in position):
                raise SystemExit('The probing position for the Local-Custom should be selected within the relative '
                                 'coordinates [[0, {}],[0, {}],[0, {}]] with the relative index '
                                 'of length {}'.format(Lx - 1, Ly - 1, Lz - 1, space_size))

        fixed_positions = np.asarray(np.dot(position, np.array([1, Lx, Lx * Ly], dtype=np.int32)[0:space_size]),
                          dtype=np.int32).reshape(-1)
        for sub in sublattice:

            if sub not in names:
                raise SystemExit('Desired sublattice for Local-Custom calculation doesn\'t exist in the chosen lattice! ')

            indx = names.index(sub)
            lattice_sub = sublattices_all[indx]
            sub_id = lattice_sub.alias_id
            it = np.nditer(lattice_sub.energy, flags=['multi_index'])
            while not it.finished:
                orbit = int(orbitals_before[sub_id] + it.multi_index[0])
                orbitals.append(orbit)
                it.iternext()
        if len(calculation.get_custom_one_local) > 1:
            raise SystemExit('Only a single function request of each type is currently allowed. Please use another '
                             'configuration file for the same functionality.')
        grpc_p.create_dataset('NumMoments', data=moments, dtype=np.int32)
        grpc_p.create_dataset('Energy', data=(np.asarray(energy) - config.energy_shift) / config.energy_scale, dtype=np.float32)

        if len_sub != len_pos:
            grpc_p.create_dataset('Orbitals', data=np.tile(np.asarray(orbitals),len_pos).reshape(-1), dtype=np.int32)
            grpc_p.create_dataset('FixPosition', data=np.repeat(np.asarray(fixed_positions),len_sub), dtype=np.int32)
        else:
            grpc_p.create_dataset('Orbitals', data=np.asarray(orbitals), dtype=np.int32)
            grpc_p.create_dataset('FixPosition', data=np.asarray(fixed_positions), dtype=np.int32)
        grpc_p.create_dataset('NumDisorder', data=dis, dtype=np.int32)
        grpc_p.create_dataset('NumVelocities', data=np.asarray(num_velocities_local), dtype=np.int32)

        grpc_vtx = grpc_p.create_group(f'Vertex0')
        grpc_vtx.create_dataset('Coefficients', data = np.asarray(coeffs).astype(np.complex64))
        grpc_vtx.create_dataset('NumCoefficients', data = len(coeffs), dtype = np.int32)
        grpc_vtx.create_dataset('Operators', data = operat, dtype = hp.string_dtype(encoding='utf-8'))

        for label, operator in calculation._custom_operator_collection.items():
            grpc_op.create_dataset(label, data = np.asarray(operator).astype(config.type))

    if calculation.get_custom_two:
        grpc_p = grpc.create_group('CustomTwo')
        grpc_op = grpc.create_group('CustomTwo/CustomOperators')
        grpc_p.create_dataset('NumVectors', data = np.asarray(calculation._custom_two[0]['num_random']), dtype = np.int32)
        grpc_p.create_dataset('NumDisorder', data = np.asarray(calculation._custom_two[0]['num_disorder']), dtype = np.int32)
        grpc_p.create_dataset('NumPoints', data = np.asarray(calculation._custom_two[0]['num_points']), dtype = np.int32)
        grpc_p.create_dataset('Temperature', data=np.asarray(calculation._custom_two[0]['temperature']) / config.energy_scale, dtype=np.float64)
        grpc_p.create_dataset('NumVelocities', data = np.asarray(calculation._custom_two[0]['num_velocities']), dtype = np.int32)
        for i in range(calculation._custom_two[0]['rank']):
            grpc_vtx = grpc_p.create_group(f'Vertex{i:01d}')
            grpc_vtx.create_dataset('Coefficients', data = np.asarray(calculation._custom_two[0]['coefs'][i]).astype(np.complex64))
            grpc_vtx.create_dataset('NumCoefficients', data = len(calculation._custom_two[0]['coefs'][i]), dtype = np.int32)
            grpc_vtx.create_dataset('Operators', data = calculation._custom_two[0]['operators'][i], dtype = hp.string_dtype(encoding='utf-8'))
            grpc_vtx.create_dataset('NumMoments', data = np.asarray(calculation._custom_two[0]['num_moments'][i]), dtype = np.int32)

        for label, operator in calculation._custom_operator_collection.items():
            grpc_op.create_dataset(label, data = np.asarray(operator).astype(config.type))


    if calculation.get_custom_optical:
        # The moments themselves live in CustomOne (the diamagnetic Lambda) and
        # CustomTwo (the paramagnetic Gamma), written by the blocks above: KITEx
        # already knows how to compute both and is not modified for this
        # calculation. This group carries only what the frequency-domain
        # reconstruction needs, and -- the point of writing it at all -- declares
        # that those two payloads belong to it. Without this group the file is an
        # ordinary custom_one/custom_two request and every reader behaves as before;
        # with it, KITE-tools reads CustomOne/Gamma as Lambda and reconstructs
        # sigma(omega) instead of a DC sweep. The coupling is in the file, not
        # implied by a convention someone has to remember.
        single_optical = calculation._custom_optical[0]
        grpc_p = grpc.create_group('CustomOptical')
        grpc_p.create_dataset('NumPoints', data=np.asarray(single_optical['num_points']),
                              dtype=np.int32)
        grpc_p.create_dataset('Temperature',
                              data=np.asarray(single_optical['temperature']) / config.energy_scale,
                              dtype=np.float64)
        grpc_p.create_dataset('Direction', data=np.asarray(single_optical['direction']),
                              dtype=np.int32)
        grpc_p.create_dataset('NumVelocities', data=np.asarray(single_optical['num_velocities']),
                              dtype=np.int32)
        # 0 when every term of A differentiates to zero (an Edelstein-type vertex):
        # the diamagnetic term is genuinely absent, not missing, and the reader must
        # be able to tell those apart.
        grpc_p.create_dataset('HasLambda', data=np.asarray(single_optical['has_lambda']),
                              dtype=np.int32)

    if calculation.get_custom_two_local:
        grpc_p = grpc.create_group('CustomTwoLocal')
        grpc_p.create_dataset('Positions', data = calculation._custom_two_local[0]['positions'], dtype = np.int32)
        grpc_op = grpc.create_group('CustomTwoLocal/CustomOperators')
        for i in range(calculation._custom_two_local[0]['rank']):
            grpc_vtx = grpc_p.create_group(f'Vertex{i:01d}')
            grpc_vtx.create_dataset('Coefficients', data = np.asarray(calculation._custom_two_local[0]['coefs'][i]).astype(np.complex64))
            grpc_vtx.create_dataset('NumCoefficients', data = len(calculation._custom_two_local[0]['coefs'][i]), dtype = np.int32)
            grpc_vtx.create_dataset('Operators', data = calculation._custom_two_local[0]['operators'][i], dtype = hp.string_dtype(encoding='utf-8'))
            grpc_vtx.create_dataset('NumMoments', data = np.asarray(calculation._custom_two_local[0]['num_moments'][i]), dtype = np.int32)

        for label, operator in calculation._custom_operator_collection.items():
            grpc_op.create_dataset(label, data = np.asarray(operator).astype(config.type))

    if calculation.get_custom_ss_two:
        grpc_p = grpc.create_group('CustomSingleTwo')
        grpc_op = grpc.create_group('CustomSingleTwo/CustomOperators')
        grpc_p.create_dataset('NumVectors', data = np.asarray(calculation._custom_ss_two[0]['num_random']), dtype = np.int32)
        grpc_p.create_dataset('NumDisorder', data = np.asarray(calculation._custom_ss_two[0]['num_disorder']), dtype = np.int32)
        grpc_p.create_dataset('Energies', data = np.asarray(calculation._custom_ss_two[0]['energies']).flatten(), dtype = np.float64)
        grpc_p.create_dataset('Gamma', data = np.asarray(calculation._custom_ss_two[0]['gamma']), dtype = np.float64)
        grpc_p.create_dataset('Sigma', data = np.asarray(calculation._custom_ss_two[0]['sigma']), dtype = np.float64)

        for i in range(calculation._custom_ss_two[0]['rank']):
            grpc_vtx = grpc_p.create_group(f'Vertex{i:01d}')
            grpc_vtx.create_dataset('Coefficients', data = np.asarray(calculation._custom_ss_two[0]['coefs'][i]).astype(np.complex64))
            grpc_vtx.create_dataset('NumCoefficients', data = len(calculation._custom_ss_two[0]['coefs'][i]), dtype = np.int32)
            grpc_vtx.create_dataset('Operators', data = calculation._custom_ss_two[0]['operators'][i], dtype = hp.string_dtype(encoding='utf-8'))

        for label, operator in calculation._custom_operator_collection.items():
            grpc_op.create_dataset(label, data = np.asarray(operator).astype(config.type))

    print('\n##############################################################################\n')
    print('OUTPUT:\n')
    print('\nExporting of KITE configuration to {} finished.\n'.format(filename))
    print('\n##############################################################################\n')
    f.close()

class LoudDeprecationWarning(UserWarning):
    """Python's DeprecationWarning is silent by default"""
    pass
