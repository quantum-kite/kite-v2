""" Honeycomb lattice with Kane-Mele and Rashba SOC model
"""
import kite
import numpy as np
from kite import lattice as latt
from kite import visualize
import sys
import h5py

from kite.repository import graphene

a, a_cc = graphene.a, graphene.a_cc
from math import sqrt, pi
from scipy.spatial import cKDTree

el_charge = 1.602 * 10 ** -19  #: [C] electron charge
t = -2.507  #: [eV] graphene nearest neighbor hopping
delta = 0.54e-3   #: [eV] onsite mass term, Phys. Rev. B 93, 155104

lambda_R = 0.56e-3  #: [eV] Rashba SOC, Phys. Rev. B 93, 155104
lambda_I_A = -1.22e-3  #: [eV] intrisic sublattice A SOC, Phys. Rev. B 93, 155104
lambda_I_B = +1.16e-3  #: [eV] intrisic sublattice B SOC, Phys. Rev. B 93, 155104

lambda_PIA_A = -2.69e-3  #: [eV] PIA sublattice A SOC, Phys. Rev. B 93, 155104
lambda_PIA_B = -2.54e-3  #: [eV] PIA sublattice B SOC, Phys. Rev. B 93, 155104

rashba_so = lambda_R * 2.0 * 1.0j / 3.0  #: [eV] constant and geometrical factors that will define Rashba SOC

km_so_A = lambda_I_A * 1j / (3 * sqrt(3))  #: [eV] constant and geometrical factors that will define intrinsic A SOC
km_so_B = lambda_I_B * 1j / (3 * sqrt(3))  #: [eV] constant and geometrical factors that will define intrinsic B SOC

pia_so_A = lambda_PIA_A * 2.0 * 1.0j / 3.0  #: [eV] constant and geometrical factors that will define PIA A SOC
pia_so_B = lambda_PIA_B * 2.0 * 1.0j / 3.0  #: [eV] constant and geometrical factors that will define PIA B SOC

a1 = [a / 2 * sqrt(3), a / 2, 0]  #: [nm] unit cell vectors graphene
a2 = [a / 2 * sqrt(3), -a / 2, 0]


def honeycomb_lattice_with_SO(onsite=(0, 0)):
    lat = latt.Lattice(
        a1=a1, a2=a2
    )

    # Add sublattices
    lat.add_sublattices(
        # name, position, and onsite potential
        ('Aup', [a - a_cc / 2.0, 0.0], onsite[0]),
        ('Bup', [a + a_cc / 2.0, 0.0], onsite[1]),
        ('Adown', [a - a_cc / 2.0, 0.0], onsite[0]),
        ('Bdown', [a + a_cc / 2.0, 0.0], onsite[1]))

    # Add hoppings
    lat.add_hoppings(
        # inside the main cell, between which atoms, and the value
        ([0, 0], 'Adown', 'Bdown', t),
        ([0, 0], 'Aup', 'Bup', t),
        # between neighboring cells, between which atoms, and the value
        ([0, -1], 'Aup', 'Bup', t),
        ([0, -1], 'Adown', 'Bdown', t),
        ([-1, 0], 'Aup', 'Bup', t),
        ([-1, 0], 'Adown', 'Bdown', t),

        # Rashba nearest neighbor, spin flip

        # inside the main cell, between which atoms, and the value
        ([0, 0], 'Aup', 'Bdown', -1j * rashba_so),
        ([0, 0], 'Adown', 'Bup', +1j * rashba_so),
        # between neighboring cells, between which atoms, and the value
        ([0, -1], 'Aup', 'Bdown', (+sqrt(3) / 2 + 0.5j) * rashba_so),
        ([0, -1], 'Adown', 'Bup', (+sqrt(3) / 2 - 0.5j) * rashba_so),
        ([-1, 0], 'Aup', 'Bdown', (-sqrt(3) / 2 + 0.5j) * rashba_so),
        ([-1, 0], 'Adown', 'Bup', (-sqrt(3) / 2 - 0.5j) * rashba_so),

        # Kane-Mele SOC, same spin next-nearest

        # between neighboring cells, between which atoms, and the value
        ([0, -1], 'Aup', 'Aup', +km_so_A),
        ([0, -1], 'Adown', 'Adown', -km_so_A),
        ([-1, 0], 'Aup', 'Aup', -km_so_A),
        ([-1, 0], 'Adown', 'Adown', +km_so_A),
        ([1, -1], 'Aup', 'Aup', -km_so_A),
        ([1, -1], 'Adown', 'Adown', +km_so_A),

        ([0, -1], 'Bup', 'Bup', -km_so_B),
        ([0, -1], 'Bdown', 'Bdown', +km_so_B),
        ([-1, 0], 'Bup', 'Bup', +km_so_B),
        ([-1, 0], 'Bdown', 'Bdown', -km_so_B),
        ([1, -1], 'Bup', 'Bup', +km_so_B),
        ([1, -1], 'Bdown', 'Bdown', -km_so_B),

        # PIA SO next-nearest

        ([0, -1], 'Aup', 'Adown', +(+sqrt(3) / 2 + 1.5j) * pia_so_A),
        ([0, -1], 'Adown', 'Aup', +(+sqrt(3) / 2 - 1.5j) * pia_so_A),
        ([-1, 0], 'Aup', 'Adown', +(-sqrt(3) / 2 + 1.5j) * pia_so_A),
        ([-1, 0], 'Adown', 'Aup', +(-sqrt(3) / 2 - 1.5j) * pia_so_A),
        ([1, -1], 'Aup', 'Adown', +(sqrt(3)) * pia_so_A),
        ([1, -1], 'Adown', 'Aup', +(sqrt(3)) * pia_so_A),

        ([0, -1], 'Bup', 'Bdown', +(+sqrt(3) / 2 + 1.5j) * pia_so_B),
        ([0, -1], 'Bdown', 'Bup', +(+sqrt(3) / 2 - 1.5j) * pia_so_B),
        ([-1, 0], 'Bup', 'Bdown', +(-sqrt(3) / 2 + 1.5j) * pia_so_B),
        ([-1, 0], 'Bdown', 'Bup', +(-sqrt(3) / 2 - 1.5j) * pia_so_B),
        ([1, -1], 'Bup', 'Bdown', +(sqrt(3)) * pia_so_B),
        ([1, -1], 'Bdown', 'Bup', +(sqrt(3)) * pia_so_B),
    )

    return lat


lattice = honeycomb_lattice_with_SO((delta / 2, -delta / 2))  # define the lattice

disorder = kite.Disorder(lattice)  # Disorder definition
disorder_strength = 0.5 * t
disorder_deviation = disorder_strength / sqrt(3)
disorder.add_disorder('Aup', dis_type='uniform', mean_value=0, standard_deviation=disorder_deviation)
disorder.add_disorder('Adown', dis_type='uniform', mean_value=0, standard_deviation=disorder_deviation)
disorder.add_disorder('Bup', dis_type='uniform', mean_value=0, standard_deviation=disorder_deviation)
disorder.add_disorder('Bdown', dis_type='uniform', mean_value=0, standard_deviation=disorder_deviation)

lx = 128
ly = 128

b1, b2 = lattice.reciprocal_vectors()

nx = 1
ny = 1

# spectrum_range has to enclose the *disordered* spectrum with room to spare.
# Too narrow and the Chebyshev recursion diverges while the run still exits 0,
# so the margin below is declared rather than left to chance.
#
# Clean band edges: the nearest-neighbour term gives +-3|t|, and the spin-orbit
# couplings are meV against an eV bandwidth, so they move the edge by less than
# a part in a thousand. Scanning the Brillouin zone with kite.bounds puts the
# edges at +-7.521 eV, which is 3|t| to every digit printed.
#
# Disorder: KITE's uniform draw is mean + sqrt(3)*sigma*(2U-1), so its
# half-width is sqrt(3)*sigma. sigma is set to disorder_strength/sqrt(3) above,
# which makes the widest on-site shift exactly |disorder_strength|.
#
# The previous version of this file asked for +-7.61 and then widened by the
# disorder, which left no margin at all: had the clean spectrum really reached
# 7.61, the disordered edge would have landed on |E| = 1 exactly. It passed
# only because 7.61 happens to overshoot the true 7.521 by about one per cent --
# an accident, not a margin.
spectrum_margin = 0.05
spectrum_half = (3 * np.abs(t) + np.abs(disorder_strength)) * (1 + spectrum_margin)
emin, emax = -spectrum_half, spectrum_half

configuration = kite.Configuration(divisions=[nx, ny], length=[lx, ly], boundaries=["periodic", "periodic"], is_complex=True, precision=1, spectrum_range=[emin, emax], seed_h=1, seed_v=1)

Gamma = [0, 0]
M = [np.pi/np.sqrt(3), np.pi/3.0]
K = [4*np.pi/np.sqrt(27), 0.0]
moments = 16
points = [Gamma, M, K, Gamma]

k_path = visualize.make_path(*points, step=0.3)[0]

calculation_arpes = kite.Calculation(configuration)
calculation_arpes.arpes(k_vector=k_path, weight=[1.5, 0.5, 1.3, 0.3], num_moments=moments, num_disorder=1)
kite.config_system(lattice, configuration, calculation_arpes, filename='config.h5')
