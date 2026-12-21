/***********************************************************/
/*                                                         */
/*   Copyright (C) 2018-2022, M. Andelkovic, L. Covaci,    */
/*  A. Ferreira, S. M. Joao, J. V. Lopes, T. G. Rappoport  */
/*                                                         */
/***********************************************************/
#include "Generic.hpp"
#include "ComplexTraits.hpp"
#include "Global.hpp"
#include "Coordinates.hpp"
#include "LatticeStructure.hpp"
#include "myHDF5.hpp"
#include "Random.hpp"
template <typename T, unsigned D>
class Hamiltonian;
template <typename T, unsigned D>
class KPM_Vector;
#include "Simulation.hpp"
#include "SimulationGlobal.hpp"
#include "Hamiltonian.hpp"
template <typename T, unsigned D>
GlobalSimulation<T, D>::GlobalSimulation(char *name) : rglobal(name)
{
  debug_message("Entered global_simulation\n");

  // rglobal is an instance of Lattice Structure which contains all the information
  // about the periodic part of the lattice and the unit cell. It contains the
  // lattice vectors, the number of threads, the size of the lattice inside each
  // thread, thread id, orbital positions, etc

  // Global is an instance of GLOBAL_VARIABLES which contains global objects to be
  // shared among all threads

  Global.ghosts.resize(rglobal.get_BorderSize());
  std::fill(Global.ghosts.begin(), Global.ghosts.end(), 0);

  std::string path;
  H5::H5File file(name, H5F_ACC_RDONLY);
  path = "/EnergyScale";
  get_hdf5<double>(&EnergyScale, &file, path, 1);
  unsigned s0;
  path = "/Seed0";
  get_hdf5<unsigned>(&s0, &file, path, 1);
  unsigned s1;
  path = "/Seed1";
  get_hdf5<unsigned>(&s1, &file, path, 1);

  // The block-stepping calculations accumulate in blocks of MEMORY, and the
  // inner loop always runs the full block, so a moment count that is not a
  // multiple of MEMORY writes past the end of the gamma matrix. Evenness is not
  // enough: 200 is even, 200 % 16 is 8, and the overrun returns numbers rather
  // than failing whenever it happens to stay inside the allocation.
  //
  // python/kite refuses this earlier and names the nearest counts that work, but
  // a hand-written HDF5 never passes through python, so it is checked again
  // here. Deliberately before the parallel region below: exiting from inside it
  // races with the HDF5 teardown running in the sibling threads.
  {
    H5::Exception::dontPrint();
    // stride 2 for the pair-stepping calculations, MEMORY for the block ones
    const std::vector<std::pair<std::string, int>> moment_counts = {
        {"/Calculation/dos/NumMoments", 2},
        {"/Calculation/ldos/NumMoments", 2},
        {"/Calculation/arpes/NumMoments", 2},
        {"/Calculation/CustomOne/NumMoments", 2},
        {"/Calculation/CustomOneLocal/NumMoments", 2},
        {"/Calculation/conductivity_dc/NumMoments", MEMORY},
        {"/Calculation/conductivity_optical/NumMoments", MEMORY},
        {"/Calculation/conductivity_optical_nonlinear/NumMoments", MEMORY},
        {"/Calculation/CustomTwo/Vertex0/NumMoments", MEMORY},
        {"/Calculation/CustomTwo/Vertex1/NumMoments", MEMORY},
        {"/Calculation/CustomTwoLocal/Vertex0/NumMoments", MEMORY},
        {"/Calculation/CustomTwoLocal/Vertex1/NumMoments", MEMORY}};
    for (const auto &entry : moment_counts) {
      std::string moments_path = entry.first;  // get_hdf5 takes a non-const reference
      const int stride = entry.second;
      int moments = 0;
      try {
        get_hdf5<int>(&moments, &file, moments_path, 1);
      } catch (H5::Exception &) {
        continue;  // this calculation was not requested
      }
      if (moments <= 0 || moments % stride != 0) {
        std::cout << "The number of moments must be a positive multiple of "
                  << stride << ", due to limitations of the program. "
                  << moments_path << " asks for " << moments << ". Aborting\n";
        exit(1);
      }
    }
  }

  file.close();
  omp_set_num_threads(rglobal.n_threads);

  using value_type = typename extract_value_type<T>::value_type;
  GlobalFFT<value_type> global_fft;
  global_fft.allocate(rglobal.Sizet);

  debug_message("Starting parallelization\n");
#pragma omp parallel default(shared)
  {
    const unsigned thread_id = omp_get_thread_num();
    const unsigned seed_h = (s0 != 0) * 2654435761 * (thread_id + 8191 * s0);
    const unsigned seed_v = (s1 != 0) * 3242174893 * (thread_id + 7919 * s1);
    Simulation<T, D> simul(name, Global, seed_v, seed_h);
    simul.calc_conddc();
    simul.calc_condopt();
    simul.calc_condopt2();
    simul.calc_singleshot();
    simul.calc_DOS();
    simul.calc_wavepacket();
    simul.calc_localized_wavepacket();
    simul.calc_LDOS();
    simul.calc_LDOS_operators();
    simul.calc_ARPES(); // fetches parameters from .h5 file and calculates ARPES
    simul.calc_ldos();
    simul.calc_ldos_operators();
    simul.calc_spectral(global_fft);
    simul.calc_custom_one();
    simul.calc_custom_one_local();
    simul.calc_custom_two();
    simul.calc_custom_two_local();
    simul.calc_custom_ss_two();
    simul.calc_lcm();
    simul.calc_st_lcm();
  }
  debug_message("Left global_simulation\n");
}

#define instantiate(type, dim) template class GlobalSimulation<type, dim>;
#include "instantiate.hpp"
