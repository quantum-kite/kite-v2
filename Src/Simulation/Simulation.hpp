/***********************************************************/
/*                                                         */
/*   Copyright (C) 2018-2022, M. Andelkovic, L. Covaci,    */
/*  A. Ferreira, S. M. Joao, J. V. Lopes, T. G. Rappoport  */
/*                                                         */
/***********************************************************/
#ifndef SIMULATION_H_
#define SIMULATION_H_
#include "FFT/GlobalFFT.hpp"

template <typename T, unsigned D>
class Simulation : public ComplexTraits<T> {
public:
  using ComplexTraits<T>::assign_value;
  using ComplexTraits<T>::myconj;
  typedef typename extract_value_type<T>::value_type value_type;
  KPMRandom<T> rnd;
  std::vector<T> ghosts;
  LatticeStructure<D> r;
  GLOBAL_VARIABLES<T> &Global;
  char *name;
  Hamiltonian<T, D> h;
  std::unordered_map<char, unsigned> components_map;

  Simulation(char *, GLOBAL_VARIABLES<T> &, const unsigned, const unsigned);

  //void Measure_Gamma(measurement_queue);

  void Gamma1D(int, int, int, std::vector<std::vector<unsigned>>, std::string);
  void Gamma2D(
    int,
    int,
    std::vector<int>,
    std::vector<std::vector<unsigned>>,
    std::string
  );
  void Gamma3D(
    int,
    int,
    std::vector<int>,
    std::vector<std::vector<unsigned>>,
    std::string
  );
  void GammaGeneral(
    int,
    int,
    std::vector<int>,
    std::vector<std::vector<unsigned>>,
    std::string
  );
  void recursive_KPM(
    int,
    int,
    std::vector<int>,
    long *,
    long *,
    std::vector<std::vector<unsigned>>,
    std::vector<KPM_Vector<T, D> *> *,
    Eigen::Array<T, -1, -1> *
  );
  void store_gamma(
    Eigen::Array<T, -1, -1> *,
    std::vector<int>,
    std::vector<std::vector<unsigned>>,
    std::string
  );
  void store_gamma1D(Eigen::Array<T, -1, -1> *, std::string);
  void store_gamma3D(
    Eigen::Array<T, -1, -1> *,
    std::vector<int>,
    std::vector<std::vector<unsigned>>,
    std::string
  );
  std::vector<std::vector<unsigned>> process_string(std::string);
  double time_kpm(int);

  void calc_singleshot();
  void singleshot(
    Eigen::Array<double, -1, 1> energies,
    Eigen::Array<double, -1, 1> gammas,
    Eigen::Array<int, -1, 1> preserve_disorders,
    Eigen::Array<int, -1, 1> moments,
    int NDisorder,
    int NRandom,
    std::string direction_string
  );

  void calc_conddc();
  void CondDC(int, int, int, int);

  void calc_condopt();
  void CondOpt(int, int, int, int);

  void calc_condopt2();
  void CondOpt2(int, int, int, int, int);

  void calc_DOS();
  void DOS(int, int, int);
  void store_MU(Eigen::Array<T, -1, -1> *);

  void Gaussian_Wave_Packet();
  void calc_wavepacket();

  void LMU(int, int, Eigen::Array<unsigned long, -1, 1>);
  void calc_LDOS();
  void store_LMU(Eigen::Array<T, -1, -1> *);

  // LDoS, operator-weighted (exact method) -- Tr[O*Im G(r,r,E)] generalization
  // of the plain LMU/LDOS above, kept in its own translation unit (mirrors
  // custom_one/custom_two) so the plain path above is untouched.
  //
  // Naming note: this deliberately mirrors calc_LDOS()'s capitalization (not
  // calc_ldos()'s -- see below), because it is the operator-weighted variant
  // of the SAME exact/deterministic method calc_LDOS() implements (in
  // SimulationLMU.cpp); this is the pre-existing calc_LDOS() vs calc_ldos()
  // naming split (LMU/exact vs LDoS/stochastic, an inherited convention, not
  // introduced here) propagated consistently, not a new inconsistency. Do
  // NOT "normalize" the corresponding filenames (SimulationLDOSOperator.cpp
  // vs SimulationLDoSMapOperator.cpp) to differ only by case -- this
  // repository has been built and edited on a case-INSENSITIVE filesystem
  // (macOS default), where e.g. "SimulationLDOSOperator.cpp" and
  // "SimulationLDoSOperator.cpp" resolve to the same file on disk; the
  // "MapOperator" suffix on the stochastic file's name is deliberately a
  // different STRING, not just different case, to avoid exactly that
  // collision (hit once already during development).
  void calc_LDOS_operators();
  void LMU_Operators(
    int NDisorder,
    int NMoments,
    const Eigen::Array<unsigned long, -1, 1> &positions,
    const std::vector<std::string> &operator_labels,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &operator_collection
  );
  void store_LMU_Operators(const std::string &label, Eigen::Array<T, -1, -1> *gamma);

  void calc_ARPES();
  void ARPES(
    int NDisorder,
    int NMoments,
    Eigen::Array<double, -1, -1> &k_vectors,
    Eigen::Matrix<T, -1, 1> &weight
  );
  void store_ARPES(Eigen::Array<T, -1, -1> *);

  // Custom Rank One
  static herr_t
  getMembers(H5::Group &group, const std::string &name, void *op_data);
  void calc_custom_one();
  void custom_one(
    const int,
    const int,
    const int,
    const Eigen::Array<T, -1, 1> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &,
    const std::vector<std::string> &,
    const int
  );
  void store_custom_one(const Eigen::Matrix<T, -1, 1> &, const unsigned, const int);
  void multiply_orb_mtx(
    const Eigen::Matrix<std::complex<double>, -1, -1> &,
    const KPM_Vector<T, D> *,
    KPM_Vector<T, D> *
  );
  void act_with_stream(
    const std::vector<std::string> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &,
    const Eigen::Array<T, -1, 1> &,
    std::array<KPM_Vector<T, D> *, 2> &,
    const unsigned
  );

  // Custom Rank One - Local
  void calc_custom_one_local();
  void custom_one_local(
    const int,
    const int,
    const int,
    const std::vector<int> &,
    const std::vector<int> &,
    const Eigen::Array<T, -1, 1> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &,
    const std::vector<std::string> &,
    const int
  );
  void store_custom_one_local(
    const Eigen::Matrix<T, -1, -1> &, const unsigned, const int
  );

  // Custom Rank Two
  void calc_custom_two();
  void custom_two(
    const int,
    const int,
    const std::vector<int> &,
    const std::vector<std::vector<std::string>> &,
    const std::vector<Eigen::Array<T, -1, 1>> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &,
    const int
  );
  void store_custom_two(
    Eigen::Array<T, -1, -1> &,
    const unsigned,
    const std::vector<int> &,
    const int
  );
  // Custom Rank Two - SS
  void calc_custom_ss_two();
  void custom_ss_two(
    const int,
    const int,
    const value_type,
    const value_type,
    const Eigen::Array<value_type, -1, 1> &energies_,
    const std::vector<std::vector<std::string>> &,
    const std::vector<Eigen::Array<T, -1, 1>> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &
  );
  void store_custom_ss_two(const Eigen::Array<T, -1, -1> &, const unsigned);

  void calc_custom_two_local();
  void custom_two_local(
    const Eigen::Array<unsigned, -1, -1> &,
    const std::array<unsigned, 2> &,
    const std::vector<std::vector<std::string>> &,
    const std::vector<Eigen::Array<T, -1, 1>> &,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &
  );
  void store_custom_two_local(
    const unsigned,
    const std::array<unsigned, 2> &,
    const Eigen::Array<unsigned, 1, D + 1> &,
    const Eigen::Array<T, -1, -1> &
  );
  // LDoS
  void calc_ldos();
  void ldos(const int, const value_type, const value_type, const int);
  void store_ldos(const Eigen::Array<value_type, -1, -1> &);

  // LDoS map, operator-weighted (stochastic/Markov method) -- kept in its own
  // translation unit (mirrors custom_one/custom_two) so the plain path above
  // is untouched.
  void calc_ldos_operators();
  void ldos_operators(
    const int vectors_,
    const value_type energy_,
    const value_type sigma_,
    const int coef_id_,
    const std::vector<std::string> &operator_labels,
    const std::vector<Eigen::Matrix<std::complex<double>, -1, -1>> &operator_collection
  );
  void store_ldos_operators(const std::string &label, const Eigen::Array<value_type, -1, -1> &results_);
  // Spectral Function map
  void calc_spectral(GlobalFFT<value_type> &);
  void spectral(
    const unsigned,
    const value_type,
    const value_type,
    const unsigned,
    GlobalFFT<value_type> &
  );
  void store_spectral(const Eigen::Array<value_type, -1, -1> &);

  // LCM
  void calc_lcm();
  void lcm(
    const unsigned,
    const value_type,
    const value_type,
    const std::array<int, 2> &
  );
  void store_lcm(const Eigen::Array<T, -1, 1> &);

  // STLCM
  void calc_st_lcm();
  void st_lcm(const unsigned, const value_type, const value_type);
  void store_st_lcm(const Eigen::Array<T, -1, -1> &);

  // Wave-Packet Time Evol
  void calc_localized_wavepacket();
  void localized_wavepacket(
    const value_type t,
    const unsigned measurements,
    const unsigned num_spectral_moments,
    const std::array<value_type, D + 1> &pos_,
    const std::array<value_type, 2> &energy_window,
    const std::array<value_type, D> &k0_,
    const value_type width,
    const std::size_t num_probes,
    const Eigen::Array<std::size_t, -1, D + 1> &prop_coords,
    const std::size_t sample_start,
    const std::size_t sample_L
  );
  void store_localized_wavepacket(
    const Eigen::Array<value_type, -1, -1> &spectral_moments,
    const Eigen::Array<value_type, -1, -1> &moments1,
    const Eigen::Array<value_type, -1, -1> &moments2,
    const Eigen::Array<T, -1, 1> &return_amplitudes,
    const Eigen::Array<value_type, -1, -1> &transmission_weights,
    const Eigen::Array<T, -1, -1> &propagator_amplitudes,
    const std::vector<std::pair<std::size_t, std::size_t>> &propagator_coords,
    const std::size_t num_global_probes
  );
};

#endif
