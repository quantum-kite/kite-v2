/***********************************************************/
/*                                                         */
/*   Copyright (C) 2018-2026, M. Andelkovic, L. Covaci,    */
/*  A. Ferreira, S. M. Joao, J. V. Lopes, T. G. Rappoport  */
/*                                                         */
/***********************************************************/

// Reconstructs the local, operator-weighted spectral density of a
// custom_one_local() vertex A at each probed orbital, from the raw Chebyshev
// moments Gamma_n^(j) = <j|T_n(Htilde)*A|j> stored at
// /Calculation/CustomOneLocal/Gamma.
//
// Same Jackson-kernel machinery as customone<T,DIM>, with two differences that
// follow from the seeding being a single basis ket rather than a random vector:
//
//   * no 1/N -- there is no stochastic trace to normalize;
//   * one output column per probed orbital, instead of one curve.
//
// store_custom_one_local (Src/Simulation/Custom/SimulationRankOneLocal.cpp)
// stores 0.5*(Gamma + factor*conj(Gamma)) with factor = 1 - (NumVelocities%2)*2,
// the same velocity-parity selection customone uses. For an even velocity count
// that is the symmetrized combination <j|{T_n,A}|j>/2, which is real; for an odd
// one -- an anti-Hermitian vertex, since KITE's raw "v" is [H, r] without the
// factor of i -- it is 2i*Im(Gamma), and the rotation below brings it back onto
// the real axis. Keeping the real part in that case would keep <j|[T_n,A]|j>/2
// instead, which is the commutator, not the anticommutator, and leaves an
// anti-Hermitian vertex standing in full.
//
// A file written before NumVelocities was stored for the Local variants carries
// no such dataset; both sides then fall back to 0, i.e. the previous behaviour.
//
// For a vertex that IS diagonal in the orbital basis -- the intended on-site
// use -- A|j> = A_jj|j>, so Gamma_n = A_jj*mu_n exactly and the reconstruction
// is the orbital-resolved LDoS scaled by A_jj.

template <typename T, unsigned DIM>
class customonelocal{
	public:

        system_info<T, DIM> *systemInfo;
        shell_input variables;

        bool isRequired;
        bool isPossible;

        double Emax, Emin;
        bool default_Emax, default_Emin;

        int NumMoments;
        int MaxMoments;
        int NumVelocities;
        long NumPositions;

        std::string filename;
        bool default_filename;

        bool default_NEnergies;
        int NEnergies;
        Eigen::Matrix<T, -1, 1> energies;

        Eigen::Matrix<unsigned long, -1, -1> Orbitals;
        Eigen::Matrix<unsigned long, -1, -1> Positions;
        Eigen::Array<std::complex<T>, -1, -1> Gamma;
        Eigen::Array<std::complex<T>, -1, -1> GammaE;
        bool customonelocal_finished;

        customonelocal(system_info<T, DIM>&, shell_input &);
        customonelocal();
        bool is_required();
        void printCustomOneLocal();
        void set_default_parameters();
        bool fetch_parameters();
        void override_parameters();
        void calculate();

};
