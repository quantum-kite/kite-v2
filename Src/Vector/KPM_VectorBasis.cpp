/***********************************************************/
/*                                                         */
/*   Copyright (C) 2018-2022, M. Andelkovic, L. Covaci,    */
/*  A. Ferreira, S. M. Joao, J. V. Lopes, T. G. Rappoport  */
/*                                                         */
/***********************************************************/

#include "Coordinates.hpp"
#include "LatticeStructure.hpp"
#include <cstdlib>
#include "Generic.hpp"
#include "Global.hpp"
#include "ComplexTraits.hpp"
#include "Random.hpp"
template <typename T, unsigned D>
class Hamiltonian;
template <typename T, unsigned D>
class KPM_Vector;
//#include "queue.hpp"
#include "Simulation.hpp"
#include "Hamiltonian.hpp"
#include "KPM_VectorBasis.hpp"
#include "KPM_Vector.hpp"


template<typename T, unsigned D>
KPM_VectorBasis<T,D>::KPM_VectorBasis(int mem,  Simulation<T,D> & sim) : memory(mem), simul(sim), h(sim.h)
{
  index  = 0;
  v = Eigen::Matrix <T, Eigen::Dynamic,  Eigen::Dynamic >::Zero(simul.r.Sized, memory);
}

template<typename T, unsigned D>
void KPM_VectorBasis<T,D>::set_index(int i) {
  index = i;
}

template<typename T, unsigned D>
void KPM_VectorBasis<T,D>::inc_index() {
  index = (index + 1) % memory;
}

template<typename T, unsigned D>
void KPM_VectorBasis<T,D>::dec_index() {
  index = (index + memory -1) % memory;
}

template<typename T, unsigned D>
unsigned KPM_VectorBasis<T,D>::get_index() {
  return index;
}

template<typename T, unsigned D>
bool KPM_VectorBasis<T,D>::aux_test(T & x, T & y ) {
  return (abs(x - y) > std::numeric_limits<double>::epsilon());
}

template <typename T, unsigned D>
template <unsigned MULT>
void KPM_VectorBasis<T,D>::Multiply() {
  vverbose_message("Entered Multiply");
  typedef KPM_Vector<T,D> myvector;
  unsigned i = 0;
  /*
    Mosaic Multiplication using a TILE of TILE x TILE
    Right Now We expect that both ld[0] and ld[1]  are multiple of TILE
    MULT = 0 : For the case of the Velocity/Hamiltonian
    MULT = 1 : For the case of the KPM_iteration
  */
  inc_index();
  KPM_Vector<T,D>* child = static_cast<KPM_Vector<T,D>*>(this);
  child->template KPM_MOTOR<MULT, false>(child, i);
}

template<typename T, unsigned D>
void KPM_VectorBasis<T,D>::Velocity(KPM_Vector<T,D> * kpm_final,  std::vector<std::vector<unsigned>> & indices, int pos)
{
  // kpm_final shoud be different from this instance
  //
  KPM_Vector<T,D>* child = static_cast<KPM_Vector<T,D>*>(this);
  switch(indices.at(pos).size())
    {
    case 0:
      break;
    default:
      {
        child->inc_index();
        child->template KPM_MOTOR<0u, true>(kpm_final, static_cast<unsigned>(pos));
        child->dec_index();
      }
    }
}

template <typename T, unsigned D>
void KPM_VectorBasis<T, D>::Position(
  const unsigned dir_,
  KPM_Vector<T, D> *kpm_final_
)
{
  KPM_Vector<T, D> *child = static_cast<KPM_Vector<T, D> *>(this);
  child->mult_position(dir_, kpm_final_);
}

template<typename T, unsigned D>
void KPM_VectorBasis<T,D>::cheb_iteration(unsigned n)
{
  switch(n)
    {
    case 0:
      break;
    case 1:
      this->template Multiply<0>();
      break;
    default:
      this->template Multiply<1>();
    }

  // Divergence guard. Chebyshev polynomials are bounded by 1 on [-1, 1], so a
  // contained spectrum keeps ||phi_n|| <= ||phi_0||. When the spectrum escapes
  // the interval the recursion grows exponentially and KITEx used to finish,
  // exit 0 and write moments of 1e85 against a physical bound of 1.
  //
  // That bound is on the GLOBAL norm. This vector holds one subdomain plus its
  // ghosts, and amplitude flows legitimately between subdomains -- a wave packet
  // entering a domain that started near zero can raise its norm by orders of
  // magnitude with nothing wrong. So the threshold is set where only true
  // divergence reaches it, not at the contraction bound itself.
  //
  // The norm is taken on the ACTIVE ring-buffer column: summing the whole
  // buffer measures how full it is, not the norm. Stride 16 costs under 2%,
  // and the growth is exponential in n, so nothing is lost by the gaps.
  if(n % 16 == 0){
    const double norm = v.col(index).norm();
    if(n == 0)
      norm_phi0 = norm;
    else if(norm_phi0 > 0.0 && norm > 1.0e6*norm_phi0){
#pragma omp critical
      {
        std::cerr << "The rescaled spectrum is not contained in [-1, 1]: the "
                     "Chebyshev recursion grew to " << norm/norm_phi0
                  << " times its initial norm by moment " << n << ".\n"
                     "  spectrum_range does not cover the spectrum of the model "
                     "as configured, disorder included.\n"
                     "  Widen it and run again. Aborting rather than writing "
                     "numbers that are already meaningless.\n" << std::flush;
      }
      // _Exit, not exit: other threads are still inside HDF5 and Eigen, and
      // running static destructors under them turns this into a crash or a hang.
      std::_Exit(1);
    }
  }
}

// Test
template <typename T, unsigned D>
template <unsigned MULT, bool VELOCITY>
void KPM_VectorBasis<T, D>::multiply_defect(
  std::size_t istr,
  T *&phi0,
  T *&phiM1,
  unsigned axis
)
{
  constexpr value_type order = MULT + 1;
  for (const auto &id : h.hd) {
    for (std::size_t idx = 0, Idx = id.safe_k1[istr].size(); idx < Idx; ++idx) {
      const std::size_t k1 = id.safe_k1[istr][idx];
      const std::size_t k2 = id.safe_k2[istr][idx];
      const unsigned k = id.safe_hopping_idx[istr][idx];
      const std::size_t iv = id.safe_iv[istr][idx];

      const T tmp = order * id.new_hopping(k, iv) * phiM1[k2];
      const value_type vel = VELOCITY ? id.v[axis][k] : 1.0;
      phi0[k1] += vel * tmp;
    }
    if constexpr (!VELOCITY) {
      for (const auto &ip : id.position[istr]) {
        for (std::size_t i = 0, I = id.element.size(); i < I; ++i) {
          const std::size_t k1 = ip + id.node_position[id.element[i]];
          phi0[k1] += order * id.U[i] * phiM1[k1];
        }
      }
    }
  }
}

// template <typename T, unsigned D>
// template <unsigned MULT, bool VELOCITY>
// void KPM_VectorBasis<T, D>::multiply_defect(
//   std::size_t istr,
//   T *&phi0,
//   T *&phiM1,
//   unsigned axis
// )
// {
//   Coordinates<std::ptrdiff_t, D + 1> local1(simul.r.Ld);
//   for (auto id = h.hd.begin(); id != h.hd.end(); id++)
//     for (std::size_t i = 0; i < id->position.at(istr).size(); i++) {
//       // Add deffect Hoppings between lattice sites
//       std::size_t ip = id->position.at(istr)[i];
//       std::size_t iv = local1.set_coord(ip).coord[D - 1];
//       for (unsigned k = 0; k < id->hopping.size(); k++) {
//         std::size_t k1 = ip + id->node_position[id->element1[k]];
//         std::size_t k2 = ip + id->node_position[id->element2[k]];

//         if (VELOCITY) {
//           phi0[k1] += value_type(MULT + 1) * id->v.at(axis).at(k) *
//                       id->new_hopping(k, iv) * phiM1[k2];
//         } else {
//           // if (k1 == 46 && k2 == 109) {
//           //   std::cout << ip << " " << id->node_position[id->element1[k]] << " " << id->node_position[id->element2[k]]
//           //             << std::endl;
//           // }
//           phi0[k1] += value_type(MULT + 1) * id->new_hopping(k, iv) * phiM1[k2];
//           // if (k1 == 46 && k2 == 109) {
//           //   std::cout << "Aft: " << phiM1[k2] << " " << phi0[k1] << std::endl;
//           // }
//         }
//       }
//       // Add deffect lattice local energies
//       if (!VELOCITY)
//         for (std::size_t k = 0; k < id->U.size(); k++) {
//           std::size_t k1 = ip + id->node_position[id->element[k]];
//           phi0[k1] += value_type(MULT + 1) * id->U[k] * phiM1[k1];
//         }
//     }
// }

template <typename T,unsigned D>
void KPM_VectorBasis<T,D>::build_defect_planewave(Eigen::Matrix<double,-1,1> & k , Eigen::Matrix<T,-1,1> & weight )
{
}

// Instantiate KPM_VectorBasis
#define instantiate(type, dim)               template class KPM_VectorBasis <type,dim>; \
  template void KPM_VectorBasis<type,dim>::template multiply_defect<0u,false>(std::size_t , type* & , type * & , unsigned ); \
  template void KPM_VectorBasis<type,dim>::template multiply_defect<1u,false>(std::size_t , type* & , type * & , unsigned ); \
  template void KPM_VectorBasis<type,dim>::template multiply_defect<0u,true>(std::size_t , type* & , type * & , unsigned ); \
  template void KPM_VectorBasis<type,dim>::template Multiply<0u>(); \
  template void KPM_VectorBasis<type,dim>::template Multiply<1u>();
#include "instantiate.hpp"
