/**
 * @file GensalEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 *
 */

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "GensalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateParameterJacobian()
    {
      return ComponentT::evaluateParameterJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateHessian()
    {
      return ComponentT::evaluateHessian(*this);
    }

    // Available template instantiations
    template class Gensal<double, long int>;
    template class Gensal<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
