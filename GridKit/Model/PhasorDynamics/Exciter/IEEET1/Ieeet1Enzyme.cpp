/**
 * @file Ieeet1Enzyme.cpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "Ieeet1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateJacobian()
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateParameterJacobian()
      {
        return ComponentT::evaluateParameterJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateHessian()
      {
        return ComponentT::evaluateHessian(*this);
      }

      // Available template instantiations
      template class Ieeet1<double, long int>;
      template class Ieeet1<double, size_t>;

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
