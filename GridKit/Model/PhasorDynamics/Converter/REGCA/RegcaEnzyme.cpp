/**
 * @file RegcaEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme derivatives for the REGCA converter model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "RegcaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateJacobian()
      {
        return ComponentT::evaluateJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateParameterJacobian()
      {
        return ComponentT::evaluateParameterJacobian(*this);
      }

      template <typename scalar_type, typename index_type>
      int Regca<scalar_type, index_type>::evaluateHessian()
      {
        return ComponentT::evaluateHessian(*this);
      }

      template class Regca<double, long int>;
      template class Regca<double, size_t>;
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
