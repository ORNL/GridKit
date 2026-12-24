/**
 * @file Exac4Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the EXAC4 exciter model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Exac4Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      template <typename scalar_type, typename index_type>
      int Exac4<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Exac4<double, long int>;
      template class Exac4<double, size_t>;
    } // namespace Exciter

    template DeviceEntry<double, size_t> deviceEntry<Exciter::Exac4, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
