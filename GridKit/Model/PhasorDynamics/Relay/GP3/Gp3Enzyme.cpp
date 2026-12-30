/**
 * @file Gp3Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GP3 relay model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Gp3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Gp3<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Gp3<double, long int>;
      template class Gp3<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Gp3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
