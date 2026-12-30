/**
 * @file OoslenEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the OOSLEN relay model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "OoslenImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int Ooslen<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Ooslen<double, long int>;
      template class Ooslen<double, size_t>;
    } // namespace Relay

    template DeviceEntry<double, size_t> deviceEntry<Relay::Ooslen, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
