/**
 * @file PidgovEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PIDGOV governor model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PidgovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Pidgov<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Pidgov<double, long int>;
      template class Pidgov<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Pidgov, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
