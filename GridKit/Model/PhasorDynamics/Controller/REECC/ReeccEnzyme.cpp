/**
 * @file ReeccEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the REECC electrical control model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ReeccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Reecc<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Reecc<double, long int>;
      template class Reecc<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Reecc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
