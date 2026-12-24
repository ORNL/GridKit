/**
 * @file Pf2Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PF2 power factor controller model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pf2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pf2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Pf2<double, long int>;
      template class Pf2<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Pf2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
