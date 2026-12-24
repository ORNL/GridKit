/**
 * @file Pauxss1aEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PAUXSS1A auxiliary power controller model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Pauxss1aImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Pauxss1a<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Pauxss1a<double, long int>;
      template class Pauxss1a<double, size_t>;
    } // namespace Controller

    template DeviceEntry<double, size_t> deviceEntry<Controller::Pauxss1a, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
