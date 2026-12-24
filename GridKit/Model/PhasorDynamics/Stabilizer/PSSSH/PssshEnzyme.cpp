/**
 * @file PssshEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PSSSH stabilizer model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "PssshImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Psssh<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Psssh<double, long int>;
      template class Psssh<double, size_t>;
    } // namespace Stabilizer

    template DeviceEntry<double, size_t> deviceEntry<Stabilizer::Psssh, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
