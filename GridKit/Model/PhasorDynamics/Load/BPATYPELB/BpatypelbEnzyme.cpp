/**
 * @file BpatypelbEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the BPATYPELB load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "BpatypelbImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Bpatypelb<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Bpatypelb<double, long int>;
    template class Bpatypelb<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Bpatypelb, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
