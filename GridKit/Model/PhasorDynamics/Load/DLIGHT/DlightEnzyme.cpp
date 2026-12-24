/**
 * @file DlightEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the DLIGHT load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "DlightImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Dlight<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Dlight<double, long int>;
    template class Dlight<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Dlight, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
