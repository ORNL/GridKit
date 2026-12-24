/**
 * @file LdelecEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the LDELEC load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LdelecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldelec<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Ldelec<double, long int>;
    template class Ldelec<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ldelec, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
