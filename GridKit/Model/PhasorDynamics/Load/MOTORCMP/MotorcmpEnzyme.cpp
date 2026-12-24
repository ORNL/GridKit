/**
 * @file MotorcmpEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the MOTORCMP load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "MotorcmpImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Motorcmp<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Motorcmp<double, long int>;
    template class Motorcmp<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Motorcmp, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
