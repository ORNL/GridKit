/**
 * @file GentraEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENTRA machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GentraImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Gentra<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Gentra<double, long int>;
    template class Gentra<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Gentra, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
