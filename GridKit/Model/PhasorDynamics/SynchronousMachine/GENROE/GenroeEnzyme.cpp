/**
 * @file GenroeEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENROE machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenroeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genroe<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Genroe<double, long int>;
    template class Genroe<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Genroe, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
