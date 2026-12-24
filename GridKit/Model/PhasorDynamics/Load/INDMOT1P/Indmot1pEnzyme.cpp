/**
 * @file Indmot1pEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the INDMOT1P load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot1pImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot1p<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Indmot1p<double, long int>;
    template class Indmot1p<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Indmot1p, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
