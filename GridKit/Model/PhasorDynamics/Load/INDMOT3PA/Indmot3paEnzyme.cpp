/**
 * @file Indmot3paEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the INDMOT3PA load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Indmot3paImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Indmot3pa<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Indmot3pa<double, long int>;
    template class Indmot3pa<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Indmot3pa, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
