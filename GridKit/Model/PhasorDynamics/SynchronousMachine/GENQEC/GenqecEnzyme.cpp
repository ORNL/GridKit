/**
 * @file GenqecEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENQEC machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenqecImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqec<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Genqec<double, long int>;
    template class Genqec<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Genqec, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
