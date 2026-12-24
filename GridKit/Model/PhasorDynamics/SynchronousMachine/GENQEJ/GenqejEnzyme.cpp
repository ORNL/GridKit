/**
 * @file GenqejEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the GENQEJ machine model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GenqejImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Genqej<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Genqej<double, long int>;
    template class Genqej<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Genqej, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
