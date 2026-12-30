/**
 * @file ScmovEnzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the SCMOV branch model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "ScmovImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Scmov<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Scmov<double, long int>;
    template class Scmov<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Scmov, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
