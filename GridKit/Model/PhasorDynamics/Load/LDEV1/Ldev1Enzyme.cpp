/**
 * @file Ldev1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the LDEV1 load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ldev1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Ldev1<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Ldev1<double, long int>;
    template class Ldev1<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Ldev1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
