/**
 * @file Perc1Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PERC1 load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Perc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Perc1<double, long int>;
    template class Perc1<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Perc1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
