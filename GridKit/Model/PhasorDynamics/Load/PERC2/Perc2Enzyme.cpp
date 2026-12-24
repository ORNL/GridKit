/**
 * @file Perc2Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the PERC2 load model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Perc2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc2<scalar_type, index_type>::evaluateJacobian()
    {
      return this->evaluateSparseJacobian(*this);
    }

    template class Perc2<double, long int>;
    template class Perc2<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<Perc2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
