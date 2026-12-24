/**
 * @file Tgov2Enzyme.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Enzyme sparse Jacobian for the TGOV2 governor model.
 */

#include <GridKit/Model/PhasorDynamics/ComponentJacobian.hpp>
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Tgov2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov2<scalar_type, index_type>::evaluateJacobian()
      {
        return this->evaluateSparseJacobian(*this);
      }

      template class Tgov2<double, long int>;
      template class Tgov2<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Tgov2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
