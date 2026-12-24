/**
 * @file Degov1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the DEGOV1 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Degov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Degov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Degov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Degov1<double, long int>;
      template class Degov1<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Degov1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
