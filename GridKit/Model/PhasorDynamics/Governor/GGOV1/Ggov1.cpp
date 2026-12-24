/**
 * @file Ggov1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GGOV1 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ggov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ggov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ggov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ggov1<double, long int>;
      template class Ggov1<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ggov1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
