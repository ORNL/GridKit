/**
 * @file Ggov2.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GGOV2 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ggov2Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ggov2<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ggov2: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ggov2<double, long int>;
      template class Ggov2<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ggov2, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
