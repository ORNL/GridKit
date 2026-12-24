/**
 * @file Ggov3.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GGOV3 governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Ggov3Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Ggov3<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Ggov3: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Ggov3<double, long int>;
      template class Ggov3<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Ggov3, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
