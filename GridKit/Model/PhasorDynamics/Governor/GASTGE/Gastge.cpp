/**
 * @file Gastge.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the GASTGE governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "GastgeImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Gastge<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Gastge: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Gastge<double, long int>;
      template class Gastge<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Gastge, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
