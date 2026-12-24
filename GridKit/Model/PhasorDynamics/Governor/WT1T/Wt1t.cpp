/**
 * @file Wt1t.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT1T drive-train model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt1tImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt1t<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt1t: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt1t<double, long int>;
      template class Wt1t<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wt1t, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
