/**
 * @file Wt3t1.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WT3T1 drive-train model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "Wt3t1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wt3t1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wt3t1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wt3t1<double, long int>;
      template class Wt3t1<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wt3t1, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
