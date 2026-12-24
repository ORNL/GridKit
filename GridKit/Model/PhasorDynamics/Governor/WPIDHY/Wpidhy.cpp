/**
 * @file Wpidhy.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the WPIDHY governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "WpidhyImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Wpidhy<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Wpidhy: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class Wpidhy<double, long int>;
      template class Wpidhy<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::Wpidhy, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
