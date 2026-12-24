/**
 * @file G2wscc.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the G2WSCC governor model.
 */

#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "G2wsccImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int G2wscc<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "G2wscc: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template class G2wscc<double, long int>;
      template class G2wscc<double, size_t>;
    } // namespace Governor

    template DeviceEntry<double, size_t> deviceEntry<Governor::G2wscc, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
