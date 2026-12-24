
#include <GridKit/Model/PhasorDynamics/DeviceFactory.hpp>

#include "LoadZIPImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian evaluation not implemented
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "LoadZIP: Jacobian evaluation is not implemented\n";

      return 0;
    }

    // Available template instantiations
    template class LoadZIP<double, long int>;
    template class LoadZIP<double, size_t>;

    template DeviceEntry<double, size_t> deviceEntry<LoadZIP, double, size_t>();
  } // namespace PhasorDynamics
} // namespace GridKit
