#include "InverseTimeRelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "InverseTimeRelay: Jacobian evaluation is not implemented\n";
        return 0;
      }

      // Available template instantiations
      template class InverseTimeRelay<double, long int>;
      template class InverseTimeRelay<double, size_t>;
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
