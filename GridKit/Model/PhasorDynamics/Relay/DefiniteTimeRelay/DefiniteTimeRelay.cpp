#include "DefiniteTimeRelayImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      int DefiniteTimeRelay<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "DefiniteTimeRelay: Jacobian evaluation is not implemented\n";
        return 0;
      }

      // Available template instantiations
      template class DefiniteTimeRelay<double, long int>;
      template class DefiniteTimeRelay<double, size_t>;
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
