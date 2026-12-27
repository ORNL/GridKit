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
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class DefiniteTimeRelay<DependencyTracking::Variable, long int>;
      template class DefiniteTimeRelay<DependencyTracking::Variable, size_t>;

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
