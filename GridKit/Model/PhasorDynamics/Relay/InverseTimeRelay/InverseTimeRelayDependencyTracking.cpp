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
        this->constructCsr();

        return 0;
      }

      // Available template instantiations
      template class InverseTimeRelay<DependencyTracking::Variable, long int>;
      template class InverseTimeRelay<DependencyTracking::Variable, size_t>;

    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
