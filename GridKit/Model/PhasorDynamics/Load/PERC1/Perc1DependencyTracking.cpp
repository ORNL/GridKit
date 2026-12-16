#include "Perc1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int Perc1<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template class Perc1<DependencyTracking::Variable, long int>;
    template class Perc1<DependencyTracking::Variable, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
