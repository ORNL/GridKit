
#include "LoadZIPImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateJacobian()
    {
      return this->constructCsr();
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateParameterJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class LoadZIP<DependencyTracking::Variable, long int>;
    template class LoadZIP<DependencyTracking::Variable, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
