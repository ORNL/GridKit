

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "LoadZIPImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateParameterJacobian()
    {
      return ComponentT::evaluateParameterJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int LoadZIP<scalar_type, index_type>::evaluateHessian()
    {
      return ComponentT::evaluateHessian(*this);
    }

    // Available template instantiations
    template class LoadZIP<double, long int>;
    template class LoadZIP<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
