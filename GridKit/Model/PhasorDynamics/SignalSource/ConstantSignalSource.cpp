
#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "ConstantSignalSource: Jacobian evaluation is not implemented\n";
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateParameterJacobian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateHessian()
    {
      throw Utilities::NotImplementedError(__func__);
    }

    // Available template instantiations
    template class ConstantSignalSource<double, long int>;
    template class ConstantSignalSource<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
