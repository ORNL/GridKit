
#include "ConstantSignalSourceImpl.hpp"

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
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "ConstantSignalSource: Jacobian evaluation is not implemented\n";
      return 0;
    }

    /**
     * @brief Adjoint integrand evaluation not implemented
     */
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateAdjointIntegrand()
    {
      return Component<scalar_type, index_type>::evaluateAdjointIntegrand();
    }

    // Available template instantiations
    template class ConstantSignalSource<double, long int>;
    template class ConstantSignalSource<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
