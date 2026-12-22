/**
 * @file Gensal.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of a GENSAL generator model.
 */

#include "GensalImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Jacobian evaluation not implemented yet
     *
     * @return int - error code, 0 = success
     */
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateJacobian()
    {
      Log::misc() << "Gensal: Jacobian evaluation is not implemented\n";
      return 0;
    }

    /// Available with Enzyme only
    template <typename scalar_type, typename index_type>
    int Gensal<scalar_type, index_type>::evaluateHessian(const RealT* lambda)
    {
      return Component<ScalarT, IdxT>::evaluateHessian(lambda);
    }

    // Available template instantiations
    template class Gensal<double, long int>;
    template class Gensal<double, size_t>;
  } // namespace PhasorDynamics
} // namespace GridKit
