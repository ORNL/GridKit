/**
 * @file IeeestDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief DependencyTracking Jacobian stub and template instantiations for IEEEST Stabilizer.
 */

#include "IeeestImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Stabilizer
    {
      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateParameterJacobian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template <typename scalar_type, typename index_type>
      int Ieeest<scalar_type, index_type>::evaluateHessian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      // Available template instantiations
      template class Ieeest<DependencyTracking::Variable, long int>;
      template class Ieeest<DependencyTracking::Variable, size_t>;

    } // namespace Stabilizer
  } // namespace PhasorDynamics
} // namespace GridKit
