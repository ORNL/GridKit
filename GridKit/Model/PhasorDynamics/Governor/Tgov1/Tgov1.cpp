/**
 * @file Tgov1.cpp
 *
 */

#include "Tgov1Impl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Tgov1: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateParameterJacobian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template <typename scalar_type, typename index_type>
      int Tgov1<scalar_type, index_type>::evaluateHessian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      // Available template instantiations
      template class Tgov1<double, long int>;
      template class Tgov1<double, size_t>;
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
