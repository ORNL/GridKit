/**
 * @file Repca.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Non-Enzyme instantiation for the REPCA plant-control model.
 */

#include "RepcaImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::evaluateJacobian()
      {
        Log::misc() << "Repca: Jacobian evaluation is not implemented\n";
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::evaluateParameterJacobian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template <typename scalar_type, typename index_type>
      int Repca<scalar_type, index_type>::evaluateHessian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template class Repca<double, long int>;
      template class Repca<double, size_t>;
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
