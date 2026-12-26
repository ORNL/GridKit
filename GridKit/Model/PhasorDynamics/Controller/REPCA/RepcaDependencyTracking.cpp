/**
 * @file RepcaDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the REPCA plant-control model.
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
        return this->constructCsr();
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

      // Available template instantiations
      template class Repca<DependencyTracking::Variable, long int>;
      template class Repca<DependencyTracking::Variable, size_t>;

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
