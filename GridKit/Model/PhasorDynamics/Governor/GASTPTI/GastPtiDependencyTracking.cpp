/**
 * @file GastPtiDependencyTracking.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Dependency-tracking instantiations for the GASTPTI governor model.
 */

#include "GastPtiImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateJacobian()
      {
        return this->constructCsr();
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateParameterJacobian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      template <typename scalar_type, typename index_type>
      int GastPti<scalar_type, index_type>::evaluateHessian()
      {
        throw Utilities::NotImplementedError(__func__);
      }

      // Available template instantiations
      template class GastPti<DependencyTracking::Variable, long int>;
      template class GastPti<DependencyTracking::Variable, size_t>;

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
