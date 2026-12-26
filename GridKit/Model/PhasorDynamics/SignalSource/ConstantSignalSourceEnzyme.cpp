/**
 * @file ConstantSignalSourceEnzyme.cpp
 * @brief Enzyme derivatives of the constant signal source.
 */

#include <GridKit/Model/PhasorDynamics/ComponentEnzyme.hpp>

#include "ConstantSignalSourceImpl.hpp"

namespace GridKit
{
  namespace PhasorDynamics
  {
    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateParameterJacobian()
    {
      return ComponentT::evaluateParameterJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int ConstantSignalSource<scalar_type, index_type>::evaluateHessian()
    {
      // The residual is linear, and Enzyme does not compile a zero sparse matrix
      return 0;
    }

    // Available template instantiations
    template class ConstantSignalSource<double, long int>;
    template class ConstantSignalSource<double, size_t>;

  } // namespace PhasorDynamics
} // namespace GridKit
