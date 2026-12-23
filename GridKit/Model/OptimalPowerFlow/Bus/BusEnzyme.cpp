/**
 * @file BusEnzyme.cpp
 * @brief Optimal power flow bus and current injection with Enzyme derivatives.
 */

#include <type_traits>
#include <utility>

#include <GridKit/Model/OptimalPowerFlow/ComponentEnzyme.hpp>

#include "BusImpl.hpp"
#include "CurrentInjection.hpp"

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateGradient()
    {
      return ComponentT::evaluateGradient(*this);
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::evaluateHessian(RealT sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    template <typename scalar_type, typename index_type>
    CurrentInjection<scalar_type, index_type>::CurrentInjection(std::string id)
      : ComponentT(std::type_identity<CurrentInjection>{}, std::move(id))
    {
    }

    template <typename scalar_type, typename index_type>
    int CurrentInjection<scalar_type, index_type>::evaluateJacobian()
    {
      return ComponentT::evaluateJacobian(*this);
    }

    template <typename scalar_type, typename index_type>
    int CurrentInjection<scalar_type, index_type>::evaluateHessian(RealT sigma)
    {
      return ComponentT::evaluateHessian(*this, sigma);
    }

    // Available template instantiations
    template class Bus<double, size_t>;
    template class CurrentInjection<double, size_t>;
  } // namespace OptimalPowerFlow
} // namespace GridKit
