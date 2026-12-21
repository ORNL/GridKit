/**
 * @file PropagationData.hpp
 * @brief Data of the EMT propagation operator.
 */

#pragma once

#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitData.hpp>

namespace GridKit
{
  namespace EMT
  {
    enum class PropagationModeParameters : size_t
    {
      tau,
      H,
    };

    /// One full transfer matrix and the delay common to all its entries.
    template <typename RealT, typename IdxT>
    struct PropagationModeData
    {
      using Parameters = PropagationModeParameters;

      RealT                      tau{};
      VectorFitData<RealT, IdxT> H;

      static constexpr std::tuple PARAMETERS{Parameter{Parameters::tau, &PropagationModeData::tau}, Parameter{Parameters::H, &PropagationModeData::H}};
    };

    enum class PropagationParameters : size_t
    {
      K,
      modes,
    };

    template <typename RealT, typename IdxT>
    struct PropagationData
    {
      using Parameters = PropagationParameters;
      IdxT                                          K{};
      std::vector<PropagationModeData<RealT, IdxT>> modes;
      static constexpr std::tuple                   PARAMETERS{Parameter{Parameters::K, &PropagationData::K}, Parameter{Parameters::modes, &PropagationData::modes}};
    };
  } // namespace EMT
} // namespace GridKit
