/**
 * @file ComponentHessian.hpp
 * @brief Enzyme Hessian of a component residual at steady state, included by
 * the Enzyme translation unit of each model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

#include <GridKit/AutomaticDifferentiation/Enzyme/D2LDx2.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/PhasorDynamics/BusPorts.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /// Variables of each bus in `wb_`
    inline constexpr std::size_t NUM_BUS_VARIABLES = 2;

    /**
     * @brief Internal residual at zero derivatives as optimization constraints
     * on the internal variables, then the bus voltages, then the signal inputs
     */
    template <typename model_type, typename model_data_type>
    struct SteadyStateResidual
    {
      static constexpr std::size_t NUM_INTERNAL = Utilities::enum_size<typename model_type::InternalVariablesT>();
      static constexpr std::size_t NUM_BUS      = NUM_BUS_VARIABLES * Utilities::enum_size<typename model_data_type::Buses>();
      static constexpr std::size_t NUM_SIGNALS  = Utilities::enum_size<typename model_data_type::SignalInputs>();
      static constexpr std::size_t NUM_INPUTS   = NUM_INTERNAL + NUM_BUS + NUM_SIGNALS;

      template <typename ScalarT>
      [[gnu::always_inline]] inline void eval(const ScalarT* x, ScalarT* f) const
      {
        const std::array<ScalarT, NUM_INTERNAL> yp{};
        if constexpr (NUM_SIGNALS > 0)
        {
          model->evaluateInternalResidual(x, yp.data(), x + NUM_INTERNAL, x + NUM_INTERNAL + NUM_BUS, f);
        }
        else
        {
          model->evaluateInternalResidual(x, yp.data(), x + NUM_INTERNAL, f);
        }
      }

      model_type* model;
    };
  } // namespace PhasorDynamics

  namespace Enzyme
  {
    namespace Sparse
    {
      /// A residual has no objective
      template <typename ModelT, typename DataT>
      struct ModelWrapper<PhasorDynamics::SteadyStateResidual<ModelT, DataT>, MemberFunctions::Objective>
      {
        using ResidualT = PhasorDynamics::SteadyStateResidual<ModelT, DataT>;

        static constexpr std::size_t NUM_INPUTS = ResidualT::NUM_INPUTS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const ResidualT*, const ScalarT*)
        {
          return ScalarT{0.0};
        }
      };

      template <typename ModelT, typename DataT>
      struct ModelWrapper<PhasorDynamics::SteadyStateResidual<ModelT, DataT>, MemberFunctions::Constraints>
      {
        using ResidualT = PhasorDynamics::SteadyStateResidual<ModelT, DataT>;

        static constexpr std::size_t NUM_OUTPUTS = ResidualT::NUM_INTERNAL;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const ResidualT* residual, const ScalarT* x, ScalarT* f)
        {
          residual->eval(x, f);
        }
      };
    } // namespace Sparse
  } // namespace Enzyme

  namespace PhasorDynamics
  {
    /**
     * @brief Evaluate the Hessian of \f$\lambda^T f(y, 0)\f$ of `model` with Enzyme
     *
     * The bus residual of every model is linear, so only the internal residual
     * contributes.
     *
     * @param[in] model - This component
     * @param[in] bus_ports - Bus ports of the model, in the order of `wb_`
     * @param[in] lambda - Multiplier of each system residual
     */
    template <typename scalar_type, typename index_type>
    template <typename model_type, typename model_data_type>
    int Component<scalar_type, index_type>::evaluateHessian(model_type&                                               model,
                                                            const BusPorts<scalar_type, index_type, model_data_type>& bus_ports,
                                                            const RealT*                                              lambda)
    {
      using ResidualT = SteadyStateResidual<model_type, model_data_type>;

      std::array<ScalarT, ResidualT::NUM_INPUTS> x;
      auto                                       external = std::copy_n(y_.getData(), ResidualT::NUM_INTERNAL, x.begin());

      // A model without buses or signals does not allocate their values
      if constexpr (ResidualT::NUM_BUS > 0)
      {
        external = std::copy_n(wb_.getData(), ResidualT::NUM_BUS, external);
      }
      if constexpr (ResidualT::NUM_SIGNALS > 0)
      {
        std::copy_n(ws_.getData(), ResidualT::NUM_SIGNALS, external);
      }

      // An infinite bus has no variables
      std::vector<IdxT> indices(variable_indices_);
      for (auto port : Utilities::enum_values<typename model_data_type::Buses>())
      {
        const auto& bus = bus_ports[port];
        for (IdxT j = 0; j < static_cast<IdxT>(NUM_BUS_VARIABLES); ++j)
        {
          IdxT index = INVALID_INDEX<IdxT>;
          if (j < bus->size())
          {
            index = bus->getVariableIndex(j);
          }
          indices.push_back(index);
        }
      }
      indices.insert(indices.end(), ws_indices_.begin(), ws_indices_.end());

      std::array<RealT, ResidualT::NUM_INTERNAL> multipliers;
      for (std::size_t i = 0; i < multipliers.size(); ++i)
      {
        multipliers[i] = lambda[residual_indices_[i]];
      }

      auto& [rows, cols, values] = hessian_entries_;

      constexpr std::size_t capacity = ResidualT::NUM_INPUTS * ResidualT::NUM_INPUTS;
      rows.resize(capacity);
      cols.resize(capacity);
      values.resize(capacity);

      const ResidualT residual{&model};
      IdxT            nnz = 0;
      Enzyme::Sparse::D2LDx2<ResidualT>::eval(&residual,
                                              indices.size(),
                                              indices.data(),
                                              x.data(),
                                              ZERO<RealT>,
                                              multipliers.data(),
                                              rows.data(),
                                              cols.data(),
                                              values.data(),
                                              nnz);

      std::size_t kept = 0;
      for (std::size_t k = 0; k < static_cast<std::size_t>(nnz); ++k)
      {
        if (rows[k] >= cols[k])
        {
          rows[kept]   = rows[k];
          cols[kept]   = cols[k];
          values[kept] = values[k];
          ++kept;
        }
      }
      rows.resize(kept);
      cols.resize(kept);
      values.resize(kept);

      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
