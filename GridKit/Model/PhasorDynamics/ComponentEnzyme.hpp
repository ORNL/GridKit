/**
 * @file ComponentEnzyme.hpp
 * @brief Definition of the `Component` Enzyme derivatives.
 *
 * Local variables live on the stack, where Enzyme's sparsity analysis works,
 * and their count is a run-time argument, which Enzyme needs for the loop.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <numeric>

#include <GridKit/AutomaticDifferentiation/Enzyme/D2LDx2.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/D2LDxDp.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/DfDx.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/DgDx.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/DqDp.hpp>
#include <GridKit/Model/PhasorDynamics/Component.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /**
     * @brief Kernels of a component as functions of its local variables
     * x = (y, yp, wb, ws), and q = the parameters and the derived constants
     */
    template <typename ModelT>
    struct LocalModel
    {
      using ModelDataT = typename ModelT::ModelDataT;

      static constexpr std::size_t NUM_VARIABLES  = Utilities::enum_size<typename ModelT::InternalVariablesT>();
      static constexpr std::size_t NUM_BUS        = 2 * Utilities::enum_size<typename ModelDataT::Buses>();
      static constexpr std::size_t NUM_SIGNALS    = Utilities::enum_size<typename ModelDataT::SignalInputs>();
      static constexpr std::size_t NUM_PARAMETERS = Utilities::enum_size<typename ModelDataT::Parameters>();
      static constexpr std::size_t NUM_CONSTANTS  = NUM_PARAMETERS + Utilities::enum_size<typename ModelT::DerivedParametersT>();

      // First position of each block
      static constexpr std::size_t YP   = NUM_VARIABLES;
      static constexpr std::size_t WB   = YP + NUM_VARIABLES;
      static constexpr std::size_t WS   = WB + NUM_BUS;
      static constexpr std::size_t Q    = WS + NUM_SIGNALS;
      static constexpr std::size_t SIZE = Q + NUM_CONSTANTS;

      static constexpr std::size_t NUM_RESIDUALS = NUM_VARIABLES + NUM_BUS;

      using DqDpT = Enzyme::Sparse::DqDp<ModelT, NUM_PARAMETERS, NUM_CONSTANTS>;

      const ModelT* model;
    };

    /// Kernels of a component as functions of x for constant q
    template <typename ModelT>
    struct LocalVariables
    {
      LocalModel<ModelT>              local;
      const typename ModelT::ScalarT* q;
    };

    /// Kernels of a component as functions of q for constant x
    template <typename ModelT>
    struct LocalParameters
    {
      LocalModel<ModelT>              local;
      const typename ModelT::ScalarT* x;
    };
  } // namespace PhasorDynamics

  namespace Enzyme
  {
    namespace Sparse
    {
      /// The integrand g is the objective of a component
      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalModel<ModelT>, MemberFunctions::Objective>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_PARAMETERS = LocalT::NUM_CONSTANTS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const LocalT* local, const ScalarT* x, const ScalarT* q)
        {
          ScalarT g{};
          local->model->evaluateInternalIntegrand(x, x + LocalT::YP, x + LocalT::WB, x + LocalT::WS, q, &g);
          return g;
        }
      };

      /// The residuals f, then h, are the constraints of a component
      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalModel<ModelT>, MemberFunctions::Constraints>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_OUTPUTS = LocalT::NUM_RESIDUALS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const LocalT* local, const ScalarT* x, const ScalarT* q, ScalarT* residual)
        {
          local->model->evaluateInternalResidual(x, x + LocalT::YP, x + LocalT::WB, x + LocalT::WS, q, residual);
          local->model->evaluateBusResidual(x, x + LocalT::YP, x + LocalT::WB, q, residual + LocalT::NUM_VARIABLES);
        }
      };

      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalVariables<ModelT>, MemberFunctions::Objective>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_INPUTS = LocalT::Q;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const PhasorDynamics::LocalVariables<ModelT>* variables, const ScalarT* x)
        {
          return ModelWrapper<LocalT, MemberFunctions::Objective>::eval(&variables->local, x, variables->q);
        }
      };

      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalVariables<ModelT>, MemberFunctions::Constraints>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_OUTPUTS = LocalT::NUM_RESIDUALS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const PhasorDynamics::LocalVariables<ModelT>* variables, const ScalarT* x, ScalarT* residual)
        {
          ModelWrapper<LocalT, MemberFunctions::Constraints>::eval(&variables->local, x, variables->q, residual);
        }
      };

      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalParameters<ModelT>, MemberFunctions::Objective>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_INPUTS = LocalT::NUM_CONSTANTS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const PhasorDynamics::LocalParameters<ModelT>* parameters, const ScalarT* q)
        {
          return ModelWrapper<LocalT, MemberFunctions::Objective>::eval(&parameters->local, parameters->x, q);
        }
      };

      template <typename ModelT>
      struct ModelWrapper<PhasorDynamics::LocalParameters<ModelT>, MemberFunctions::Constraints>
      {
        using LocalT = PhasorDynamics::LocalModel<ModelT>;

        static constexpr std::size_t NUM_OUTPUTS = LocalT::NUM_RESIDUALS;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const PhasorDynamics::LocalParameters<ModelT>* parameters, const ScalarT* q, ScalarT* residual)
        {
          ModelWrapper<LocalT, MemberFunctions::Constraints>::eval(&parameters->local, parameters->x, q, residual);
        }
      };
    } // namespace Sparse
  } // namespace Enzyme

  namespace PhasorDynamics
  {
    /**
     * @brief Global indices of the local variables y, yp, wb, ws, and of the
     * residuals f, h, or INVALID_INDEX at a bus or signal without a variable
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    void Component<scalar_type, index_type>::gatherIndices(const ModelT& model, IdxT* variables, IdxT* residuals) const
    {
      using LocalT = LocalModel<ModelT>;

      std::copy_n(variable_indices_.begin(), LocalT::NUM_VARIABLES, variables);
      std::copy_n(variable_indices_.begin(), LocalT::NUM_VARIABLES, variables + LocalT::YP);
      std::copy_n(ws_indices_.begin(), LocalT::NUM_SIGNALS, variables + LocalT::WS);
      std::copy_n(residual_indices_.begin(), LocalT::NUM_VARIABLES, residuals);

      if constexpr (LocalT::NUM_BUS > 0)
      {
        variables += LocalT::WB;
        residuals += LocalT::NUM_VARIABLES;
        for (const auto terminal : Utilities::enum_values<typename ModelT::ModelDataT::Buses>())
        {
          const auto& bus = model.getBusPorts()[terminal];
          for (IdxT i = 0; i < 2; ++i)
          {
            *variables = INVALID_INDEX<IdxT>;
            *residuals = INVALID_INDEX<IdxT>;
            if (bus.connected() && bus->size() > 0)
            {
              *variables = bus->getVariableIndex(i);
              *residuals = bus->getResidualIndex(i);
            }
            ++variables;
            ++residuals;
          }
        }
      }
    }

    /// Local variables x, then q
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    void Component<scalar_type, index_type>::gather(ScalarT* z) const
    {
      using LocalT = LocalModel<ModelT>;

      std::copy_n(y_.getData(), LocalT::NUM_VARIABLES, z);
      std::copy_n(yp_.getData(), LocalT::NUM_VARIABLES, z + LocalT::YP);
      std::copy_n(wb_.getData(), LocalT::NUM_BUS, z + LocalT::WB);
      std::copy_n(ws_.getData(), LocalT::NUM_SIGNALS, z + LocalT::WS);
      std::copy_n(p_.getData(), LocalT::NUM_CONSTANTS, z + LocalT::Q);
    }

    /**
     * @brief Evaluate dF/dy + alpha dF/dyp
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    int Component<scalar_type, index_type>::evaluateJacobian(const ModelT& model)
    {
      using LocalT = LocalModel<ModelT>;

      if (J_rows_buffer_ == nullptr)
      {
        // Room for a dense matrix. Enzyme finds the number of nonzeros.
        constexpr std::size_t CAPACITY = LocalT::NUM_RESIDUALS * LocalT::Q;
        J_rows_buffer_                 = new IdxT[CAPACITY];
        J_cols_buffer_                 = new IdxT[CAPACITY];
        J_vals_buffer_                 = new RealT[CAPACITY];
      }

      std::array<ScalarT, LocalT::SIZE>       z;
      std::array<IdxT, LocalT::Q>             variables;
      std::array<IdxT, LocalT::NUM_RESIDUALS> residuals;
      gather<ModelT>(z.data());
      gatherIndices(model, variables.data(), residuals.data());

      std::array<IdxT, LocalT::Q> positions;
      for (std::size_t i = 0; i < LocalT::Q; ++i)
      {
        positions[i] = INVALID_INDEX<IdxT>;
        if (variables[i] != INVALID_INDEX<IdxT>)
        {
          positions[i] = static_cast<IdxT>(i);
        }
      }

      const LocalVariables<ModelT> local{{&model}, z.data() + LocalT::Q};
      nnz_ = 0;
      Enzyme::Sparse::DgDx<LocalVariables<ModelT>>::eval(
          &local, positions.size(), residuals.data(), positions.data(), z.data(), J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, nnz_);

      for (std::size_t k = 0; k < static_cast<std::size_t>(nnz_); ++k)
      {
        const auto i = static_cast<std::size_t>(J_cols_buffer_[k]);
        if (i >= LocalT::YP && i < LocalT::WB)
        {
          J_vals_buffer_[k] *= alpha_;
        }
        J_cols_buffer_[k] = variables[i];
      }

      this->constructCoo();
      return 0;
    }

    /**
     * @brief Evaluate dF/dp = dF/dq dq/dp
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    int Component<scalar_type, index_type>::evaluateParameterJacobian(const ModelT& model)
    {
      using LocalT = LocalModel<ModelT>;

      dfdp_.clear();
      if constexpr (LocalT::NUM_PARAMETERS > 0)
      {
        std::array<ScalarT, LocalT::SIZE>       z;
        std::array<IdxT, LocalT::Q>             variables;
        std::array<IdxT, LocalT::NUM_RESIDUALS> residuals;
        gather<ModelT>(z.data());
        gatherIndices(model, variables.data(), residuals.data());

        std::array<IdxT, LocalT::NUM_CONSTANTS> positions;
        std::iota(positions.begin(), positions.end(), IdxT{0});

        constexpr std::size_t         CAPACITY = LocalT::NUM_RESIDUALS * LocalT::NUM_CONSTANTS;
        std::array<IdxT, CAPACITY>    rows;
        std::array<IdxT, CAPACITY>    cols;
        std::array<RealT, CAPACITY>   values;
        const LocalParameters<ModelT> local{{&model}, z.data()};
        IdxT                          nnz = 0;
        Enzyme::Sparse::DgDx<LocalParameters<ModelT>>::eval(
            &local, positions.size(), residuals.data(), positions.data(), z.data() + LocalT::Q, rows.data(), cols.data(), values.data(), nnz);
        assert(static_cast<std::size_t>(nnz) <= CAPACITY);

        for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
        {
          std::array<ScalarT, LocalT::NUM_CONSTANTS> dq;
          LocalT::DqDpT::eval(&model, j, p_.getData(), dq);
          for (std::size_t k = 0; k < static_cast<std::size_t>(nnz); ++k)
          {
            const RealT weight = dq[static_cast<std::size_t>(cols[k])];
            if (weight != ZERO<RealT>)
            {
              dfdp_.add(rows[k], param_offset_ + static_cast<IdxT>(j), values[k] * weight);
            }
          }
        }
      }
      return 0;
    }

    /**
     * @brief Evaluate the Hessian of L = yB^T F - g in y, yp and the parameters
     * with sensitivities
     *
     * The blocks d2L/dx2, d2L/dx dq and d2L/dq2 for x = (y, yp, wb, ws) have a
     * sweep each, since one sweep for all variables takes Enzyme too long to
     * compile. The chain rule through q(p) gives
     * dq/dp^T d2L/dq2 dq/dp and the Hessian of dL/dq q(p) for a constant dL/dq.
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    int Component<scalar_type, index_type>::evaluateHessian(const ModelT& model)
    {
      using LocalT      = LocalModel<ModelT>;
      using VariablesT  = LocalVariables<ModelT>;
      using ParametersT = LocalParameters<ModelT>;

      const LocalT                      local{&model};
      std::array<ScalarT, LocalT::SIZE> z;
      gather<ModelT>(z.data());
      const ScalarT* x = z.data();
      const ScalarT* q = z.data() + LocalT::Q;

      std::array<IdxT, LocalT::Q>             indices;
      std::array<IdxT, LocalT::NUM_RESIDUALS> residuals;
      gatherIndices(model, indices.data(), residuals.data());
      for (std::size_t i = LocalT::YP; i < LocalT::WB; ++i)
      {
        indices[i] += yp_offset_;
      }

      std::array<RealT, LocalT::NUM_RESIDUALS> lambda{};
      std::copy_n(yB_.getData(), LocalT::NUM_VARIABLES, lambda.begin());
      if constexpr (LocalT::NUM_BUS > 0)
      {
        RealT* hB = lambda.data() + LocalT::NUM_VARIABLES;
        for (const auto terminal : Utilities::enum_values<typename ModelT::ModelDataT::Buses>())
        {
          const auto& bus = model.getBusPorts()[terminal];
          if (bus.connected())
          {
            std::copy_n(bus->yB().getData(), bus->size(), hB);
          }
          hB += 2;
        }
      }

      constexpr std::size_t CAPACITY = std::max(LocalT::Q * LocalT::Q, LocalT::NUM_CONSTANTS * std::max(LocalT::Q, LocalT::NUM_CONSTANTS));

      std::array<IdxT, CAPACITY>  rows;
      std::array<IdxT, CAPACITY>  cols;
      std::array<RealT, CAPACITY> values;
      IdxT                        nnz = 0;

      hessian_.clear();
      if constexpr (ModelT::NONLINEAR_VARIABLES)
      {
        const VariablesT variables{local, q};
        Enzyme::Sparse::D2LDx2<VariablesT>::eval(
            &variables, indices.size(), indices.data(), x, -ONE<RealT>, lambda.data(), rows.data(), cols.data(), values.data(), nnz);
        for (std::size_t k = 0; k < static_cast<std::size_t>(nnz); ++k)
        {
          hessian_.add(rows[k], cols[k], values[k]);
        }
      }

      if (param_indices_.empty())
      {
        return 0;
      }

      if constexpr (LocalT::NUM_PARAMETERS > 0)
      {
        // Derivatives of q in each parameter with sensitivities, by row of q
        std::array<std::array<RealT, LocalT::NUM_PARAMETERS>, LocalT::NUM_CONSTANTS> dqdp{};
        for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
        {
          if (param_indices_[j] != INVALID_INDEX<IdxT>)
          {
            std::array<ScalarT, LocalT::NUM_CONSTANTS> dq;
            LocalT::DqDpT::eval(&model, j, p_.getData(), dq);
            for (std::size_t i = 0; i < LocalT::NUM_CONSTANTS; ++i)
            {
              dqdp[i][j] = dq[i];
            }
          }
        }

        std::array<IdxT, LocalT::NUM_CONSTANTS> positions;
        for (std::size_t i = 0; i < LocalT::NUM_CONSTANTS; ++i)
        {
          positions[i] = INVALID_INDEX<IdxT>;
          if (std::ranges::any_of(dqdp[i], [](RealT value)
                                  { return value != ZERO<RealT>; }))
          {
            positions[i] = static_cast<IdxT>(i);
          }
        }

        nnz = 0;
        Enzyme::Sparse::D2LDxDp<LocalT>::eval(
            &local, indices.size(), positions.data(), indices.data(), x, q, -ONE<RealT>, lambda.data(), rows.data(), cols.data(), values.data(), nnz);
        for (std::size_t k = 0; k < static_cast<std::size_t>(nnz); ++k)
        {
          for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
          {
            const RealT weight = dqdp[static_cast<std::size_t>(rows[k])][j];
            if (weight != ZERO<RealT>)
            {
              hessian_.add(param_indices_[j], cols[k], weight * values[k]);
              hessian_.add(cols[k], param_indices_[j], weight * values[k]);
            }
          }
        }

        if constexpr (ModelT::NONLINEAR_PARAMETERS)
        {
          const ParametersT parameters{local, x};
          nnz = 0;
          Enzyme::Sparse::D2LDx2<ParametersT>::eval(
              &parameters, positions.size(), positions.data(), q, -ONE<RealT>, lambda.data(), rows.data(), cols.data(), values.data(), nnz);
          for (std::size_t k = 0; k < static_cast<std::size_t>(nnz); ++k)
          {
            const auto& row_weights = dqdp[static_cast<std::size_t>(rows[k])];
            const auto& col_weights = dqdp[static_cast<std::size_t>(cols[k])];
            for (std::size_t i = 0; i < LocalT::NUM_PARAMETERS; ++i)
            {
              for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
              {
                const RealT weight = row_weights[i] * col_weights[j];
                if (weight != ZERO<RealT>)
                {
                  hessian_.add(param_indices_[i], param_indices_[j], weight * values[k]);
                }
              }
            }
          }
        }

        std::array<ScalarT, LocalT::NUM_CONSTANTS> gradient{};
        Enzyme::Sparse::D2LDxDp<LocalT>::lagrangianGradient(&local, x, q, gradient.data(), -ONE<RealT>, lambda.data());

        for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
        {
          if (param_indices_[j] == INVALID_INDEX<IdxT>)
          {
            continue;
          }
          std::array<ScalarT, LocalT::NUM_PARAMETERS> column;
          LocalT::DqDpT::hessian(&model, j, p_.getData(), gradient.data(), column);
          for (std::size_t i = 0; i < LocalT::NUM_PARAMETERS; ++i)
          {
            if (param_indices_[i] != INVALID_INDEX<IdxT> && column[i] != ZERO<RealT>)
            {
              hessian_.add(param_indices_[i], param_indices_[j], column[i]);
            }
          }
        }
      }
      return 0;
    }

    /**
     * @brief Evaluate dg/dy and dg/dp = dg/dq dq/dp
     *
     * @pre The integrand does not depend on yp.
     */
    template <typename scalar_type, typename index_type>
    template <ComponentKernels<scalar_type, index_type> ModelT>
    int Component<scalar_type, index_type>::evaluateIntegrandJacobian(const ModelT& model)
    {
      using LocalT = LocalModel<ModelT>;

      using VariablesT  = LocalVariables<ModelT>;
      using ParametersT = LocalParameters<ModelT>;

      std::array<ScalarT, LocalT::SIZE> z;
      gather<ModelT>(z.data());
      const ScalarT* x = z.data();
      const ScalarT* q = z.data() + LocalT::Q;

      const LocalT                             local{&model};
      const VariablesT                         variables{local, q};
      const ParametersT                        parameters{local, x};
      std::array<RealT, LocalT::Q>             dgdx;
      std::array<RealT, LocalT::NUM_CONSTANTS> dgdq;
      Enzyme::Sparse::DfDx<VariablesT>::eval(&variables, x, dgdx.data());
      Enzyme::Sparse::DfDx<ParametersT>::eval(&parameters, q, dgdq.data());

      std::array<IdxT, LocalT::Q>             indices;
      std::array<IdxT, LocalT::NUM_RESIDUALS> residuals;
      gatherIndices(model, indices.data(), residuals.data());

      dgdy_.clear();
      for (std::size_t i = 0; i < LocalT::Q; ++i)
      {
        if (indices[i] != INVALID_INDEX<IdxT> && dgdx[i] != ZERO<RealT>)
        {
          dgdy_.add(0, indices[i], dgdx[i]);
        }
      }

      dgdp_.clear();
      for (std::size_t j = 0; j < LocalT::NUM_PARAMETERS; ++j)
      {
        std::array<ScalarT, LocalT::NUM_CONSTANTS> dq;
        LocalT::DqDpT::eval(&model, j, p_.getData(), dq);
        dgdp_.add(0, param_offset_ + static_cast<IdxT>(j), std::inner_product(dq.begin(), dq.end(), dgdq.begin(), ZERO<RealT>));
      }
      return 0;
    }
  } // namespace PhasorDynamics
} // namespace GridKit
