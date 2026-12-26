/**
 * @file D2FDx2.hpp
 * @brief Enzyme second derivatives of a residual weighted by adjoint variables.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <cstddef>
#include <vector>

#include <GridKit/AutomaticDifferentiation/Enzyme/D2LDx2.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/DfDp.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /// Real and imaginary bus voltage, which an infinite bus also has
      inline constexpr size_t NUM_BUS_VARIABLES = 2;

      /**
       * @brief Residual functions as the constraints of a Lagrangian, whose
       * multipliers are the adjoint variables
       *
       * The local variables are the internal variables, the two bus voltages,
       * and the signals.
       *
       * @tparam ModelT - model type
       * @tparam function - residual function
       * @tparam InternalVariablesT - enumeration of the internal variables
       * @tparam ExternalVariablesT - enumeration with at least the signals
       */
      template <typename ModelT, MemberFunctions function, typename InternalVariablesT, typename ExternalVariablesT>
      struct ResidualConstraints
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        static constexpr size_t NUM_INTERNAL  = Utilities::enum_size<InternalVariablesT>();
        static constexpr size_t NUM_VARIABLES = NUM_INTERNAL + NUM_BUS_VARIABLES + Utilities::enum_size<ExternalVariablesT>();

        ModelT*        model;
        const ScalarT* yp;
      };

      /// Zero objective, which leaves the constraints
      template <typename ModelT, MemberFunctions function, typename InternalVariablesT, typename ExternalVariablesT>
      struct ModelWrapper<ResidualConstraints<ModelT, function, InternalVariablesT, ExternalVariablesT>, MemberFunctions::Objective>
      {
        using ConstraintsT = ResidualConstraints<ModelT, function, InternalVariablesT, ExternalVariablesT>;

        static constexpr size_t NUM_INPUTS = ConstraintsT::NUM_VARIABLES;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const ConstraintsT*, const ScalarT*)
        {
          return ScalarT{};
        }
      };

      /// Residual functions of the local variables
      template <typename ModelT, MemberFunctions function, typename InternalVariablesT, typename ExternalVariablesT>
      struct ModelWrapper<ResidualConstraints<ModelT, function, InternalVariablesT, ExternalVariablesT>, MemberFunctions::Constraints>
      {
        using ConstraintsT = ResidualConstraints<ModelT, function, InternalVariablesT, ExternalVariablesT>;

        static constexpr size_t NUM_OUTPUTS = ConstraintsT::NUM_INTERNAL;

        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const ConstraintsT* constraints, const ScalarT* x, ScalarT* f)
        {
          const ScalarT* wb = x + ConstraintsT::NUM_INTERNAL;
          if constexpr (function == MemberFunctions::InternalResidualWithSignal)
          {
            constraints->model->evaluateInternalResidual(x, constraints->yp, wb, wb + NUM_BUS_VARIABLES, f);
          }
          else
          {
            constraints->model->evaluateInternalResidual(x, constraints->yp, wb, f);
          }
        }
      };

      /**
       * @brief Enzyme sparse Hessian of \f$y_B^T f\f$ in the local variables
       *
       * Only for a nonlinear residual, since Enzyme rejects an empty pattern.
       */
      template <typename ModelT, MemberFunctions function, typename InternalVariablesT, typename ExternalVariablesT>
      struct D2FDx2
      {
        using ConstraintsT = ResidualConstraints<ModelT, function, InternalVariablesT, ExternalVariablesT>;
        using ScalarT      = typename ConstraintsT::ScalarT;

        /**
         * @brief Append the entries of the Hessian
         *
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] y_indices - Indices of the internal variables
         * @param[in] wb_indices - Indices of the bus variables
         * @param[in] ws_indices - Indices of the signal variables
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables, null for a residual without a bus
         * @param[in] ws - Signal variables, null for a residual without signals
         * @param[in] yB - Adjoint variables of the residual functions
         * @param[in,out] entries - Entries of the Hessian
         */
        template <typename IdxT, typename EntriesT>
        static void eval(ModelT*                  model,
                         const std::vector<IdxT>& y_indices,
                         const std::vector<IdxT>& wb_indices,
                         const std::vector<IdxT>& ws_indices,
                         const ScalarT*           y,
                         const ScalarT*           yp,
                         const ScalarT*           wb,
                         const ScalarT*           ws,
                         const ScalarT*           yB,
                         EntriesT&                entries)
        {
          constexpr size_t NUM_VARIABLES = ConstraintsT::NUM_VARIABLES;
          constexpr size_t WB            = ConstraintsT::NUM_INTERNAL;
          constexpr size_t WS            = WB + NUM_BUS_VARIABLES;

          // Local variables live on the stack, where Enzyme's sparsity analysis works.
          std::array<ScalarT, NUM_VARIABLES> x{};
          std::array<IdxT, NUM_VARIABLES>    indices;
          indices.fill(INVALID_INDEX<IdxT>);
          std::copy_n(y, y_indices.size(), x.begin());
          if (wb != nullptr)
          {
            std::copy_n(wb, NUM_BUS_VARIABLES, x.begin() + WB);
          }
          std::copy_n(ws, ws_indices.size(), x.begin() + WS);
          std::copy(y_indices.begin(), y_indices.end(), indices.begin());
          std::copy(wb_indices.begin(), wb_indices.end(), indices.begin() + WB);
          std::copy(ws_indices.begin(), ws_indices.end(), indices.begin() + WS);

          std::array<IdxT, NUM_VARIABLES * NUM_VARIABLES>    rows;
          std::array<IdxT, NUM_VARIABLES * NUM_VARIABLES>    cols;
          std::array<ScalarT, NUM_VARIABLES * NUM_VARIABLES> vals;
          IdxT                                               nnz = 0;

          const ConstraintsT constraints{model, yp};

          // Enzyme needs a run-time number of variables for the loop.
          D2LDx2<ConstraintsT>::eval(&constraints,
                                     WS + ws_indices.size(),
                                     indices.data(),
                                     x.data(),
                                     ScalarT{},
                                     yB,
                                     rows.data(),
                                     cols.data(),
                                     vals.data(),
                                     nnz);
          assert(nnz <= vals.size());

          for (size_t i = 0; i < static_cast<size_t>(nnz); ++i)
          {
            entries.add(rows[i], cols[i], vals[i]);
          }
        }
      };

      /**
       * @brief Enzyme second derivatives of \f$y_B^T f\f$ in one parameter and in
       * the local variables, their derivatives, and the parameters
       *
       * One forward sweep per selected parameter over the reverse gradient.
       */
      template <typename ModelT, MemberFunctions function>
      struct D2FDxDp
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        /**
         * @brief Append the entries of the Hessian
         *
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] n_res - Number of residual functions
         * @param[in] y_indices - Indices of the internal variables
         * @param[in] yp_offset - Index of a derivative less that of its variable
         * @param[in] wb_indices - Indices of the bus variables
         * @param[in] ws_indices - Indices of the signal variables
         * @param[in] p_indices - Indices of the parameters, invalid if not selected
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables, null for a residual without a bus
         * @param[in] ws - Signal variables, null for a residual without signals
         * @param[in] yB - Adjoint variables of the residual functions
         * @param[in,out] entries - Entries of the Hessian
         */
        template <typename IdxT, typename EntriesT>
        static void eval(ModelT*                  model,
                         const size_t             n_res,
                         const std::vector<IdxT>& y_indices,
                         const IdxT               yp_offset,
                         const std::vector<IdxT>& wb_indices,
                         const std::vector<IdxT>& ws_indices,
                         const std::vector<IdxT>& p_indices,
                         const ScalarT*           y,
                         const ScalarT*           yp,
                         const ScalarT*           wb,
                         const ScalarT*           ws,
                         const ScalarT*           yB,
                         EntriesT&                entries)
        {
          for (size_t p = 0; p < p_indices.size(); ++p)
          {
            if (p_indices[p] == INVALID_INDEX<IdxT>)
            {
              continue;
            }

            ModelShadow d_model;  // Seed
            ModelShadow g_model;  // Gradient in the parameters
            ModelShadow dg_model; // Tangent of the gradient in the parameters
            *d_model.get()->ModelT::parameters()[p] = ONE<ScalarT>;

            Tangent g_y(y_indices.size());
            Tangent g_yp(y_indices.size());
            Tangent g_wb(NUM_BUS_VARIABLES);
            Tangent g_ws(ws_indices.size());
            Tangent f(n_res);
            Tangent d_f(n_res);
            std::copy_n(yB, n_res, d_f.value.begin()); // The reverse sweep overwrites its seed

            __enzyme_fwddiff<void>((void*) gradient,
                                   enzyme_dup,
                                   model,
                                   d_model.get(),
                                   enzyme_dup,
                                   g_model.get(),
                                   dg_model.get(),
                                   enzyme_const,
                                   y,
                                   enzyme_dup,
                                   g_y.value.data(),
                                   g_y.tangent.data(),
                                   enzyme_const,
                                   yp,
                                   enzyme_dup,
                                   g_yp.value.data(),
                                   g_yp.tangent.data(),
                                   enzyme_const,
                                   wb,
                                   enzyme_dup,
                                   g_wb.value.data(),
                                   g_wb.tangent.data(),
                                   enzyme_const,
                                   ws,
                                   enzyme_dup,
                                   g_ws.value.data(),
                                   g_ws.tangent.data(),
                                   enzyme_dup,
                                   f.value.data(),
                                   f.tangent.data(),
                                   enzyme_dup,
                                   d_f.value.data(),
                                   d_f.tangent.data());

            addSymmetric(y_indices, IdxT{0}, p_indices[p], g_y.tangent, entries);
            addSymmetric(y_indices, yp_offset, p_indices[p], g_yp.tangent, entries);
            addSymmetric(wb_indices, IdxT{0}, p_indices[p], g_wb.tangent, entries);
            addSymmetric(ws_indices, IdxT{0}, p_indices[p], g_ws.tangent, entries);

            const auto dg_parameters = dg_model.get()->ModelT::parameters();
            for (size_t i = 0; i < p_indices.size(); ++i)
            {
              if (p_indices[i] != INVALID_INDEX<IdxT>)
              {
                entries.add(p_indices[i], p_indices[p], *dg_parameters[i]);
              }
            }
          }
        }

      private:
        /// Zeroed storage in the layout of the model
        class ModelShadow
        {
        public:
          ModelT* get()
          {
            return reinterpret_cast<ModelT*>(storage_.data());
          }

        private:
          alignas(ModelT) std::array<std::byte, sizeof(ModelT)> storage_{};
        };

        /// Zero vector and its tangent
        struct Tangent
        {
          explicit Tangent(size_t size)
            : value(size),
              tangent(size)
          {
          }

          std::vector<ScalarT> value;
          std::vector<ScalarT> tangent;
        };

        /// Gradient of d_f^T f in the model, the variables and their derivatives
        static void gradient(ModelT*        model,
                             ModelT*        g_model,
                             const ScalarT* y,
                             ScalarT*       g_y,
                             const ScalarT* yp,
                             ScalarT*       g_yp,
                             const ScalarT* wb,
                             ScalarT*       g_wb,
                             const ScalarT* ws,
                             ScalarT*       g_ws,
                             ScalarT*       f,
                             ScalarT*       d_f)
        {
          __enzyme_autodiff<void>((void*) DfDp<ModelT, function>::residual,
                                  enzyme_dup,
                                  model,
                                  g_model,
                                  enzyme_dup,
                                  y,
                                  g_y,
                                  enzyme_dup,
                                  yp,
                                  g_yp,
                                  enzyme_dup,
                                  wb,
                                  g_wb,
                                  enzyme_dup,
                                  ws,
                                  g_ws,
                                  enzyme_dup,
                                  f,
                                  d_f);
        }

        /// Append the row and the column of one parameter
        template <typename IdxT, typename EntriesT>
        static void addSymmetric(const std::vector<IdxT>&    indices,
                                 const IdxT                  offset,
                                 const IdxT                  p_index,
                                 const std::vector<ScalarT>& values,
                                 EntriesT&                   entries)
        {
          for (size_t i = 0; i < indices.size(); ++i)
          {
            if (indices[i] != INVALID_INDEX<IdxT>)
            {
              entries.add(indices[i] + offset, p_index, values[i]);
              entries.add(p_index, indices[i] + offset, values[i]);
            }
          }
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
