/**
 * @file DfDws.hpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#pragma once

#include <algorithm>
#include <array>
#include <cassert>
#include <numeric>
#include <span>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/LowerSparseStorage.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>
#include <GridKit/Model/EvaluatorTraits.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Enzyme automatic differentiation Jacobian evaluator: df/dws
       *
       * @tparam ModelT - model type
       * @tparam MemberFunctions - member function parameter key
       */
      template <typename ModelT, MemberFunctions function>
      struct DfDws
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;
        using IdxT    = typename GridKit::Model::EvaluatorTraits<ModelT>::IdxT;
        using RealT   = typename GridKit::Model::EvaluatorTraits<ModelT>::RealT;

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] n_res - Number of residual functions
         * @param[in] n_var - Number of independent variables
         * @param[in] res_indices - Global residual indices
         * @param[in] var_indices - Global variable indices
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables
         * @param[in] ws - Signal variables
         * @param[out] rows - Row indices
         * @param[out] cols - Column indices
         * @param[out] vals - Values
         * @param[out] nnz - Number of nonzeros
         */
        static void eval(ModelT*        model,
                         const size_t   n_res,
                         const size_t   n_var,
                         const IdxT*    res_indices,
                         const IdxT*    var_indices,
                         const ScalarT* y,
                         const ScalarT* yp,
                         const ScalarT* wb,
                         const ScalarT* ws,
                         IdxT*          rows,
                         IdxT*          cols,
                         RealT*         vals,
                         IdxT&          nnz)
        {
          if (n_res > 0 && n_var > 0)
          {
            for (size_t var_i = 0; var_i < n_var; ++var_i)
            {
              // Sparse storage. @see LowerSparseStorage.hpp
              ScalarT* output   = __enzyme_todense<ScalarT*>((void*) ident_load<ScalarT, IdxT>,
                                                           (void*) ident_store<ScalarT, IdxT>,
                                                           var_i);
              ScalarT* d_output = __enzyme_todense<ScalarT*>((void*) sparse_load<ScalarT, IdxT>,
                                                             (void*) sparse_store<ScalarT, IdxT>,
                                                             var_i,
                                                             1.0, // value scaling
                                                             res_indices,
                                                             var_indices,
                                                             rows,
                                                             cols,
                                                             vals,
                                                             &nnz);

              // Core automatic differentiation intrinsic that will be replaced by a derivative
              // The dummy primal pointer is safe only while residuals never read back their output
              __enzyme_fwddiff<void>((void*) ModelWrapper<ModelT, function>::eval,
                                     enzyme_const,
                                     model,
                                     enzyme_const,
                                     y,
                                     enzyme_const,
                                     yp,
                                     enzyme_const,
                                     wb,
                                     enzyme_dup,
                                     ws,
                                     output, // Seed: column var_i of the identity
                                     enzyme_dupnoneed,
                                     (ScalarT*) 0x1, // Unneeded primal residual (dummy pointer)
                                     d_output);      // Column var_i of the Jacobian
            }
          }
        }

        /// Apply (df/dws)(dws/dy) for signals listed in input enum order.
        /// Reserve num_residuals * ports.maxInputNnz() entries after nnz.
        template <size_t num_residuals, typename InputsT>
        static void eval(ModelT*                  model,
                         const InputsT&           inputs,
                         const ScalarT*           wb,
                         std::span<const ScalarT> ws,
                         IdxT*                    rows,
                         IdxT*                    cols,
                         RealT*                   vals,
                         IdxT&                    nnz)
        {
          constexpr size_t num_inputs = InputsT::size();
          const auto&      residuals  = model->getResidualIndices();
          assert(residuals.size() == num_residuals);
          assert(ws.size() == num_inputs);

          std::array<IdxT, num_inputs> indices;
          std::iota(indices.begin(), indices.end(), IdxT{0});

          std::array<IdxT, num_residuals * num_inputs>  signal_rows, signal_cols;
          std::array<RealT, num_residuals * num_inputs> df_dws;
          IdxT                                          signal_nnz = 0;

          eval(model,
               residuals.size(),
               ws.size(),
               residuals.data(),
               indices.data(),
               model->y().getData(),
               model->yp().getData(),
               wb,
               ws.data(),
               signal_rows.data(),
               signal_cols.data(),
               df_dws.data(),
               signal_nnz);

          IdxT       n     = 0;
          const auto count = static_cast<size_t>(signal_nnz);
          for (size_t k = 0; k < count; ++k)
          {
            if (k == 0 || signal_cols[k] != signal_cols[k - 1])
            {
              const auto input = static_cast<typename InputsT::KeyT>(signal_cols[k]);
              n                = inputs[input].evaluateJacobian(cols + nnz, vals + nnz);
            }

            // Preserve dws/dy for the next residual using this input.
            if (k + 1 < count && signal_cols[k] == signal_cols[k + 1])
            {
              std::copy_n(cols + nnz, n, cols + nnz + n);
              std::copy_n(vals + nnz, n, vals + nnz + n);
            }

            for (IdxT j = 0; j < n; ++j)
            {
              rows[nnz]  = signal_rows[k];
              vals[nnz] *= df_dws[k];
              ++nnz;
            }
          }
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
