/**
 * @file DgDx.hpp
 * @brief Enzyme sparse Jacobian of optimization constraints.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/LowerSparseStorage.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Enzyme sparse constraint Jacobian, dg/dx, by one forward sweep
       * per local variable
       *
       * @note Not inlined, since the sparsity analysis reads all loops of the
       * calling function.
       *
       * @tparam ModelT - model with constraints
       */
      template <typename ModelT>
      struct DgDx
      {
        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] n_var - Number of local variables
         * @param[in] row_indices - Global row of each local constraint contribution
         * @param[in] col_indices - Global column of each local variable, or INVALID_INDEX for a constant
         * @param[in] x - Local variables
         * @param[out] rows - Row indices
         * @param[out] cols - Column indices
         * @param[out] vals - Values
         * @param[out] nnz - Number of nonzeros
         * @param[in] unit - One, as a run-time value. @see scaled_ident_load
         */
        template <typename ScalarT, typename IdxT>
        [[gnu::noinline]] static void eval(const ModelT*  model,
                                           const size_t   n_var,
                                           const IdxT*    row_indices,
                                           const IdxT*    col_indices,
                                           const ScalarT* x,
                                           IdxT*          rows,
                                           IdxT*          cols,
                                           ScalarT*       vals,
                                           IdxT&          nnz,
                                           const ScalarT  unit = 1.0)
        {
          using WrapperT = ModelWrapper<ModelT, MemberFunctions::Constraints>;

          std::array<ScalarT, WrapperT::NUM_OUTPUTS> g{};
          for (size_t var_i = 0; var_i < n_var; ++var_i)
          {
            if (col_indices[var_i] == INVALID_INDEX<IdxT>)
            {
              continue;
            }

            // Sparse storage. @see LowerSparseStorage.hpp
            ScalarT* seed = __enzyme_todense<ScalarT*>((void*) scaled_ident_load<ScalarT, IdxT>,
                                                       (void*) scaled_ident_store<ScalarT, IdxT>,
                                                       var_i,
                                                       unit);
            ScalarT* dg   = __enzyme_todense<ScalarT*>((void*) sparse_load<ScalarT, IdxT>,
                                                     (void*) sparse_store<ScalarT, IdxT>,
                                                     var_i,
                                                     1.0, // value scaling
                                                     row_indices,
                                                     col_indices,
                                                     rows,
                                                     cols,
                                                     vals,
                                                     &nnz);

            __enzyme_fwddiff<void>((void*) WrapperT::template eval<ScalarT>,
                                   enzyme_const,
                                   model,
                                   enzyme_dup,
                                   x,
                                   seed,
                                   enzyme_dupnoneed,
                                   g.data(),
                                   dg);
          }
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
