/**
 * @file DgDx.hpp
 * @brief Enzyme sparse Jacobian of the outputs of a model by all its inputs.
 */

#pragma once

#include <array>
#include <cstddef>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/LowerSparseStorage.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>
#include <GridKit/Constants.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Enzyme sparse Jacobian dg/dx, by one forward sweep per local
       * variable
       *
       * @note Not inlined, since the sparsity analysis reads all loops of the
       * calling function.
       *
       * @tparam model_type Model to differentiate.
       * @tparam function Equations exposed by the model wrapper.
       */
      template <typename model_type, MemberFunctions function = MemberFunctions::Constraints>
      struct DgDx
      {
      private:
        using ModelT = model_type;

      public:
        /**
         * @brief Append the nonzero derivatives of the selected equations.
         * @tparam scalar_type Model scalar type.
         * @tparam index_type System index type.
         * @param[in] model Pointer to the model to be differentiated
         * @param[in] n_var Number of local variables
         * @param[in] row_indices Global row of each local output
         * @param[in] col_indices Global columns or INVALID_INDEX for constants.
         * @param[in] x Local variables
         * @param[out] rows Row indices
         * @param[out] cols Column indices
         * @param[out] vals Values
         * @param[in,out] nnz Number of nonzeros
         * @param[in] unit Run-time unit seed. @see scaled_ident_load
         */
        template <typename scalar_type, typename index_type>
        [[gnu::noinline]] static void eval(const ModelT*      model,
                                           const size_t       n_var,
                                           const index_type*  row_indices,
                                           const index_type*  col_indices,
                                           const scalar_type* x,
                                           index_type*        rows,
                                           index_type*        cols,
                                           scalar_type*       vals,
                                           index_type&        nnz,
                                           const scalar_type  unit = ONE<scalar_type>)
        {
          using ScalarT  = scalar_type;
          using IdxT     = index_type;
          using WrapperT = ModelWrapper<ModelT, function>;

          std::array<ScalarT, WrapperT::NUM_OUTPUTS> g{};
          for (size_t var_i = 0; var_i < n_var; ++var_i)
          {
            if (col_indices[var_i] == INVALID_INDEX<IdxT>)
            {
              continue;
            }

            // Sparse storage. @see LowerSparseStorage.hpp
            ScalarT* seed = __enzyme_todense<ScalarT*>((void*) scaled_ident_load<ScalarT>,
                                                       (void*) scaled_ident_store<ScalarT>,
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
