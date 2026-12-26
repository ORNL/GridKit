/**
 * @file D2LDxDp.hpp
 * @brief Enzyme sparse mixed Hessian of a Lagrangian in variables and parameters.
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
       * @brief Enzyme sparse mixed Hessian of
       * \f$L(x, p) = \sigma f(x, p) + \lambda^T g(x, p)\f$, by one forward sweep
       * per local variable over the reverse gradient in the parameters
       *
       * @note Not inlined, since the sparsity analysis reads all loops of the
       * calling function.
       *
       * @tparam ModelT - model with an objective and constraints of variables and parameters
       */
      template <typename ModelT>
      struct D2LDxDp
      {
        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] n_var - Number of local variables
         * @param[in] param_indices - Global index of each parameter, or INVALID_INDEX for a constant
         * @param[in] variable_indices - Global index of each local variable, or INVALID_INDEX for a constant
         * @param[in] x - Local variables
         * @param[in] p - Parameters
         * @param[in] sigma - Objective factor
         * @param[in] lambda - Multipliers of the local constraint contributions
         * @param[out] rows - Row indices, of the parameters
         * @param[out] cols - Column indices, of the variables
         * @param[out] vals - Values
         * @param[in,out] nnz - Number of nonzeros
         * @param[in] unit - One, as a run-time value. @see scaled_ident_load
         */
        template <typename ScalarT, typename IdxT, typename RealT>
        [[gnu::noinline]] static void eval(const ModelT*  model,
                                           const size_t   n_var,
                                           const IdxT*    param_indices,
                                           const IdxT*    variable_indices,
                                           const ScalarT* x,
                                           const ScalarT* p,
                                           const RealT    sigma,
                                           const RealT*   lambda,
                                           IdxT*          rows,
                                           IdxT*          cols,
                                           ScalarT*       vals,
                                           IdxT&          nnz,
                                           const ScalarT  unit = 1.0)
        {
          std::array<ScalarT, ObjectiveT::NUM_PARAMETERS> gradient{};
          for (size_t var_i = 0; var_i < n_var; ++var_i)
          {
            if (variable_indices[var_i] == INVALID_INDEX<IdxT>)
            {
              continue;
            }

            // Sparse storage. @see LowerSparseStorage.hpp
            ScalarT* seed      = __enzyme_todense<ScalarT*>((void*) scaled_ident_load<ScalarT, IdxT>,
                                                       (void*) scaled_ident_store<ScalarT, IdxT>,
                                                       var_i,
                                                       unit);
            ScalarT* dgradient = __enzyme_todense<ScalarT*>((void*) sparse_load<ScalarT, IdxT>,
                                                            (void*) sparse_store<ScalarT, IdxT>,
                                                            var_i,
                                                            1.0, // value scaling
                                                            param_indices,
                                                            variable_indices,
                                                            rows,
                                                            cols,
                                                            vals,
                                                            &nnz);

            __enzyme_fwddiff<void>((void*) lagrangianGradient<ScalarT, RealT>,
                                   enzyme_const,
                                   model,
                                   enzyme_dup,
                                   x,
                                   seed,
                                   enzyme_const,
                                   p,
                                   enzyme_dupnoneed,
                                   gradient.data(),
                                   dgradient,
                                   enzyme_const,
                                   sigma,
                                   enzyme_const,
                                   lambda);
          }
        }

        /// Add the Lagrangian gradient in the parameters to `gradient`
        template <typename ScalarT, typename RealT>
        [[gnu::always_inline]] inline static void lagrangianGradient(const ModelT*  model,
                                                                     const ScalarT* x,
                                                                     const ScalarT* p,
                                                                     ScalarT*       gradient,
                                                                     const RealT    sigma,
                                                                     const RealT*   lambda)
        {
          __enzyme_autodiff<void>((void*) lagrangian<ScalarT, RealT>,
                                  enzyme_const,
                                  model,
                                  enzyme_const,
                                  x,
                                  enzyme_dup,
                                  p,
                                  gradient,
                                  enzyme_const,
                                  sigma,
                                  enzyme_const,
                                  lambda);
        }

      private:
        using ObjectiveT   = ModelWrapper<ModelT, MemberFunctions::Objective>;
        using ConstraintsT = ModelWrapper<ModelT, MemberFunctions::Constraints>;

        template <typename ScalarT, typename RealT>
        [[gnu::always_inline]] inline static ScalarT lagrangian(const ModelT*  model,
                                                                const ScalarT* x,
                                                                const ScalarT* p,
                                                                const RealT    sigma,
                                                                const RealT*   lambda)
        {
          std::array<ScalarT, ConstraintsT::NUM_OUTPUTS> g{};
          ConstraintsT::eval(model, x, p, g.data());

          ScalarT value = sigma * ObjectiveT::eval(model, x, p);
          for (size_t i = 0; i < ConstraintsT::NUM_OUTPUTS; ++i)
          {
            value += lambda[i] * g[i];
          }
          return value;
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
