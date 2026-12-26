/**
 * @file DfDp.hpp
 * @brief Enzyme product of a transposed parameter Jacobian and adjoint variables.
 */

#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>
#include <GridKit/AutomaticDifferentiation/Enzyme/ModelWrappers.hpp>
#include <GridKit/Model/EvaluatorTraits.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Enzyme parameter gradient of a residual, by one reverse sweep
       *
       * @tparam ModelT - model type
       * @tparam MemberFunctions - member function parameter key
       */
      template <typename ModelT, MemberFunctions function>
      struct DfDp
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        /**
         * @brief Add -(df/dp)^T yB to the adjoint integrand
         *
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] n_res - Number of residual functions
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables
         * @param[in] ws - Signal variables, null for a residual without signals
         * @param[in] yB - Adjoint variables of the residual functions
         * @param[in,out] gB - Adjoint integrand of the model parameters
         */
        static void eval(ModelT*        model,
                         const size_t   n_res,
                         const ScalarT* y,
                         const ScalarT* yp,
                         const ScalarT* wb,
                         const ScalarT* ws,
                         const ScalarT* yB,
                         ScalarT*       gB)
        {
          if (n_res > 0)
          {
            // Zeroed storage in the layout of the model receives the gradient of its members
            alignas(ModelT) std::array<std::byte, sizeof(ModelT)> storage{};
            ModelT*                                               d_model = reinterpret_cast<ModelT*>(storage.data());

            std::vector<ScalarT> f(n_res);
            std::vector<ScalarT> d_f(yB, yB + n_res); // The reverse sweep overwrites its seed

            __enzyme_autodiff<void>((void*) residual,
                                    enzyme_dup,
                                    model,
                                    d_model,
                                    enzyme_const,
                                    y,
                                    enzyme_const,
                                    yp,
                                    enzyme_const,
                                    wb,
                                    enzyme_const,
                                    ws,
                                    enzyme_dup,
                                    f.data(),
                                    d_f.data());

            for (const auto* d_param : d_model->ModelT::parameters())
            {
              if (d_param != nullptr)
              {
                *gB -= *d_param;
              }
              ++gB;
            }
          }
        }

      private:
        /// Residual as a function of the parameters, through their derived constants
        static void residual(ModelT*        model,
                             const ScalarT* y,
                             const ScalarT* yp,
                             const ScalarT* wb,
                             const ScalarT* ws,
                             ScalarT*       f)
        {
          model->ModelT::setDerivedParameters();
          if constexpr (function == MemberFunctions::InternalResidualWithSignal)
          {
            ModelWrapper<ModelT, function>::eval(model, y, yp, wb, ws, f);
          }
          else
          {
            ModelWrapper<ModelT, function>::eval(model, y, yp, wb, f);
          }
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
