/**
 * @file DqDp.hpp
 * @brief Enzyme derivatives of the constants a model derives from its parameters.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cstddef>

#include <GridKit/AutomaticDifferentiation/Enzyme/EnzymeDefinitions.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Enzyme derivatives of `setDerivedParameters()`, which maps the
       * parameters p to q, the parameters and the derived constants
       *
       * The map branches, which the sparsity analysis does not support, so its
       * sweeps are dense and not inlined into a function that has a sparse one.
       *
       * @tparam ModelT - model type
       * @tparam NUM_PARAMETERS - Number of parameters
       * @tparam SIZE - Number of parameters and derived constants
       */
      template <typename ModelT, std::size_t NUM_PARAMETERS, std::size_t SIZE>
      struct DqDp
      {
        /**
         * @brief Column of dq/dp
         *
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] p_i - Parameter
         * @param[in] p - Parameters and derived constants
         * @param[out] dq - Derivatives of the parameters and derived constants
         */
        template <typename ScalarT>
        [[gnu::noinline]] static void eval(const ModelT* model, const std::size_t p_i, const ScalarT* p, std::array<ScalarT, SIZE>& dq)
        {
          std::array<ScalarT, SIZE> q;
          std::copy_n(p, SIZE, q.begin());

          dq.fill(0.0);
          dq[p_i] = 1.0;
          __enzyme_fwddiff<void>((void*) map<ScalarT>, enzyme_const, model, enzyme_dup, q.data(), dq.data());
        }

        /**
         * @brief Column of the Hessian of \f$\lambda^T q(p)\f$
         *
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] p_i - Parameter
         * @param[in] p - Parameters and derived constants
         * @param[in] lambda - Multipliers of the parameters and derived constants
         * @param[out] column - Second derivatives with respect to the parameters
         */
        template <typename ScalarT>
        [[gnu::noinline]] static void hessian(const ModelT*                        model,
                                              const std::size_t                    p_i,
                                              const ScalarT*                       p,
                                              const ScalarT*                       lambda,
                                              std::array<ScalarT, NUM_PARAMETERS>& column)
        {
          std::array<ScalarT, SIZE>           seed{};
          std::array<ScalarT, NUM_PARAMETERS> gradient{};

          seed[p_i] = 1.0;
          column.fill(0.0);
          __enzyme_fwddiff<void>((void*) weightedGradient<ScalarT>,
                                 enzyme_const,
                                 model,
                                 enzyme_dup,
                                 p,
                                 seed.data(),
                                 enzyme_const,
                                 lambda,
                                 enzyme_dup,
                                 gradient.data(),
                                 column.data());
        }

      private:
        template <typename ScalarT>
        static void map(const ModelT* model, ScalarT* q)
        {
          model->setDerivedParameters(q);
        }

        template <typename ScalarT>
        static ScalarT weighted(const ModelT* model, const ScalarT* p, const ScalarT* lambda)
        {
          std::array<ScalarT, SIZE> q;
          std::copy_n(p, SIZE, q.begin());
          model->setDerivedParameters(q.data());

          ScalarT sum = 0.0;
          for (std::size_t i = 0; i < SIZE; ++i)
          {
            sum += lambda[i] * q[i];
          }
          return sum;
        }

        template <typename ScalarT>
        static void weightedGradient(const ModelT* model, const ScalarT* p, const ScalarT* lambda, ScalarT* gradient)
        {
          std::array<ScalarT, SIZE> full{};
          __enzyme_autodiff<void>((void*) weighted<ScalarT>,
                                  enzyme_const,
                                  model,
                                  enzyme_dup,
                                  p,
                                  full.data(),
                                  enzyme_const,
                                  lambda);
          std::copy_n(full.begin(), NUM_PARAMETERS, gradient);
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
