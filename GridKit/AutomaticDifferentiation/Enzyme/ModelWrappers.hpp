/**
 * @file ModelWrappers.hpp
 * @author Nicholson Koukpaizan (koukpaizannk@ornl.gov)
 *
 */

#pragma once

#include <cstddef>
#include <vector>

#include <GridKit/Model/EvaluatorTraits.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace Enzyme
  {
    namespace Sparse
    {
      /**
       * @brief Model member function parameter keys
       *
       */
      enum class MemberFunctions
      {
        InternalResidual,
        InternalResidualWithSignal,
        ExternalResidual,
        Objective,  //< Optimization objective
        Constraints //< Optimization internal constraints and contributions at the ports
      };

      /**
       * @brief Template definition for wrapper around residual methods inside model classes
       *
       * @tparam ModelT - model type
       * @tparam MemberFunctions - member function parameter key
       *
       */
      template <typename ModelT, MemberFunctions function>
      struct ModelWrapper
      {
      };

      /**
       * @brief Residual wrapper partial template specialization for InternalResidual
       *
       */
      template <typename ModelT>
      struct ModelWrapper<ModelT, MemberFunctions::InternalResidual>
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables
         * @param[out] f - Internal residual
         */
        static void eval(ModelT*        model,
                         const ScalarT* y,
                         const ScalarT* yp,
                         const ScalarT* wb,
                         ScalarT*       f)
        {
          model->evaluateInternalResidual(y, yp, wb, f);
        }
      };

      /**
       * @brief Residual wrapper partial template specialization for InternalResidualWithSignal
       *
       */
      template <typename ModelT>
      struct ModelWrapper<ModelT, MemberFunctions::InternalResidualWithSignal>
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] wb - Bus variables
         * @param[in] ws - Signal variables
         * @param[out] f - Internal residual
         */
        static void eval(ModelT*        model,
                         const ScalarT* y,
                         const ScalarT* yp,
                         const ScalarT* wb,
                         const ScalarT* ws,
                         ScalarT*       f)
        {
          model->evaluateInternalResidual(y, yp, wb, ws, f);
        }
      };

      /**
       * @brief Residual wrapper partial template specialization for ExternalResidual
       *
       */
      template <typename ModelT>
      struct ModelWrapper<ModelT, MemberFunctions::ExternalResidual>
      {
        using ScalarT = typename GridKit::Model::EvaluatorTraits<ModelT>::ScalarT;

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] y - Internal variables
         * @param[in] yp - Internal variable derivatives
         * @param[in] w - External variables
         * @param[out] h - External residual contributions
         */
        static void eval(ModelT*        model,
                         const ScalarT* y,
                         const ScalarT* yp,
                         const ScalarT* w,
                         ScalarT*       h)
        {
          model->evaluateExternalResidual(y, yp, w, h);
        }
      };

      /**
       * @brief Wrapper partial template specialization for an optimization objective
       */
      template <typename ModelT>
      struct ModelWrapper<ModelT, MemberFunctions::Objective>
      {
        /// Number of internal variables
        static constexpr std::size_t NUM_INTERNAL_INPUTS = Utilities::enum_size<typename ModelT::InternalVariablesT>();

        /// Number of local variables
        static constexpr std::size_t NUM_INPUTS = NUM_INTERNAL_INPUTS + Utilities::enum_size<typename ModelT::ExternalVariablesT>();

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] x - Local variables
         * @return Objective contribution
         */
        template <typename ScalarT>
        [[gnu::always_inline]] inline static ScalarT eval(const ModelT* model, const ScalarT* x)
        {
          return model->objective(x, x + NUM_INTERNAL_INPUTS);
        }
      };

      /**
       * @brief Wrapper partial template specialization for optimization constraints
       */
      template <typename ModelT>
      struct ModelWrapper<ModelT, MemberFunctions::Constraints>
      {
        /// Number of internal variables
        static constexpr std::size_t NUM_INTERNAL_INPUTS = Utilities::enum_size<typename ModelT::InternalVariablesT>();

        /// Number of internal constraints
        static constexpr std::size_t NUM_INTERNAL_OUTPUTS = Utilities::enum_size<typename ModelT::InternalConstraintsT>();

        /// Number of local constraint contributions
        static constexpr std::size_t NUM_OUTPUTS = NUM_INTERNAL_OUTPUTS + Utilities::enum_size<typename ModelT::ExternalConstraintsT>();

        /**
         * @param[in] model - Pointer to the model to be differentiated
         * @param[in] x - Local variables
         * @param[out] g - Local constraint contributions
         */
        template <typename ScalarT>
        [[gnu::always_inline]] inline static void eval(const ModelT* model, const ScalarT* x, ScalarT* g)
        {
          model->internalConstraints(x, x + NUM_INTERNAL_INPUTS, g);
          model->externalConstraints(x, x + NUM_INTERNAL_INPUTS, g + NUM_INTERNAL_OUTPUTS);
        }
      };
    } // namespace Sparse
  } // namespace Enzyme
} // namespace GridKit
