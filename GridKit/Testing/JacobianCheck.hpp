/**
 * @file JacobianCheck.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Jacobian of a model against central differences of its residual.
 */

#pragma once

#include <cmath>
#include <limits>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Testing/Testing.hpp>
#include <GridKit/Utilities/MapFromCsr.hpp>

namespace GridKit
{
  namespace Testing
  {
    /**
     * @brief Central difference of the residual along variable `column`, whose
     *        derivative moves `alpha` times as fast.
     *
     * @param[in,out] model Model evaluated, whose values are restored.
     * @param[in] column Variable to perturb.
     * @param[in] alpha Coefficient of the derivative.
     * @return The difference of each residual, or none if an evaluation fails.
     */
    template <typename ScalarT, typename IdxT>
    std::vector<ScalarT> residualDifference(Model::Evaluator<ScalarT, IdxT>& model, IdxT column, ScalarT alpha)
    {
      ScalarT*      y          = model.y().getData();
      ScalarT*      yp         = model.yp().getData();
      const ScalarT value      = y[column];
      const ScalarT derivative = yp[column];
      const ScalarT h          = std::cbrt(std::numeric_limits<ScalarT>::epsilon()) * (ONE<ScalarT> + std::abs(value));

      std::vector<ScalarT> difference(model.size(), ZERO<ScalarT>);
      bool                 evaluated = true;
      for (const ScalarT sign : {ONE<ScalarT>, MINUS_ONE<ScalarT>})
      {
        y[column]  = value + sign * h;
        yp[column] = derivative + sign * alpha * h;
        evaluated  = evaluated && model.evaluateResidual() == 0;

        const ScalarT* f = model.getResidual().getData();
        for (IdxT row = 0; row < model.size(); ++row)
        {
          difference[row] += sign * f[row] / (TWO<ScalarT> * h);
        }
      }

      y[column]  = value;
      yp[column] = derivative;
      if (!evaluated)
      {
        difference.clear();
      }
      return difference;
    }

    /**
     * @brief Whether the CSR Jacobian of `model` at time `t` and its current
     *        values is dF/dy + alpha dF/dy', and stores every nonzero difference.
     *
     * @param[in,out] model Model evaluated, whose values are restored.
     * @param[in] t Time.
     * @param[in] alpha Coefficient of dF/dy'.
     * @param[in] tol Tolerance of each entry.
     * @return Whether every entry matches.
     */
    template <typename ScalarT, typename IdxT>
    bool jacobianMatchesResidual(Model::Evaluator<ScalarT, IdxT>& model, ScalarT t, ScalarT alpha, ScalarT tol)
    {
      model.updateTime(t, alpha);
      if (model.evaluateJacobian() != 0 || model.getCsrJacobian() == nullptr)
      {
        return false;
      }
      const auto jacobian = MapFromCsr(model.getCsrJacobian());

      for (IdxT column = 0; column < model.size(); ++column)
      {
        const auto difference = residualDifference(model, column, alpha);
        if (difference.size() != model.size())
        {
          return false;
        }

        for (IdxT row = 0; row < model.size(); ++row)
        {
          ScalarT stored = ZERO<ScalarT>;
          if (jacobian[row].contains(column))
          {
            stored = jacobian[row].at(column);
          }
          if (!isEqual(stored, difference[row], tol))
          {
            return false;
          }
        }
      }
      return true;
    }
  } // namespace Testing
} // namespace GridKit
