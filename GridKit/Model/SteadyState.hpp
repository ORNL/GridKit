/**
 * @file SteadyState.hpp
 * @brief Steady state of a dynamic system as an optimization problem.
 */

#pragma once

#include <algorithm>
#include <limits>
#include <memory>

#include <GridKit/Constants.hpp>
#include <GridKit/LinearAlgebra/SparseMatrix/CooMatrix.hpp>
#include <GridKit/Model/OptimizationEvaluator.hpp>

namespace GridKit
{
  namespace Model
  {
    /**
     * @brief Steady state of a dynamic system closest to the values given with `hold`
     *
     * The constraints are the residuals of the system at zero derivatives. The
     * variables are its state, then the unconnected inputs that its
     * initialization sets. The objective is half the squared distance to the
     * given values.
     *
     * @tparam system_type - Model with a Hessian and `inputVariables()`
     */
    template <typename system_type>
    class SteadyState final : public OptimizationEvaluator<double, size_t>
    {
    public:
      using SystemT = system_type;

      /// Steady state of `system`, which `allocate` and `initialize` also set up
      explicit SteadyState(SystemT* system)
        : system_(system)
      {
      }

      /// The constraints and their Jacobian are those of the system
      int allocate() override
      {
        system_->setInputVariables();
        if (system_->allocate() != 0)
        {
          return 1;
        }

        const size_t m = system_->size();
        const size_t n = m + system_->inputVariables().size();
        for (auto* vector : {&x_, &x_lower_, &x_upper_, &gradient_, &z_lower_, &z_upper_, &given_, &weight_})
        {
          vector->resize(n);
        }
        for (auto* vector : {&g_lower_, &g_upper_, &lambda_})
        {
          vector->resize(m);
        }
        g_.setData(system_->getResidual().getData(), m);

        auto* jacobian = system_->getCsrJacobian();
        jacobian_      = std::make_unique<CsrMatrixT>(m, n, jacobian->getNnz());
        jacobian_->setDataPointers(jacobian->getRowData(), jacobian->getColData(), jacobian->getValues(), memory::HOST);

        return initialize() + evaluateHessian(ZERO<RealT>);
      }

      /// The constraints are equalities
      int tagInequality() override
      {
        return 0;
      }

      /// Start where the system initializes, with no given values
      int initialize() override
      {
        if (system_->initialize() != 0)
        {
          return 1;
        }
        system_->yp().setToZero();

        RealT* x = std::copy_n(system_->y().getData(), system_->size(), x_.getData());
        for (const auto* input : system_->inputVariables())
        {
          *x++ = input->readSignal();
        }

        x_lower_.setToConst(-std::numeric_limits<RealT>::infinity());
        x_upper_.setToConst(std::numeric_limits<RealT>::infinity());
        for (auto* vector : {&g_lower_, &g_upper_, &lambda_, &gradient_, &z_lower_, &z_upper_, &given_, &weight_})
        {
          vector->setToZero();
        }
        return 0;
      }

      /// Hold a variable as close to `value` as the steady state allows
      void hold(IdxT index, RealT value)
      {
        given_.getData()[index]  = value;
        weight_.getData()[index] = ONE<RealT>;
      }

      int evaluateObjective() override
      {
        f_ = ZERO<RealT>;
        for (IdxT i = 0; i < size(); ++i)
        {
          const RealT error  = x_.getData()[i] - given_.getData()[i];
          f_                += HALF<RealT> * weight_.getData()[i] * error * error;
        }
        return 0;
      }

      int evaluateGradient() override
      {
        for (IdxT i = 0; i < size(); ++i)
        {
          gradient_.getData()[i] = weight_.getData()[i] * (x_.getData()[i] - given_.getData()[i]);
        }
        return 0;
      }

      int evaluateConstraints() override
      {
        const RealT* x = x_.getData();
        std::copy_n(x, system_->size(), system_->y().getData());
        system_->y().setDataUpdated();

        x += system_->size();
        for (auto* input : system_->inputVariables())
        {
          input->writeValue(*x++);
        }
        return system_->evaluateResidual();
      }

      /// The residual reads the external variables that the derivatives use
      int evaluateJacobian() override
      {
        return evaluateConstraints() + system_->evaluateJacobian();
      }

      int evaluateHessian(RealT sigma) override
      {
        if (evaluateConstraints() != 0 || system_->evaluateHessian(lambda_.getData()) != 0)
        {
          return 1;
        }

        auto [rows, cols, values] = system_->hessianEntries();
        for (IdxT i = 0; i < size(); ++i)
        {
          rows.push_back(i);
          cols.push_back(i);
          values.push_back(sigma * weight_.getData()[i]);
        }

        // Sort the entries and add those that repeat
        LinearAlgebra::CooMatrix<RealT, IdxT> entries(size(), size(), values.size());
        entries.setDataPointers(rows.data(), cols.data(), values.data(), memory::HOST);
        const std::unique_ptr<IdxT[]> row_ptrs(entries.getCsrRowData());

        if (hessian_ == nullptr)
        {
          hessian_ = std::make_unique<CsrMatrixT>(size(), size(), entries.getNnz());
        }
        return hessian_->copyDataFrom(row_ptrs.get(), cols.data(), values.data(), memory::HOST, memory::HOST);
      }

    private:
      SystemT* system_;

      RealVectorT given_;  ///< Given values
      RealVectorT weight_; ///< One where a value is given, zero elsewhere
    };
  } // namespace Model
} // namespace GridKit
