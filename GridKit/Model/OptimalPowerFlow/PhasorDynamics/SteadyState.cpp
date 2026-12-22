/**
 * @file SteadyState.cpp
 * @brief Definition of a PhasorDynamics system at steady state.
 */

#include "SteadyState.hpp"

#include <algorithm>
#include <limits>

#include <GridKit/LinearAlgebra/SparseMatrix/CooMatrix.hpp>

namespace GridKit
{
  namespace OptimalPowerFlow
  {
    /// The system writes no output files
    SteadyState::SteadyState(SystemDataT data)
    {
      data.monitor_sink.clear();
      system_ = std::make_unique<SystemT>(data);
    }

    /// The constraints and their Jacobian are those of the system
    int SteadyState::allocate()
    {
      system_->setInputVariables();
      if (system_->allocate() != 0)
      {
        return 1;
      }

      const size_t m = system_->size();
      const size_t n = m + system_->inputVariables().size();
      for (auto* vector : {&x_, &x_lower_, &x_upper_, &gradient_, &z_lower_, &z_upper_})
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

      return initialize() + evaluateHessian(0.0);
    }

    /// Start where the system initializes, without limits on the variables
    int SteadyState::initialize()
    {
      if (system_->initialize() != 0)
      {
        return 1;
      }
      system_->yp().setToZero();

      double* x = std::copy_n(system_->y().getData(), system_->size(), x_.getData());
      for (const auto* input : system_->inputVariables())
      {
        *x++ = input->readSignal();
      }

      x_lower_.setToConst(-std::numeric_limits<double>::infinity());
      x_upper_.setToConst(std::numeric_limits<double>::infinity());
      for (auto* vector : {&g_lower_, &g_upper_, &lambda_, &gradient_, &z_lower_, &z_upper_})
      {
        vector->setToZero();
      }
      return 0;
    }

    int SteadyState::evaluateConstraints()
    {
      const double* x = x_.getData();
      std::copy_n(x, system_->size(), system_->y().getData());
      system_->y().setDataUpdated();

      x += system_->size();
      for (auto* input : system_->inputVariables())
      {
        input->writeValue(*x++);
      }
      return system_->evaluateResidual();
    }

    /// The residual reads the bus voltages and signals that the derivatives use
    int SteadyState::evaluateJacobian()
    {
      return evaluateConstraints() + system_->evaluateJacobian();
    }

    int SteadyState::evaluateHessian(double)
    {
      if (evaluateConstraints() != 0 || system_->evaluateHessian(lambda_.getData()) != 0)
      {
        return 1;
      }

      // Sort the entries and add those that repeat
      const size_t n            = x_.getSize();
      auto [rows, cols, values] = system_->hessianEntries();
      LinearAlgebra::CooMatrix<double, size_t> entries(n, n, values.size());
      entries.setDataPointers(rows.data(), cols.data(), values.data(), memory::HOST);
      const std::unique_ptr<size_t[]> row_ptrs(entries.getCsrRowData());

      if (hessian_ == nullptr)
      {
        hessian_ = std::make_unique<CsrMatrixT>(n, n, entries.getNnz());
      }
      return hessian_->copyDataFrom(row_ptrs.get(), cols.data(), values.data(), memory::HOST, memory::HOST);
    }
  } // namespace OptimalPowerFlow
} // namespace GridKit
