/**
 * @file Component.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Base class of EMT components.
 */

#pragma once

#include <algorithm>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/StateData.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief Internal equations, external inputs and bus coupling terms.
     *
     * The system gathers inputs into w and sums h into the bus balances.
     * A connected signal reads an internal variable of its producer.
     * @tparam scalar_type Scalar used to evaluate the component.
     * @tparam index_type Index into the system vectors.
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::Evaluator<scalar_type, index_type>
    {
    protected:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using EvaluatorT = Model::Evaluator<ScalarT, IdxT>;
      using RealT      = typename EvaluatorT::RealT;
      using VectorT    = typename EvaluatorT::VectorT;
      using IdxVectorT = LinearAlgebra::Vector<IdxT, IdxT>;

    public:
      /// Offset and width of a signal in the corresponding vector.
      struct SignalBlock
      {
        IdxT                offset{};
        IdxT                size{};
        std::optional<IdxT> opening_current{}; ///< First local current variable for a switch command
      };

      /// Return the block in the system input vector for an open input.
      virtual std::optional<SignalBlock> openInput(std::string_view) const
      {
        return std::nullopt;
      }

      /// Coordinate entries and the partials used for initialization and tagging.
      struct CooBuffer
      {
        std::vector<IdxT>  rows;
        std::vector<IdxT>  columns;
        std::vector<RealT> values;
        std::vector<RealT> dfdy;
        std::vector<RealT> dfdyp;
      };

      const CooBuffer& coo() const
      {
        return coo_;
      }

      IdxT nnz() override
      {
        return static_cast<IdxT>(coo_.rows.size());
      }

      /// Allocate unbound storage and reset port and Jacobian maps.
      int allocate() override
      {
        if (!allocated_ || y_.getSize() != size_
            || w_.getSize() != w_size_ || h_.getSize() != h_size_)
        {
          y_.resize(size_);
          yp_.resize(size_);
          w_.resize(w_size_);
          f_.resize(size_);
          h_.resize(h_size_);
          abs_tol_.resize(size_);
          y_indices_.resize(size_);
          w_indices_.resize(w_size_);
          f_indices_.resize(size_);
          h_indices_.resize(h_size_);

          y_.setToZero();
          yp_.setToZero();
          w_.setToZero();
          std::iota(y_indices_.getData(), y_indices_.getData() + size_, IdxT{0});
          y_indices_.setDataUpdated();
          std::iota(f_indices_.getData(), f_indices_.getData() + size_, IdxT{0});
          f_indices_.setDataUpdated();
        }
        if (w_size_ > 0)
        {
          w_indices_.setToConst(INVALID_INDEX<IdxT>);
        }
        if (h_size_ > 0)
        {
          h_indices_.setToConst(INVALID_INDEX<IdxT>);
        }
        tag_.assign(size_, false);
        w_tag_.assign(w_size_, false);
        coo_           = {};
        pattern_fixed_ = false;
        allocated_     = true;
        return 0;
      }

      /// Report configuration problems.
      virtual Model::ConfigurationChecks verify() const = 0;

      /// Replace the initial values. A model that declares some overrides this.
      virtual void setInitialValues(const DeviceState<RealT>& state)
      {
        if (!state.empty())
        {
          throw std::invalid_argument("This component does not accept initial values");
        }
      }

      /// Complete local variables and derivatives after all sources have initialized.
      /// Published signal values must already be available before the gather.
      virtual int initializeFromInputs()
      {
        return 0;
      }

      /**
       * @brief Map external inputs and coupling terms to their assembly indices.
       *
       * Called by SystemModel::allocate() after verify(). Unconnected inputs
       * keep INVALID_INDEX and retain the command supplied by the application.
       */
      virtual int setIndices()
      {
        return 0;
      }

      /// No-op, since the system tags the variables from the Jacobian
      int tagDifferentiable() override
      {
        return 0;
      }

      /// The relative tolerance, unless a model scales its own
      int setAbsoluteTolerance(RealT rel_tol) override
      {
        return abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      }

      IdxT size() override final
      {
        return size_;
      }

      IdxT inputSize() const
      {
        return w_size_;
      }

      IdxT couplingSize() const
      {
        return h_size_;
      }

      VectorT& y() override
      {
        return y_;
      }

      const VectorT& y() const override
      {
        return y_;
      }

      VectorT& yp() override
      {
        return yp_;
      }

      const VectorT& yp() const override
      {
        return yp_;
      }

      std::vector<bool>& tag() override
      {
        return tag_;
      }

      const std::vector<bool>& tag() const override
      {
        return tag_;
      }

      VectorT& absoluteTolerance() override
      {
        return abs_tol_;
      }

      const VectorT& absoluteTolerance() const override
      {
        return abs_tol_;
      }

      VectorT& getResidual() override
      {
        return f_;
      }

      const VectorT& getResidual() const override
      {
        return f_;
      }

      /// Contributions to equations owned by other models.
      VectorT& getCouplingResidual()
      {
        return h_;
      }

      const VectorT& getCouplingResidual() const
      {
        return h_;
      }

      /**
       * @brief Bind this component's vectors to system storage.
       *
       * The state, derivative, residual and tolerance share the slice
       * [offset, offset + size()). The inputs and coupling residuals use
       * [w_offset, w_offset + inputSize()) and [h_offset, h_offset + couplingSize()).
       *
       * @param[in,out] system Owner of the vectors and global indices.
       * @param[in] offset First internal variable and equation.
       * @param[in] w_offset First external input.
       * @param[in] h_offset First external contribution.
       * @return Zero on success, nonzero if a slice cannot be bound.
       */
      int bind(Component& system, IdxT offset, IdxT w_offset, IdxT h_offset)
      {
        if (offset > system.size_ || size_ > system.size_ - offset
            || w_offset > system.w_size_ || w_size_ > system.w_size_ - w_offset
            || h_offset > system.h_size_ || h_size_ > system.h_size_ - h_offset)
        {
          Log::error() << "Component exceeds the system vector sizes\n";
          return -1;
        }

        if (y_.setData(system.y_.getData() + offset, size_) != 0
            || yp_.setData(system.yp_.getData() + offset, size_) != 0
            || w_.setData(system.w_.getData() + w_offset, w_size_) != 0
            || f_.setData(system.f_.getData() + offset, size_) != 0
            || h_.setData(system.h_.getData() + h_offset, h_size_) != 0
            || abs_tol_.setData(system.abs_tol_.getData() + offset, size_) != 0
            || y_indices_.setData(system.y_indices_.getData() + offset, size_) != 0
            || f_indices_.setData(system.f_indices_.getData() + offset, size_) != 0
            || w_indices_.setData(system.w_indices_.getData() + w_offset, w_size_) != 0
            || h_indices_.setData(system.h_indices_.getData() + h_offset, h_size_) != 0)
        {
          Log::error() << "Failed to bind component vectors to system storage\n";
          return -1;
        }
        input_offset_ = w_offset;
        allocated_    = true;
        return allocate();
      }

      const std::vector<bool>& inputDerivatives() const
      {
        return w_tag_;
      }

      IdxT getVariableIndex(IdxT local_index) const
      {
        return y_indices_.getData()[local_index];
      }

      const IdxVectorT& getVariableIndices() const
      {
        return y_indices_;
      }

      const IdxVectorT& getResidualIndices() const
      {
        return f_indices_;
      }

      bool hasJacobian() override
      {
        return true;
      }

      void updateTime(RealT t, RealT a) override
      {
        time_  = t;
        alpha_ = a;
      }

      /**
       * @brief Set system frequency and power bases.
       *
       * @param[in] freq_system_base - System frequency base in Hz.
       * @param[in] va_system_base - System power base in VA.
       */
      virtual void setSystemBase(RealT freq_system_base, RealT va_system_base)
      {
        freq_system_base_ = freq_system_base;
        va_system_base_   = va_system_base;
      }

    protected:
      /**
       * @brief Log every problem verify() reports.
       *
       * @return true when the configuration has no problems.
       */
      [[nodiscard]] bool verifyAndLog() const
      {
        const auto checks = verify();
        for (const auto& error : checks.errors())
        {
          Log::error() << error << '\n';
        }
        return checks.passed();
      }

      /**
       * @brief Set a block of initial values and their time derivatives.
       * @param[in] offset First local variable.
       * @param[in] size Number of variables.
       * @param[in] value Constants or peak phasors in local order.
       * @return 0 on success, negative for an invalid initial state.
       */
      int initializeVariables(IdxT offset, IdxT size, const InitialValue<RealT>& value)
      {
        if (offset > size_ || size > size_ - offset
            || value.initialize({y_.getData() + offset, size},
                                {yp_.getData() + offset, size})
                   != 0)
        {
          Log::error() << "Expected one finite initial value per variable\n";
          return -1;
        }
        y_.setDataUpdated();
        yp_.setDataUpdated();
        return 0;
      }

      /**
       * @brief Evaluate the same equations for residuals and dependency tracking.
       * @tparam model_type Device implementing the equations.
       * @tparam value_type Scalar or dependency-tracking variable.
       * @param[in] model Device to evaluate.
       * @param[in] y Internal variables.
       * @param[in] yp Time derivatives of y.
       * @param[in] w External inputs.
       * @param[out] f Internal residuals.
       * @param[out] h Current injections, empty for a device without injections.
       * @return 0 on success or the first failing kernel status.
       */
      template <typename model_type, typename value_type>
      int evaluateKernels(const model_type& model,
                          const value_type* y,
                          const value_type* yp,
                          const value_type* w,
                          value_type*       f,
                          value_type*       h) const
      {
        const int status = model.evaluateInternalResidual(y, yp, w, f);
        if (status != 0 || h_size_ == 0)
        {
          return status;
        }
        if constexpr (requires { model.evaluateCouplingResidual(y, yp, w, h); })
        {
          return model.evaluateCouplingResidual(y, yp, w, h);
        }
        Log::error() << "Missing coupling equations for external contributions\n";
        return -1;
      }

      /// Fixed-size counterpart of evaluatePartials, defined in `ComponentEnzyme.hpp`.
      template <typename model_type>
      int evaluateEnzymePartials(const model_type& model);

      /**
       * @brief Evaluate the entries dF/dy and dF/dy' of a model whose parameters size its layout.
       *
       * Dependencies scaled by zero are kept, so the entries do not depend on
       * the values. An unconnected input is a constant.
       *
       * @tparam model_type Device implementing the equations.
       * @param[in] model This component as its derived type.
       * @return 0 on success, a kernel error or a negative status for a changed pattern.
       *
       * @pre The system has bound this component and gathered its inputs.
       */
      template <typename model_type>
      int evaluatePartials(const model_type& model)
      {
        using VariableT = DependencyTracking::Variable;

        // Variable k has dependency number 2k and its derivative has 2k + 1.
        std::vector<VariableT> y(size_);
        std::vector<VariableT> yp(size_);
        std::vector<VariableT> w(w_size_);
        for (IdxT j = 0; j < size_; ++j)
        {
          y[j].setValue(y_.getData()[j]);
          y[j].setVariableNumber(2 * y_indices_.getData()[j]);
          yp[j].setValue(yp_.getData()[j]);
          yp[j].setVariableNumber(2 * y_indices_.getData()[j] + 1);
        }
        for (IdxT j = 0; j < w_size_; ++j)
        {
          const IdxT index = w_indices_.getData()[j];
          w[j].setValue(w_.getData()[j]);
          if (index != INVALID_INDEX<IdxT>)
          {
            w[j].setVariableNumber(2 * index + static_cast<IdxT>(w_tag_[j]));
          }
        }

        std::vector<VariableT> f(size_);
        std::vector<VariableT> h(h_size_);
        const int              status = evaluateKernels(
            model,
            y.data(),
            yp.data(),
            w.data(),
            f.data(),
            h.data());
        if (status != 0)
        {
          return status;
        }

        IdxT       entry  = 0;
        const auto append = [&](const VariableT& residual, IdxT row)
        {
          const auto& dependencies = residual.getDependencies();
          for (auto it = dependencies.begin(); it != dependencies.end();)
          {
            const IdxT column = it->first / 2;
            RealT      dfdy   = ZERO<RealT>;
            RealT      dfdyp  = ZERO<RealT>;
            // Value and derivative have adjacent dependency numbers.
            do
            {
              if (it->first % 2 == 0)
              {
                dfdy = it->second;
              }
              else
              {
                dfdyp = it->second;
              }
              ++it;
            } while (it != dependencies.end() && it->first / 2 == column);

            if (!setPartial(entry++, row, column, dfdy, dfdyp))
            {
              return false;
            }
          }
          return true;
        };
        for (IdxT i = 0; i < size_; ++i)
        {
          if (!append(f[i], f_indices_.getData()[i]))
          {
            return -1;
          }
        }
        for (IdxT i = 0; i < h_size_; ++i)
        {
          if (!append(h[i], h_indices_.getData()[i]))
          {
            return -1;
          }
        }
        return finishPartials(entry);
      }

      /**
       * @brief Record a structural entry, including zero partials.
       * @param[in] entry Local COO position.
       * @param[in] row System equation.
       * @param[in] column System variable.
       * @param[in] dfdy Partial with respect to the variable.
       * @param[in] dfdyp Partial with respect to its time derivative.
       * @pre Entries are supplied in the same order on every evaluation.
       * @return false if the bound pattern changed.
       */
      bool setPartial(IdxT entry, IdxT row, IdxT column, RealT dfdy, RealT dfdyp)
      {
        if (!pattern_fixed_)
        {
          coo_.rows.push_back(row);
          coo_.columns.push_back(column);
          coo_.dfdy.push_back(dfdy);
          coo_.dfdyp.push_back(dfdyp);
          return true;
        }
        if (entry >= coo_.rows.size() || coo_.rows[entry] != row
            || coo_.columns[entry] != column)
        {
          Log::error() << "Jacobian pattern changed at entry " << entry << '\n';
          return false;
        }
        coo_.dfdy[entry]  = dfdy;
        coo_.dfdyp[entry] = dfdyp;
        return true;
      }

      /**
       * @brief Freeze the pattern on first evaluation and reject missing entries.
       * @param[in] count Number of partials supplied in this evaluation.
       * @return 0 on success, negative if the entry count changed.
       */
      int finishPartials(IdxT count)
      {
        if (count != coo_.rows.size())
        {
          Log::error() << "Number of Jacobian entries changed\n";
          return -1;
        }
        coo_.values.resize(count);
        pattern_fixed_ = true;
        return 0;
      }

      /// Set the COO values to dF/dy + alpha dF/dy'.
      int constructCoo()
      {
        for (IdxT i = 0; i < coo_.values.size(); ++i)
        {
          coo_.values[i] = coo_.dfdy[i] + alpha_ * coo_.dfdyp[i];
        }
        return 0;
      }

      IdxT size_{0};
      IdxT w_size_{0};
      IdxT h_size_{0};
      IdxT input_offset_{0}; ///< First input in the system vector

      VectorT y_;
      VectorT yp_;
      VectorT w_; ///< External inputs, including bus voltages
      VectorT f_;
      VectorT h_; ///< Contributions to other models' equations
      VectorT abs_tol_;

      IdxVectorT y_indices_;
      IdxVectorT w_indices_;
      IdxVectorT f_indices_;
      IdxVectorT h_indices_;

      std::vector<bool> tag_;
      std::vector<bool> w_tag_; ///< External inputs that are the derivative of their variable
      bool              allocated_{false};

      RealT time_{0};
      RealT alpha_{0};

      RealT freq_system_base_{60.0};
      RealT va_system_base_{100.0e6};

    private:
      CooBuffer coo_;
      bool      pattern_fixed_{false};

      using NotImplementedError = GridKit::Utilities::NotImplementedError;

    public:
      [[noreturn]] IdxT sizeQuadrature() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] IdxT sizeParams() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& yB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& yB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& ypB() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& ypB() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_up() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_up() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& param_lo() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& param_lo() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int initializeAdjoint() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] int evaluateAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointResidual() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointResidual() const override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] VectorT& getAdjointIntegrand() override
      {
        throw NotImplementedError(__func__);
      }

      [[noreturn]] const VectorT& getAdjointIntegrand() const override
      {
        throw NotImplementedError(__func__);
      }
    };
  } // namespace EMT
} // namespace GridKit
