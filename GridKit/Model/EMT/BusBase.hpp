/**
 * @file BusBase.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Base class for EMT buses.
 */

#pragma once

#include <algorithm>
#include <numeric>
#include <vector>

#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/EMT/InitialValue.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Log = ::GridKit::Utilities::Logger;

    /**
     * @brief A polyphase bus owns voltage variables and current balances.
     * @tparam scalar_type Scalar used to evaluate the bus.
     * @tparam index_type Index into the system vectors.
     */
    template <typename scalar_type, typename index_type>
    class BusBase : public Model::Evaluator<scalar_type, index_type>
    {
    protected:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using EvaluatorT = Model::Evaluator<ScalarT, IdxT>;
      using RealT      = typename EvaluatorT::RealT;
      using VectorT    = typename EvaluatorT::VectorT;
      using IdxVectorT = LinearAlgebra::Vector<IdxT, IdxT>;

    public:
      virtual IdxT                       busID() const          = 0;
      virtual RealT                      baseVoltage() const    = 0;
      virtual const InitialValue<RealT>& initialVoltage() const = 0;

      IdxT numPhases() const
      {
        return size_;
      }

      /// Allocate unbound storage. Bound models use their parent's vectors.
      int allocate() override
      {
        if (!allocated_ || y_.getSize() != size_)
        {
          y_.resize(size_);
          yp_.resize(size_);
          f_.resize(size_);
          abs_tol_.resize(size_);
          y_indices_.resize(size_);
          f_indices_.resize(size_);

          y_.setToZero();
          yp_.setToZero();
          std::iota(y_indices_.getData(), y_indices_.getData() + size_, offset_);
          std::iota(f_indices_.getData(), f_indices_.getData() + size_, offset_);
          y_indices_.setDataUpdated();
          f_indices_.setDataUpdated();
          allocated_ = true;
        }
        tag_.assign(size_, false);
        return 0;
      }

      /// Report configuration problems.
      virtual Model::ConfigurationChecks verify() const = 0;

      /// Private buses need only their starting index during network assembly.
      void setIndexOffset(IdxT offset)
      {
        offset_ = offset;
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

      IdxT getVariableIndex(IdxT local_index) const
      {
        return allocated_ ? y_indices_.getData()[local_index] : offset_ + local_index;
      }

      IdxT getResidualIndex(IdxT local_index) const
      {
        return allocated_ ? f_indices_.getData()[local_index] : offset_ + local_index;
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

      /// An ideal bus has no explicit time dependence.
      void updateTime(RealT, RealT) override
      {
      }

      /**
       * @brief Bind the phase voltages and balances to their system slices.
       * @param[in,out] y Variables.
       * @param[in,out] yp Time derivatives.
       * @param[in,out] f Equation residuals.
       * @param[in,out] abs_tol Absolute tolerances.
       * @param[in] columns Global voltage indices.
       * @param[in] rows Global balance indices.
       * @param[in] offset First phase in each vector.
       * @return 0 on success, negative if a slice cannot be bound.
       */
      int bind(VectorT&    y,
               VectorT&    yp,
               VectorT&    f,
               VectorT&    abs_tol,
               IdxVectorT& columns,
               IdxVectorT& rows,
               IdxT        offset)
      {
        const IdxT limit = std::min({y.getSize(),
                                     yp.getSize(),
                                     f.getSize(),
                                     abs_tol.getSize(),
                                     columns.getSize(),
                                     rows.getSize()});
        if (offset > limit || size_ > limit - offset
            || y_.setData(y.getData() + offset, size_) != 0
            || yp_.setData(yp.getData() + offset, size_) != 0
            || f_.setData(f.getData() + offset, size_) != 0
            || abs_tol_.setData(abs_tol.getData() + offset, size_) != 0
            || y_indices_.setData(columns.getData() + offset, size_) != 0
            || f_indices_.setData(rows.getData() + offset, size_) != 0)
        {
          Log::error() << "Failed to bind bus " << busID() << '\n';
          return -1;
        }
        allocated_ = true;
        return allocate();
      }

    protected:
      IdxT    offset_{0};
      IdxT    size_{0};
      VectorT y_;
      VectorT yp_;
      VectorT f_;
      VectorT abs_tol_;

      IdxVectorT y_indices_;
      IdxVectorT f_indices_;

      std::vector<bool> tag_;
      bool              allocated_{false};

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
