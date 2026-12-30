#pragma once

#include <algorithm>
#include <array>
#include <format>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename, typename>
    class SystemModel;

    /**
     * @brief Component model implementation base class.
     */
    template <typename scalar_type, typename index_type>
    class Component : public Model::Evaluator<scalar_type, index_type>
    {
    public:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using CsrMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using CooMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CooMatrixT;
      using VectorT    = typename Model::Evaluator<ScalarT, IdxT>::VectorT;
      using IdxVectorT = LinearAlgebra::Vector<IdxT, IdxT>;

      Component() = default;

      virtual ~Component()
      {
        resetJacobian();
      }

    private:
      friend class SystemModel<ScalarT, IdxT>;

      void resetJacobian()
      {
        delete coo_jac_;
        delete csr_jac_;
        delete[] map_to_csr_;
        delete[] J_rows_buffer_;
        delete[] J_cols_buffer_;
        delete[] J_vals_buffer_;
        coo_jac_       = nullptr;
        csr_jac_       = nullptr;
        map_to_csr_    = nullptr;
        J_rows_buffer_ = nullptr;
        J_cols_buffer_ = nullptr;
        J_vals_buffer_ = nullptr;
        nnz_           = 0;
      }

    public:
      int allocate() override
      {
        allocateVectors();
        return 0;
      }

      /// Read connected inputs into this component's slice of w.
      virtual void gather()
      {
      }

      /// Add the entries of h to their connected residuals in device order.
      virtual void scatter()
      {
      }

      /// Report configuration problems.
      virtual Model::ConfigurationChecks verify() const = 0;

      /**
       * @brief Map external inputs and coupling terms to their assembly indices.
       *
       * Called by SystemModel::allocate() after verify(). Standalone models call
       * this after assigning indices to their connections, before evaluating
       * the Jacobian. Unconnected inputs keep INVALID_INDEX.
       */
      virtual int setIndices()
      {
        return 0;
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

      IdxT nnz() override final
      {
        return nnz_;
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
       * After binding, the component reads and writes system storage directly
       * and allocate() will not allocate local vector data. Rebinding is
       * allowed and refreshes the aliases, e.g. after system storage is
       * reallocated when the topology changes.
       *
       * Only HOST data is bound because PhasorDynamics currently evaluates
       * models on the CPU. Supporting DEVICE data would also require sharing
       * the matching DEVICE pointer and keeping the HOST and DEVICE copies in
       * sync. This bind operation does neither, so DEVICE access is unsupported.
       *
       * @param[in] y        - System state vector
       * @param[in] yp       - System state derivative vector
       * @param[in] w        - System input vector
       * @param[in] f        - System residual vector
       * @param[in] h        - System coupling residual vector
       * @param[in] abs_tol  - System absolute tolerance vector
       * @param[in] offset   - First state and residual entry
       * @param[in] w_offset - First input entry
       * @param[in] h_offset - First coupling entry
       *
       * @pre Nonempty slices have current HOST data. This component's vectors
       * are unallocated or already bound.
       * @post allocated_ is true and the vectors alias system storage.
       *
       * @return 0 if successful, non-zero otherwise.
       */
      int bind(VectorT& y,
               VectorT& yp,
               VectorT& w,
               VectorT& f,
               VectorT& h,
               VectorT& abs_tol,
               IdxT     offset,
               IdxT     w_offset,
               IdxT     h_offset)
      {
        const auto capacity = std::min({y.getSize(), yp.getSize(), f.getSize(), abs_tol.getSize()});
        if (offset < 0 || size_ < 0 || offset > capacity || size_ > capacity - offset
            || w_offset < 0 || w_size_ < 0 || w_offset > w.getSize() || w_size_ > w.getSize() - w_offset
            || h_offset < 0 || h_size_ < 0 || h_offset > h.getSize() || h_size_ > h.getSize() - h_offset)
        {
          Log::error() << "Component::bind - invalid vector dimensions\n";
          return 1;
        }

        // Check all nonempty slices before rebinding any vector.
        const auto view = [](VectorT& global, IdxT start, IdxT count) -> ScalarT*
        {
          if (count == 0)
          {
            return nullptr;
          }
          auto* data = global.getData(memory::HOST);
          if (data == nullptr)
          {
            return nullptr;
          }
          return data + start;
        };

        auto* y_data       = view(y, offset, size_);
        auto* yp_data      = view(yp, offset, size_);
        auto* w_data       = view(w, w_offset, w_size_);
        auto* f_data       = view(f, offset, size_);
        auto* h_data       = view(h, h_offset, h_size_);
        auto* abs_tol_data = view(abs_tol, offset, size_);

        if ((size_ != 0 && (y_data == nullptr || yp_data == nullptr || f_data == nullptr || abs_tol_data == nullptr))
            || (w_size_ != 0 && w_data == nullptr)
            || (h_size_ != 0 && h_data == nullptr))
        {
          Log::error() << "Component::bind - system vector data is null or stale\n";
          return 1;
        }

        const int y_status       = y_.setData(y_data, size_, memory::HOST);
        const int yp_status      = yp_.setData(yp_data, size_, memory::HOST);
        const int w_status       = w_.setData(w_data, w_size_, memory::HOST);
        const int f_status       = f_.setData(f_data, size_, memory::HOST);
        const int h_status       = h_.setData(h_data, h_size_, memory::HOST);
        const int abs_tol_status = abs_tol_.setData(abs_tol_data, size_, memory::HOST);

        if (y_status != 0 || yp_status != 0 || w_status != 0
            || f_status != 0 || h_status != 0 || abs_tol_status != 0)
        {
          Log::error() << "Component::bind - failed to bind vectors to system storage\n";
          return 1;
        }

        allocated_ = true;
        return 0;
      }

      int setVariableIndex(IdxT local_index, IdxT global_index)
      {
        y_indices_.getData()[local_index] = global_index;
        return y_indices_.setDataUpdated();
      }

      IdxT& getVariableIndex(IdxT local_index)
      {
        return y_indices_.getData()[local_index];
      }

      const IdxVectorT& getVariableIndices() const
      {
        return y_indices_;
      }

      int setResidualIndex(IdxT local_index, IdxT global_index)
      {
        f_indices_.getData()[local_index] = global_index;
        return f_indices_.setDataUpdated();
      }

      IdxT& getResidualIndex(IdxT local_index)
      {
        return f_indices_.getData()[local_index];
      }

      const IdxVectorT& getResidualIndices() const
      {
        return f_indices_;
      }

      CsrMatrixT* getCsrJacobian() const override
      {
        return csr_jac_;
      }

      CooMatrixT* getCooJacobian() const
      {
        return coo_jac_;
      }

      /// @todo Remove this method. It should be part of DynamicSolver class.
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
      void setSystemBase(RealT freq_system_base, RealT va_system_base)
      {
        freq_system_base_ = freq_system_base;
        va_system_base_   = va_system_base;
      }

      virtual int setGridKitComponentID(IdxT id)
      {
        gridkit_component_id_ = id;
        return 0;
      }

      int setAbsoluteTolerance(RealT rel_tol) override
      {
        return size_ == 0 ? 0 : abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
      }

      IdxT getGridKitComponentID() const
      {
        return gridkit_component_id_;
      }

      /**
       * @brief CSR construction dispatch depending on ScalarT
       *
       * @note Currently only used for testing, particularly for comparing
       *       Enzyme and DependencyTracking Jacobians.
       */
      int constructCsr()
      {
        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          return constructCsrFromDependencies();
        }
        else
        {
          return constructCsrFromCoo();
        }
      }

    protected:
      /// Signal inputs occupy the first w entries, in SignalInputs order.
      template <typename Ports>
      static void verifySignalInputs(const Ports& ports, Model::ConfigurationChecks& checks)
      {
        for (auto input : Utilities::enum_values<typename Ports::SignalInletEnumT>())
        {
          const auto& port = ports.in[input];
          if (port.connected() && !port.linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", Utilities::enum_name(input)));
          }
        }
      }

      template <typename Ports>
      void setInputIndices(const Ports& ports)
      {
        auto* indices = w_indices_.getData();
        for (auto input : Utilities::enum_values<typename Ports::SignalInletEnumT>())
        {
          const auto& port                    = ports.in[input];
          indices[static_cast<size_t>(input)] = port.connected() ? port.signalVariableIndex() : INVALID_INDEX<IdxT>;
        }
      }

      /**
       * @brief Map a pair of current terms to the balance of a bus
       *
       * A published current keeps its own index. It enters the bus balance
       * with unit weight.
       *
       * @param[in] bus - Connected bus port
       * @param[in] term - Position of the real current in `h_`
       * @param[in] publish_ir - Whether the real current is published
       * @param[in] publish_ii - Whether the imaginary current is published
       */
      template <typename BusPortT>
      void setPublishedCurrentIndices(const BusPortT& bus, size_t term, bool publish_ir, bool publish_ii)
      {
        auto*      indices = h_indices_.getData() + term;
        const auto rows    = bus->getCurrentIndices();
        bus.setCurrentIndices(indices, h_.getData() + term, publish_ir, publish_ii);
        for (size_t i = 0; i < rows.size(); ++i)
        {
          if (rows[i] != INVALID_INDEX<IdxT> && rows[i] != indices[i])
          {
            published_currents_.push_back({rows[i], indices[i]});
          }
        }
      }

      /// Leave the device's own initial value in unconnected slots.
      template <typename Ports>
      void gatherInputs(const Ports& ports)
      {
        gatherInputs(ports, w_.getData());
      }

      /// A monitor can sample live signals without overwriting the gathered inputs.
      template <typename Ports>
      static void gatherInputs(const Ports& ports, ScalarT* w)
      {
        for (auto input : Utilities::enum_values<typename Ports::SignalInletEnumT>())
        {
          if (const auto& port = ports.in[input]; port.connected())
          {
            w[static_cast<size_t>(input)] = port.readSignal();
          }
        }
      }

      /// An open device has zero current and no dynamic states. Keep its
      /// allocated rows so that wiring and system offsets do not change.
      int initializeOutOfService()
      {
        y_.setToZero();
        yp_.setToZero();
        w_.setToZero();
        h_.setToZero();
        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          return initializeDependencyTrackingVariableNumbers();
        }
        return 0;
      }

      /// Rows and coupling terms of an open device. The model equations are not evaluated.
      int evaluateOutOfService()
      {
        const auto* y = y_.getData();
        auto*       f = f_.getData();
        for (IdxT i = 0; i < size_; ++i)
        {
          f[i] = -y[i];
        }
        f_.setDataUpdated();
        h_.setToZero();
        return 0;
      }

      /**
       * @brief Evaluate the equations of a model
       *
       * The system gathers inputs before evaluating the component equations.
       * Static models omit `yp` from the internal equations. Models whose
       * coupling terms read only internal variables omit `yp` and `w` from them.
       */
      template <typename ModelT>
      int evaluateResiduals(ModelT& model)
      {
        if (!in_service_)
        {
          return evaluateOutOfService();
        }

        const auto* y      = y_.getData();
        const auto* yp     = yp_.getData();
        const auto* w      = w_.getData();
        auto*       f      = f_.getData();
        auto*       h      = h_.getData();
        int         status = 0;

        if constexpr (requires { model.evaluateInternalResidual(y, yp, w, f); })
        {
          status = model.evaluateInternalResidual(y, yp, w, f);
        }
        else
        {
          status = model.evaluateInternalResidual(y, w, f);
        }
        if (status != 0)
        {
          return status;
        }
        f_.setDataUpdated();

        if constexpr (requires { model.evaluateCouplingResidual(y, yp, w, h); })
        {
          status = model.evaluateCouplingResidual(y, yp, w, h);
          h_.setDataUpdated();
        }
        else if constexpr (requires { model.evaluateCouplingResidual(y, h); })
        {
          status = model.evaluateCouplingResidual(y, h);
          h_.setDataUpdated();
        }
        return status;
      }

      template <typename ModelT>
      int evaluateSparseJacobian(ModelT& model);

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

      void setComponentBase(RealT va_component_base)
      {
        va_component_base_ = va_component_base;
      }

      template <typename value_type>
      value_type toComponentBase(value_type value) const
      {
        return value * (va_system_base_ / va_component_base_);
      }

      template <typename value_type>
      value_type toSystemBase(value_type value) const
      {
        return value * (va_component_base_ / va_system_base_);
      }

      /// Bound components share their parent's vectors and index maps.
      void allocateVectors()
      {
        if (!allocated_ || y_.getSize() != size_
            || w_.getSize() != w_size_ || h_.getSize() != h_size_)
        {
          if (y_.resize(size_) != 0
              || yp_.resize(size_) != 0
              || w_.resize(w_size_) != 0
              || f_.resize(size_) != 0
              || h_.resize(h_size_) != 0
              || abs_tol_.resize(size_) != 0)
          {
            throw std::runtime_error("Failed to allocate component vectors");
          }
        }

        published_currents_.clear();

        if (parent_ == nullptr)
        {
          if (y_indices_.resize(size_) != 0
              || w_indices_.resize(w_size_) != 0
              || f_indices_.resize(size_) != 0
              || h_indices_.resize(h_size_) != 0)
          {
            throw std::runtime_error("Failed to allocate component index vectors");
          }

          if (size_ != 0)
          {
            auto* y_indices = y_indices_.getData();
            auto* f_indices = f_indices_.getData();
            std::iota(y_indices, y_indices + size_, IdxT{0});
            std::iota(f_indices, f_indices + size_, IdxT{0});
          }

          w_indices_.setToConst(INVALID_INDEX<IdxT>);
          h_indices_.setToConst(INVALID_INDEX<IdxT>);
          y_indices_.setDataUpdated();
          f_indices_.setDataUpdated();
        }

        tag_.resize(static_cast<size_t>(size_));
        allocated_ = true;
      }

      /**
       * @brief COO construction from component-level raw buffers.
       *
       * @note The components retain ownership of the data in the raw buffers.
       */
      int constructCoo()
      {
        if (coo_jac_ == nullptr)
        {
          IdxT num_rows = 0;
          IdxT num_cols = 0;
          for (IdxT i = 0; i < nnz_; ++i)
          {
            if (J_rows_buffer_[i] + 1 > num_rows)
            {
              num_rows = J_rows_buffer_[i] + 1;
            }
            if (J_cols_buffer_[i] + 1 > num_cols)
            {
              num_cols = J_cols_buffer_[i] + 1;
            }
          }
          coo_jac_ = new CooMatrixT(num_rows, num_cols, nnz_);
          coo_jac_->setDataPointers(J_rows_buffer_, J_cols_buffer_, J_vals_buffer_, memory::HOST);
        }

        return 0;
      }

      /**
       * @brief CSR construction from COO.
       *
       * @note Currently only used for testing, particularly for comparing
       *       Enzyme and DependencyTracking Jacobians.
       *
       * @todo The matrix is only computed on the first call, and the data is stale on subsequent calls.
       * @todo Unify with system-level construction that retains map_to_csr_.
       */
      int constructCsrFromCoo()
      {
        if (coo_jac_ == nullptr)
        {
          constructCoo();
        }

        if (csr_jac_ == nullptr)
        {
          IdxT* row_ptrs = coo_jac_->getCsrRowData();

          nnz_ = coo_jac_->getNnz();

          IdxT*  cols = new IdxT[static_cast<size_t>(nnz_)];
          RealT* vals = new RealT[static_cast<size_t>(nnz_)];

          std::copy(coo_jac_->getColData(), coo_jac_->getColData() + nnz_, cols);
          std::copy(coo_jac_->getValues(), coo_jac_->getValues() + nnz_, vals);

          csr_jac_ = new CsrMatrixT(coo_jac_->getNumRows(), coo_jac_->getNumColumns(), nnz_, &row_ptrs, &cols, &vals);
        }

        return 0;
      }

      /**
       * @brief CSR construction from Dependency maps.
       *
       * This merges the y and yp dependencies back to the same location in the Jacobian.
       * See \ref initializeDependencyTrackingVariableNumbers() for the initial even/odd split.
       * The DependencyMap manipulations are expected to be a bottleneck, so this is not intended
       * for simulations.
       *
       * @note Currently only used for testing, particularly for comparing
       *       Enzyme and DependencyTracking Jacobians. Will be used to benchmark the
       *       performance of the two methods in the near future.
       *
       * @note For dependency maps, there is no functional difference in Jacobian construction
       *       between components and systems. However, the resulting component-level CSR will
       *       be invalid if tracked indices are greater than the local `size_`, and should not
       *       be used for simulation. Systems do not rely on the component-level results.
       */
      int constructCsrFromDependencies()
        requires std::is_same_v<ScalarT, DependencyTracking::Variable>
      {
        using DependencyMap = typename ScalarT::DependencyMap;

        const auto* f = f_.getData();

        if (csr_jac_ == nullptr)
        {
          IdxT* row_ptrs = new IdxT[static_cast<size_t>(size_) + 1];
          row_ptrs[0]    = 0;

          // Count the number of non-zeros
          IdxT nnz = 0;
          for (IdxT row = 0; row < size_; ++row)
          {
            DependencyMap row_map;

            // Merge-count y and yp dependencies
            for (const auto& dep : f[row].getDependencies())
            {
              const auto col = dep.first;

              // Divide the stored index by 2
              const size_t jac_col = static_cast<size_t>(col / 2);

              // For counting purposes, there is no need to distinguish odd and even indices.
              // Attempt to insert the column into the row and increment nnz for new entries.
              if (row_map.insert({jac_col, RealT{}}).second)
              {
                ++nnz;
              }
            }

            row_ptrs[static_cast<size_t>(row) + 1] = nnz;
          }

          // Allocate column and value pointers
          IdxT*  cols = new IdxT[static_cast<size_t>(nnz)];
          RealT* vals = new RealT[static_cast<size_t>(nnz)];

          // Store column and values
          IdxT i = 0;
          for (IdxT row = 0; row < size_; ++row)
          {
            DependencyMap row_map;

            for (const auto& dep : f[row].getDependencies())
            {
              const auto col = dep.first;

              // Divide the stored index by 2
              const size_t jac_col = static_cast<size_t>(col / 2);

              // Even indices for y and odd indices for yp
              if (col % 2 == 0)
              {
                row_map[jac_col] += static_cast<RealT>(dep.second);
              }
              else
              {
                row_map[jac_col] += alpha_ * static_cast<RealT>(dep.second);
              }
            }

            for (const auto& entry : row_map)
            {
              cols[i] = static_cast<IdxT>(entry.first);
              vals[i] = static_cast<RealT>(entry.second);
              ++i;
            }
          }

          nnz_     = nnz;
          csr_jac_ = new CsrMatrixT(size_, size_, nnz_, &row_ptrs, &cols, &vals);
        }
        else
        {
          // Assuming the sparsity pattern is unchanged, only update the values.
          RealT* vals = csr_jac_->getValues();

          IdxT i = 0;
          for (IdxT row = 0; row < size_; ++row)
          {
            DependencyMap row_map;

            for (const auto& dep : f[row].getDependencies())
            {
              const auto col = dep.first;

              // Divide the stored index by 2
              const size_t jac_col = static_cast<size_t>(col / 2);

              // Even indices for y and odd indices for yp
              if (col % 2 == 0)
              {
                row_map[jac_col] += static_cast<RealT>(dep.second);
              }
              else
              {
                row_map[jac_col] += alpha_ * static_cast<RealT>(dep.second);
              }
            }

            // Only update the values
            for (const auto& entry : row_map)
            {
              vals[i] = static_cast<RealT>(entry.second);
              ++i;
            }
          }
        }

        return 0;
      }

      /**
       * @brief Initialize DependencyTracking variable numbers.
       *
       * @note Assigns even indices to y and odd indices to yp.
       *       Should be called in initialize(), after variables have been set (and updated as needed).
       */
      int initializeDependencyTrackingVariableNumbers()
        requires std::is_same_v<ScalarT, DependencyTracking::Variable>
      {
        auto* y  = y_.getData();
        auto* yp = yp_.getData();

        for (IdxT j = 0; j < size_; ++j)
        {
          const IdxT var_idx = this->getVariableIndex(j);
          if (var_idx != INVALID_INDEX<IdxT>)
          {
            // Even indices for y and odd indices for yp
            y[j].setVariableNumber(static_cast<size_t>(2 * var_idx));
            yp[j].setVariableNumber(static_cast<size_t>(2 * var_idx + 1));
          }
        }

        y_.setDataUpdated();
        yp_.setDataUpdated();

        return 0;
      }

      IdxT size_{0};
      IdxT w_size_{0};
      IdxT h_size_{0};
      IdxT nnz_{0};

      bool in_service_{true}; ///< Initial service status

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

      /// Balance row and signal column of each published current.
      std::vector<std::array<IdxT, 2>> published_currents_;

      std::vector<bool> tag_;
      bool              allocated_{false};

      std::vector<ScalarT> g_;

      IdxT*       J_rows_buffer_{nullptr};
      IdxT*       J_cols_buffer_{nullptr};
      RealT*      J_vals_buffer_{nullptr};
      IdxT*       map_to_csr_{nullptr};
      CsrMatrixT* csr_jac_{nullptr};
      CooMatrixT* coo_jac_{nullptr};

      //
      // Adjoint sensitivity members
      //

      std::vector<ScalarT> yB_{};
      std::vector<ScalarT> ypB_{};
      std::vector<ScalarT> fB_{};
      std::vector<ScalarT> gB_{};

      std::vector<ScalarT> param_{};
      std::vector<ScalarT> param_up_{};
      std::vector<ScalarT> param_lo_{};

      IdxT                              gridkit_component_id_{0};
      const SystemModel<ScalarT, IdxT>* parent_{nullptr};

      RealT time_{0};
      RealT alpha_{0};

      RealT freq_system_base_{60.0};
      RealT va_system_base_{100.0e6};
      RealT va_component_base_{0};

      using NotImplementedError = GridKit::Utilities::NotImplementedError;

    public:
      // TODO: evaluate how this complies with xSDK guidelines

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

  } // namespace PhasorDynamics
} // namespace GridKit
