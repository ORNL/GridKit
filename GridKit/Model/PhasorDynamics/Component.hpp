#pragma once

#include <concepts>
#include <cstddef>
#include <limits>
#include <type_traits>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Model/PhasorDynamics/ModelData.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    template <class scalar_type, typename index_type>
    class Component;

    /**
     * @brief Layout of a component model: enumerations of its variables,
     * parameters and derived constants, and `final`, so Enzyme calls the
     * kernels directly
     */
    template <typename ModelT, typename ScalarT, typename IdxT>
    concept ComponentKernels =
        std::derived_from<ModelT, Component<ScalarT, IdxT>>
        && std::is_final_v<ModelT>
        && ModelData<typename ModelT::ModelDataT>
        && Utilities::SizedEnum<typename ModelT::InternalVariablesT>
        && Utilities::SizedEnum<typename ModelT::DerivedParametersT>;

    /**
     * @brief Component model implementation base class.
     *
     * The kernels read their arguments only: the internal variables `y` and
     * their derivatives `yp`, the bus voltages `wb`, the signals `ws`, and the
     * parameters `p`, which the derived constants follow. So all derivatives
     * come from the kernels.
     */
    template <class scalar_type, typename index_type>
    class Component : public Model::Evaluator<scalar_type, index_type>
    {
    public:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using CsrMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using CooMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CooMatrixT;
      using VectorT    = typename Model::Evaluator<ScalarT, IdxT>::VectorT;

      // Whether the kernels are nonlinear in x = (y, yp, wb, ws), and in the
      // parameters and derived constants. Enzyme does not compile a Hessian
      // that is identically zero.
      static constexpr bool NONLINEAR_VARIABLES  = true;
      static constexpr bool NONLINEAR_PARAMETERS = true;

      virtual ~Component()
      {
        if (J_rows_buffer_ != nullptr)
        {
          delete[] J_rows_buffer_;
          delete[] J_cols_buffer_;
          delete[] J_vals_buffer_;
          J_rows_buffer_ = nullptr;
          J_cols_buffer_ = nullptr;
          J_vals_buffer_ = nullptr;
        }

        if (coo_jac_ != nullptr)
        {
          delete coo_jac_;
          coo_jac_ = nullptr;
        }

        if (csr_jac_ != nullptr)
        {
          delete csr_jac_;
          csr_jac_ = nullptr;
        }

        if (map_to_csr_ != nullptr)
        {
          delete[] map_to_csr_;
          map_to_csr_ = nullptr;
        }
      }

      /// Report configuration problems.
      virtual Model::ConfigurationChecks verify() const = 0;

      /**
       * @brief Set the system variable indices of the connected signal inputs.
       *
       * Called by SystemModel::allocate() after verify(), once all variable
       * indices are assigned. Unconnected inputs keep INVALID_INDEX.
       */
      virtual int setSignalIndices()
      {
        return 0;
      }

      IdxT size() override final
      {
        return size_;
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

      /**
       * @brief Bind this component's state and residual vectors to the slice
       * [offset, offset + size()) of the system vectors.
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
       * @param[in] y       - System state vector
       * @param[in] yp      - System state derivative vector
       * @param[in] f       - System residual vector
       * @param[in] abs_tol - System absolute tolerance vector
       * @param[in] offset  - Position of this component's slice in the system vectors
       *
       * @pre System vectors hold current HOST data of at least offset + size()
       * elements. This component's vectors are unallocated or already bound.
       * @post allocated_ is true and y_, yp_, f_, abs_tol_ alias system storage.
       *
       * @return 0 if successful, non-zero otherwise.
       */
      int bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, IdxT offset)
      {
        if (y.getSize() < offset + size_
            || yp.getSize() < offset + size_
            || f.getSize() < offset + size_
            || abs_tol.getSize() < offset + size_)
        {
          Log::error() << "Component::bind - system vectors are smaller than "
                       << "offset + size = " << offset + size_ << "\n";
          return 1;
        }

        auto* y_data       = y.getData(memory::HOST);
        auto* yp_data      = yp.getData(memory::HOST);
        auto* f_data       = f.getData(memory::HOST);
        auto* abs_tol_data = abs_tol.getData(memory::HOST);

        if (y_data == nullptr || yp_data == nullptr
            || f_data == nullptr || abs_tol_data == nullptr)
        {
          Log::error() << "Component::bind - system vector data is null or stale\n";
          return 1;
        }

        const int y_status       = y_.setData(y_data + offset, size_, memory::HOST);
        const int yp_status      = yp_.setData(yp_data + offset, size_, memory::HOST);
        const int f_status       = f_.setData(f_data + offset, size_, memory::HOST);
        const int abs_tol_status = abs_tol_.setData(abs_tol_data + offset, size_, memory::HOST);

        if (y_status != 0 || yp_status != 0 || f_status != 0 || abs_tol_status != 0)
        {
          Log::error() << "Component::bind - failed to bind vectors to system storage\n";
          return 1;
        }

        allocated_ = true;
        return 0;
      }

      //
      // Kernels
      //

      /**
       * @brief Compute the derived constants
       *
       * @param[in,out] p - Parameters, which the derived constants follow
       */
      virtual void setDerivedParameters([[maybe_unused]] ScalarT* p) const
      {
      }

      /**
       * @brief Residual `f` of the internal variables
       */
      virtual int evaluateInternalResidual([[maybe_unused]] const ScalarT* y,
                                           [[maybe_unused]] const ScalarT* yp,
                                           [[maybe_unused]] const ScalarT* wb,
                                           [[maybe_unused]] const ScalarT* ws,
                                           [[maybe_unused]] const ScalarT* p,
                                           [[maybe_unused]] ScalarT*       f) const
      {
        return 0;
      }

      /**
       * @brief Contributions `h` to the residuals of the buses, in port order
       */
      virtual int evaluateBusResidual([[maybe_unused]] const ScalarT* y,
                                      [[maybe_unused]] const ScalarT* yp,
                                      [[maybe_unused]] const ScalarT* wb,
                                      [[maybe_unused]] const ScalarT* p,
                                      [[maybe_unused]] ScalarT*       h) const
      {
        return 0;
      }

      /**
       * @brief Contribution `g` to the integrand of the objective
       */
      virtual int evaluateInternalIntegrand([[maybe_unused]] const ScalarT* y,
                                            [[maybe_unused]] const ScalarT* yp,
                                            [[maybe_unused]] const ScalarT* wb,
                                            [[maybe_unused]] const ScalarT* ws,
                                            [[maybe_unused]] const ScalarT* p,
                                            [[maybe_unused]] ScalarT*       g) const
      {
        return 0;
      }

      //
      // Parameters
      //

      /// Number of parameters, without the derived constants
      IdxT sizeParams() override final
      {
        return size_params_;
      }

      /**
       * @brief Update the derived constants after a change of `param()`
       *
       * @pre No parameter changes to or from a value that disables a block of
       * its model. Such a change requires initialize().
       */
      virtual void applyParameters()
      {
        setDerivedParameters(p_.getData());
      }

      void setParameterOffset(IdxT param_offset)
      {
        param_offset_ = param_offset;
      }

      /// Position of this component's first parameter in the system `param()`
      IdxT getParameterOffset() const
      {
        return param_offset_;
      }

      //
      // Derivatives
      //

      /// Entries of a sparse matrix, where repeated entries add
      struct CooEntries
      {
        void add(IdxT row, IdxT col, RealT value)
        {
          rows.push_back(row);
          cols.push_back(col);
          values.push_back(value);
        }

        void add(const CooEntries& other)
        {
          rows.insert(rows.end(), other.rows.begin(), other.rows.end());
          cols.insert(cols.end(), other.cols.begin(), other.cols.end());
          values.insert(values.end(), other.values.begin(), other.values.end());
        }

        void clear()
        {
          rows.clear();
          cols.clear();
          values.clear();
        }

        std::vector<IdxT>  rows;
        std::vector<IdxT>  cols;
        std::vector<RealT> values;
      };

      /**
       * @brief Set the position of this component in the system Hessian, whose
       * rows are y, yp, and the parameters with sensitivities
       *
       * @param[in] yp_offset - Row of the first derivative
       * @param[in] param_indices - Row of each parameter, INVALID_INDEX without sensitivities
       */
      void setHessianIndices(IdxT yp_offset, const std::vector<IdxT>& param_indices)
      {
        yp_offset_     = yp_offset;
        param_indices_ = param_indices;
      }

      /// Evaluate dF/dy + alpha dF/dyp into the COO Jacobian
      virtual int evaluateJacobian() override = 0;

      /**
       * @brief Evaluate dF/dp into `parameterJacobian()`
       *
       * @pre evaluateResidual() was called at the current variables.
       */
      virtual int evaluateParameterJacobian() = 0;

      /**
       * @brief Evaluate the Hessian of yB^T F - g into `hessian()`
       *
       * @pre evaluateResidual() was called at the current variables.
       */
      virtual int evaluateHessian() = 0;

      /**
       * @brief Evaluate dg/dy and dg/dp into `integrandJacobian()` and
       * `integrandParameterJacobian()`
       *
       * @pre evaluateResidual() was called at the current variables.
       */
      virtual int evaluateIntegrandJacobian()
      {
        return 0;
      }

      const CooEntries& parameterJacobian() const
      {
        return dfdp_;
      }

      const CooEntries& hessian() const
      {
        return hessian_;
      }

      const CooEntries& integrandJacobian() const
      {
        return dgdy_;
      }

      const CooEntries& integrandParameterJacobian() const
      {
        return dgdp_;
      }

      /// Number of contributions to the integrand of the objective
      IdxT sizeQuadrature() override
      {
        return g_.getSize();
      }

      /// Evaluate the integrand at the bus voltages and signals of the last residual
      int evaluateIntegrand() override
      {
        g_.setToZero();
        evaluateInternalIntegrand(y_.getData(), yp_.getData(), wb_.getData(), ws_.getData(), p_.getData(), g_.getData());
        g_.setDataUpdated();
        return 0;
      }

      /// Bind the adjoint variables to the system vector
      virtual void bindAdjoint(VectorT& yB, IdxT offset)
      {
        yB_.setData(yB.getData() + offset, size_, memory::HOST);
      }

      VectorT& yB() override
      {
        return yB_;
      }

      const VectorT& yB() const override
      {
        return yB_;
      }

      VectorT& ypB() override
      {
        return ypB_;
      }

      const VectorT& ypB() const override
      {
        return ypB_;
      }

      VectorT& param() override
      {
        return p_;
      }

      const VectorT& param() const override
      {
        return p_;
      }

      VectorT& getIntegrand() override
      {
        return g_;
      }

      const VectorT& getIntegrand() const override
      {
        return g_;
      }

      VectorT& getAdjointResidual() override
      {
        return fB_;
      }

      const VectorT& getAdjointResidual() const override
      {
        return fB_;
      }

      VectorT& getAdjointIntegrand() override
      {
        return gB_;
      }

      const VectorT& getAdjointIntegrand() const override
      {
        return gB_;
      }

      int setVariableIndex(IdxT local_index, IdxT global_index)
      {
        variable_indices_[static_cast<size_t>(local_index)] = global_index;
        return 0;
      }

      IdxT& getVariableIndex(IdxT local_index)
      {
        return variable_indices_[static_cast<size_t>(local_index)];
      }

      const std::vector<IdxT>& getVariableIndices() const
      {
        return variable_indices_;
      }

      int setResidualIndex(IdxT local_index, IdxT global_index)
      {
        residual_indices_[static_cast<size_t>(local_index)] = global_index;
        return 0;
      }

      IdxT& getResidualIndex(IdxT local_index)
      {
        return residual_indices_[static_cast<size_t>(local_index)];
      }

      const std::vector<IdxT>& getResidualIndices() const
      {
        return residual_indices_;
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
       * @brief Set system frequency and power bases, and the derived constants.
       *
       * @param[in] freq_system_base - System frequency base in Hz.
       * @param[in] va_system_base - System power base in VA.
       */
      void setSystemBase(RealT freq_system_base, RealT va_system_base)
      {
        freq_system_base_ = freq_system_base;
        va_system_base_   = va_system_base;
        setDerivedParameters(p_.getData());
      }

      virtual int setGridKitComponentID(IdxT) = 0;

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
      /// A system, or a component without variables or kernels
      Component() = default;

      /// Storage of `ModelT`, whose parameters are NaN until they are set
      template <ComponentKernels<scalar_type, index_type> ModelT>
      explicit Component(std::type_identity<ModelT>)
        : size_(static_cast<IdxT>(Utilities::enum_size<typename ModelT::InternalVariablesT>())),
          size_params_(static_cast<IdxT>(Utilities::enum_size<typename ModelT::ModelDataT::Parameters>()))
      {
        p_.resize(size_params_ + static_cast<IdxT>(Utilities::enum_size<typename ModelT::DerivedParametersT>()));
        p_.setToConst(static_cast<ScalarT>(std::numeric_limits<RealT>::quiet_NaN()));

        const auto num_bus     = 2 * Utilities::enum_size<typename ModelT::ModelDataT::Buses>();
        const auto num_signals = Utilities::enum_size<typename ModelT::ModelDataT::SignalInputs>();
        wb_.resize(static_cast<IdxT>(num_bus));
        h_.resize(static_cast<IdxT>(num_bus));
        ws_.resize(static_cast<IdxT>(num_signals));
        ws_indices_.assign(num_signals, INVALID_INDEX<IdxT>);
      }

      // Enzyme derivatives of the derived model

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateJacobian(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateParameterJacobian(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateHessian(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      int evaluateIntegrandJacobian(const ModelT& model);

      template <ComponentKernels<scalar_type, index_type> ModelT>
      void gatherIndices(const ModelT& model, IdxT* variables, IdxT* residuals) const;

      template <ComponentKernels<scalar_type, index_type> ModelT>
      void gather(ScalarT* z) const;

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

      /// Convert a value on the system base to the base `mva`
      template <typename ValueT, typename BaseT>
      [[gnu::always_inline]] inline auto toComponentBase(const ValueT value, const BaseT mva) const
      {
        return value * (va_system_base_ / (mva * VA_PER_MVA));
      }

      /// Convert a value on the base `mva` to the system base
      template <typename ValueT, typename BaseT>
      [[gnu::always_inline]] inline auto toSystemBase(const ValueT value, const BaseT mva) const
      {
        return value * ((mva * VA_PER_MVA) / va_system_base_);
      }

      /**
       * @brief Allocate this component's state and residual vectors.
       */
      void allocateVectors(IdxT n)
      {
        y_.resize(n);
        yp_.resize(n);
        f_.resize(n);
        abs_tol_.resize(n);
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

      IdxT              size_{0};
      IdxT              size_params_{0};
      IdxT              nnz_{0};
      /// Global (system-level) variable indices
      std::vector<IdxT> variable_indices_;
      /// Global (system-level) residual indices
      std::vector<IdxT> residual_indices_;

      VectorT           y_;
      VectorT           yp_;
      std::vector<bool> tag_;
      VectorT           abs_tol_;
      VectorT           f_;
      bool              allocated_{false};

      VectorT g_;

      IdxT*       J_rows_buffer_{nullptr};
      IdxT*       J_cols_buffer_{nullptr};
      RealT*      J_vals_buffer_{nullptr};
      IdxT*       map_to_csr_{nullptr};
      CsrMatrixT* csr_jac_{nullptr};
      CooMatrixT* coo_jac_{nullptr};

      //
      // Adjoint sensitivity members
      //

      VectorT yB_;
      VectorT ypB_;
      VectorT fB_;
      VectorT gB_;

      IdxT              param_offset_{0};
      IdxT              yp_offset_{0};
      std::vector<IdxT> param_indices_;
      CooEntries        dfdp_;
      CooEntries        hessian_;
      CooEntries        dgdy_;
      CooEntries        dgdp_;

      std::vector<ScalarT> param_up_{};
      std::vector<ScalarT> param_lo_{};

      IdxT gridkit_component_id_{0};

      /// Bus interface values seen by the internal residual
      VectorT           wb_;
      /// External residual equations vector
      VectorT           h_;
      /// External signal values seen by the internal residual
      VectorT           ws_;
      /// Global indices of attached external signals
      std::vector<IdxT> ws_indices_;
      /// Parameters, then the derived constants
      VectorT           p_;

      RealT time_{0};
      RealT alpha_{0};

      RealT freq_system_base_{60.0};
      RealT va_system_base_{100.0e6};

      static constexpr RealT VA_PER_MVA = 1.0e6;

      using NotImplementedError = GridKit::Utilities::NotImplementedError;

    public:
      // TODO: evaluate how this complies with xSDK guidelines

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
    };

  } // namespace PhasorDynamics
} // namespace GridKit
