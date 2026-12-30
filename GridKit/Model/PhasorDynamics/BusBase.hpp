#pragma once

#include <algorithm>
#include <array>
#include <memory>
#include <numeric>
#include <set>
#include <stdexcept>
#include <utility>
#include <vector>

#include <GridKit/AutomaticDifferentiation/DependencyTracking/Variable.hpp>
#include <GridKit/CommonMath.hpp>
#include <GridKit/Constants.hpp>
#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/Evaluator.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/BusData.hpp>
#include <GridKit/Model/VariableMonitor.hpp>
#include <GridKit/Utilities/Errors.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    using Log = ::GridKit::Utilities::Logger;

    template <typename, typename>
    class SystemModel;

    template <typename, typename>
    class BusPort;

    /*!
     * @brief BusBase model implementation base class.
     *
     */
    template <typename scalar_type, typename index_type>
    class BusBase : public Model::Evaluator<scalar_type, index_type>
    {
    public:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename Model::Evaluator<ScalarT, IdxT>::RealT;
      using CsrMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CsrMatrixT;
      using CooMatrixT = typename Model::Evaluator<ScalarT, IdxT>::CooMatrixT;
      using VectorT    = typename Model::Evaluator<ScalarT, IdxT>::VectorT;
      using IdxVectorT = LinearAlgebra::Vector<IdxT, IdxT>;
      using BusTypeT   = typename BusData<RealT, IdxT>::BusType;
      using MonitorT   = Model::VariableMonitor<BusBase, BusData>;

      BusBase() = default;

      virtual ~BusBase();

      /// Report every configuration problem; passed() when the bus can initialize.
      virtual Model::ConfigurationChecks verify() const
      {
        return {};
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
       * @brief Bind this bus's state and residual vectors to the slice
       * [offset, offset + size()) of the system vectors.
       *
       * After binding, the bus reads and writes system storage directly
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
       * @param[in] offset  - Position of this bus's slice in the system vectors
       *
       * @pre System vectors hold current HOST data of at least offset + size()
       * elements. This bus's vectors are unallocated or already bound.
       * @post allocated_ is true and y_, yp_, f_, abs_tol_ alias system storage.
       *
       * @return 0 if successful, non-zero otherwise.
       */
      int bind(VectorT& y, VectorT& yp, VectorT& f, VectorT& abs_tol, IdxT offset)
      {
        const auto capacity = std::min({y.getSize(), yp.getSize(), f.getSize(), abs_tol.getSize()});
        if (offset < 0 || size_ < 0 || offset > capacity || size_ > capacity - offset)
        {
          Log::error() << "BusBase::bind - invalid system vector slice at offset "
                       << offset << " with size " << size_ << "\n";
          return 1;
        }

        auto* y_data       = y.getData(memory::HOST);
        auto* yp_data      = yp.getData(memory::HOST);
        auto* f_data       = f.getData(memory::HOST);
        auto* abs_tol_data = abs_tol.getData(memory::HOST);

        if (size_ != 0 && (y_data == nullptr || yp_data == nullptr || f_data == nullptr || abs_tol_data == nullptr))
        {
          Log::error() << "BusBase::bind - system vector data is null or stale\n";
          return 1;
        }

        const int y_status       = y_.setData(size_ ? y_data + offset : nullptr, size_, memory::HOST);
        const int yp_status      = yp_.setData(size_ ? yp_data + offset : nullptr, size_, memory::HOST);
        const int f_status       = f_.setData(size_ ? f_data + offset : nullptr, size_, memory::HOST);
        const int abs_tol_status = abs_tol_.setData(size_ ? abs_tol_data + offset : nullptr, size_, memory::HOST);

        if (y_status != 0 || yp_status != 0 || f_status != 0 || abs_tol_status != 0)
        {
          Log::error() << "BusBase::bind - failed to bind vectors to system storage\n";
          return 1;
        }

        // Rebinding may change the global row and column indices.
        delete coo_jac_;
        coo_jac_ = nullptr;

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

      /// Pure virtual function, returns bus type (DEFAULT or SLACK).
      virtual BusTypeT BusType() const
      {
        return BusTypeT::DEFAULT;
      }

      CsrMatrixT* getCsrJacobian() const override
      {
        return csr_jac_;
      }

      CooMatrixT* getCooJacobian() const
      {
        return coo_jac_;
      }

      bool hasJacobian() override
      {
        return true;
      }

      void updateTime(RealT /* t */, RealT /* a */) override
      {
        // No time to update in bus models
      }

      virtual ScalarT&       Vr()       = 0;
      virtual const ScalarT& Vr() const = 0;
      virtual ScalarT&       Vi()       = 0;
      virtual const ScalarT& Vi() const = 0;

      /// Columns of the terminal voltage. Fixed inputs have no solver column.
      virtual std::array<IdxT, 2> getVoltageIndices() const
      {
        if (size_ == 0)
        {
          return {INVALID_INDEX<IdxT>, INVALID_INDEX<IdxT>};
        }
        const auto* indices = y_indices_.getData();
        return {indices[0], indices[1]};
      }

      /// Rows receiving terminal currents, including sums published as signals.
      virtual std::array<IdxT, 2> getCurrentIndices() const
      {
        if (size_ == 0)
        {
          return {INVALID_INDEX<IdxT>, INVALID_INDEX<IdxT>};
        }
        const auto* indices = f_indices_.getData();
        return {indices[0], indices[1]};
      }

      virtual ScalarT&       Ir()       = 0;
      virtual const ScalarT& Ir() const = 0;
      virtual ScalarT&       Ii()       = 0;
      virtual const ScalarT& Ii() const = 0;

      virtual int setBusID(IdxT) = 0;

      /// Apply (status true) or clear a fault to ground with impedance R + jX.
      virtual int setFault(bool /* status */, RealT /* R */, RealT /* X */)
      {
        Log::error() << "Faults are not supported by this bus type\n";
        return 1;
      }

      /// Clear a fault to ground.
      int clearFault()
      {
        return setFault(false, 0.0, 0.0);
      }

      virtual const IdxT busID() const
      {
        return bus_id_;
      }

      const Model::VariableMonitorBase* getMonitor() const override;

    private:
      friend class SystemModel<ScalarT, IdxT>;
      friend class BusPort<ScalarT, IdxT>;

      SystemModel<ScalarT, IdxT>* parent_{nullptr};

    protected:
      /// Reserve indices for computed signals after all device coupling terms.
      virtual void setIndices(IdxT&)
      {
      }

      void allocateVectors()
      {
        if (!allocated_)
        {
          if (y_.resize(size_) != 0
              || yp_.resize(size_) != 0
              || f_.resize(size_) != 0
              || abs_tol_.resize(size_) != 0)
          {
            throw std::runtime_error("Failed to allocate bus vectors");
          }
        }

        if (parent_ == nullptr)
        {
          if (y_indices_.resize(size_) != 0
              || f_indices_.resize(size_) != 0)
          {
            throw std::runtime_error("Failed to allocate bus index vectors");
          }

          if (size_ != 0)
          {
            auto* y_indices = y_indices_.getData();
            auto* f_indices = f_indices_.getData();
            std::iota(y_indices, y_indices + size_, IdxT{0});
            std::iota(f_indices, f_indices + size_, IdxT{0});
          }

          y_indices_.setDataUpdated();
          f_indices_.setDataUpdated();
        }

        tag_.resize(static_cast<size_t>(size_));
        allocated_ = true;
      }

      IdxT size_{0};
      IdxT nnz_{0};

      IdxVectorT y_indices_;
      IdxVectorT f_indices_;

      VectorT           y_;
      VectorT           yp_;
      std::vector<bool> tag_;
      VectorT           abs_tol_;
      VectorT           f_;
      bool              allocated_{false};

      std::vector<ScalarT> g_;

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

      IdxT bus_id_{INVALID_INDEX<IdxT>};

      /// Variable monitor
      std::unique_ptr<MonitorT> monitor_;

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
