#pragma once

#include <GridKit/Model/PhasorDynamics/Component.hpp>
#include <GridKit/Model/PhasorDynamics/SignalPorts.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit::Gas
{
  template <typename ScalarT, typename IdxT>
  class GasComponent : public PhasorDynamics::Component<ScalarT, IdxT>
  {
  public:
    using RealT = typename ScalarTraits<ScalarT>::RealT;

    int setGridKitComponentID(IdxT id) final
    {
      this->gridkit_component_id_ = id;
      return 0;
    }

    int allocate() override
    {
      delete this->coo_jac_;
      this->coo_jac_ = nullptr;
      if (!this->allocated_)
      {
        this->allocateVectors(this->size_);
      }
      this->tag_.resize(static_cast<std::size_t>(this->size_));
      this->variable_indices_.resize(static_cast<std::size_t>(this->size_));
      this->residual_indices_.resize(static_cast<std::size_t>(this->size_));
      for (IdxT j = 0; j < this->size_; ++j)
      {
        this->setVariableIndex(j, j);
        this->setResidualIndex(j, j);
      }
      this->allocated_ = true;
      return 0;
    }

    int setAbsoluteTolerance(RealT tol) final
    {
      this->abs_tol_.setToConst(static_cast<ScalarT>(tol));
      return 0;
    }

  protected:
    explicit GasComponent(IdxT size)
    {
      this->size_ = size;
    }

    int finishInitialization()
    {
      this->y_.setDataUpdated();
      this->yp_.setDataUpdated();
      if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
      {
        return this->initializeDependencyTrackingVariableNumbers();
      }
      return 0;
    }

    void beginJacobian(IdxT capacity)
    {
      if (capacity != capacity_)
      {
        const auto count = static_cast<std::size_t>(capacity);
        auto       rows  = std::make_unique<IdxT[]>(count);
        auto       cols  = std::make_unique<IdxT[]>(count);
        auto       vals  = std::make_unique<RealT[]>(count);
        delete this->coo_jac_;
        this->coo_jac_ = nullptr;
        delete[] this->J_rows_buffer_;
        delete[] this->J_cols_buffer_;
        delete[] this->J_vals_buffer_;
        this->J_rows_buffer_ = rows.release();
        this->J_cols_buffer_ = cols.release();
        this->J_vals_buffer_ = vals.release();
        capacity_            = capacity;
      }
      this->nnz_ = 0;
    }

    void addPartial(IdxT row, IdxT column, RealT partial)
    {
      if (column == INVALID_INDEX<IdxT>)
      {
        return;
      }
      const IdxT k            = this->nnz_++;
      this->J_rows_buffer_[k] = row;
      this->J_cols_buffer_[k] = column;
      this->J_vals_buffer_[k] = partial;
    }

  private:
    IdxT capacity_{0};
  };
} // namespace GridKit::Gas
