
#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/Signals/SignalPorts.hpp>
#include <GridKit/Utilities/Enum.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    enum class BusExternalVariables : size_t
    {
      FAULT, ///< \f$u_f\f$ Fault admittance multiplier
    };

    /*!
     * @brief Bus with rectangular voltage variables and current balance equations.
     */
    template <typename scalar_type, typename index_type>
    class Bus : public BusBase<scalar_type, index_type>
    {
      using BusBase<scalar_type, index_type>::bus_id_;
      using BusBase<scalar_type, index_type>::size_;
      using BusBase<scalar_type, index_type>::nnz_;
      using BusBase<scalar_type, index_type>::y_;
      using BusBase<scalar_type, index_type>::yp_;
      using BusBase<scalar_type, index_type>::f_;
      using BusBase<scalar_type, index_type>::tag_;
      using BusBase<scalar_type, index_type>::abs_tol_;
      using BusBase<scalar_type, index_type>::variable_indices_;
      using BusBase<scalar_type, index_type>::residual_indices_;
      using BusBase<scalar_type, index_type>::coo_jac_;
      using BusBase<scalar_type, index_type>::monitor_;
      using BusBase<scalar_type, index_type>::allocated_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename BusBase<ScalarT, IdxT>::RealT;
      using CooMatrixT = typename BusBase<ScalarT, IdxT>::CooMatrixT;
      using MonitorT   = typename BusBase<ScalarT, IdxT>::MonitorT;
      using ModelDataT = BusData<RealT, IdxT>;
      using BusTypeT   = typename BusData<RealT, IdxT>::BusType;

      using SignalPortsT = Signals::SignalPorts<ScalarT, ModelDataT>;

    public:
      Bus();
      Bus(ScalarT Vr, ScalarT Vi);
      Bus(const ModelDataT& data);
      virtual ~Bus();

      virtual int setBusID(IdxT) override final;
      virtual int setFault(bool status, RealT R, RealT X) override final;
      int         setFaultImpedance(RealT R, RealT X);
      virtual int allocate() override final;
      virtual int setSignalIndices() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int initialize() override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual Model::ConfigurationChecks verify() const override final;

      virtual BusTypeT BusType() const override final
      {
        return BusTypeT::DEFAULT;
      }

      ScalarT& Vr() override
      {
        return y_.getData()[0];
      }

      const ScalarT& Vr() const override
      {
        return y_.getData()[0];
      }

      ScalarT& Vi() override
      {
        return y_.getData()[1];
      }

      const ScalarT& Vi() const override
      {
        return y_.getData()[1];
      }

      ScalarT& Ir() override
      {
        return f_.getData()[0];
      }

      const ScalarT& Ir() const override
      {
        return f_.getData()[0];
      }

      ScalarT& Ii() override
      {
        return f_.getData()[1];
      }

      const ScalarT& Ii() const override
      {
        return f_.getData()[1];
      }

      SignalPortsT& getPorts()
      {
        return ports_;
      }

      __attribute__((always_inline)) inline int evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f);

    protected:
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

    private:
      static constexpr auto FAULT = static_cast<size_t>(BusExternalVariables::FAULT);

      static constexpr auto NUM_SIGNALS = Utilities::enum_size<BusExternalVariables>();

      // Two current balances, differentiated against both voltages and the inputs.
      static constexpr size_t MAX_NNZ = 2 * (2 + NUM_SIGNALS);

      IdxT  J_rows_buffer_[MAX_NNZ];
      IdxT  J_cols_buffer_[MAX_NNZ];
      RealT J_vals_buffer_[MAX_NNZ];

      ScalarT Vr_{0.0};
      ScalarT Vi_{0.0};
      ScalarT fault_{0.0};

      /* Fault admittance */
      RealT fault_g_{0.0};
      RealT fault_b_{0.0};

      IdxT ws_indices_[NUM_SIGNALS]{INVALID_INDEX<IdxT>};

      /// Signal ports (inlets and outlets)
      SignalPortsT ports_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
