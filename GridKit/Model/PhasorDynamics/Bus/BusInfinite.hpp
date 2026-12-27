
#pragma once

#include <array>

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief Implementation of an "infinite" bus.
     *
     *
     *
     */
    template <typename scalar_type, typename index_type>
    class BusInfinite : public BusBase<scalar_type, index_type>
    {
      using BusBase<scalar_type, index_type>::bus_id_;
      using BusBase<scalar_type, index_type>::size_;
      using BusBase<scalar_type, index_type>::nnz_;
      using BusBase<scalar_type, index_type>::y_;
      using BusBase<scalar_type, index_type>::yp_;
      using BusBase<scalar_type, index_type>::f_;
      using BusBase<scalar_type, index_type>::coo_jac_;
      using BusBase<scalar_type, index_type>::monitor_;

    private:
      using ScalarT    = scalar_type;
      using IdxT       = index_type;
      using RealT      = typename BusBase<ScalarT, IdxT>::RealT;
      using CooMatrixT = typename BusBase<ScalarT, IdxT>::CooMatrixT;
      using MonitorT   = typename BusBase<ScalarT, IdxT>::MonitorT;
      using ModelDataT = BusData<RealT, IdxT>;
      using BusTypeT   = typename BusData<RealT, IdxT>::BusType;

    public:
      BusInfinite();
      BusInfinite(ScalarT Vr, ScalarT Vi);
      BusInfinite(const ModelDataT& data);
      virtual ~BusInfinite();

      virtual int setBusID(IdxT) override final;
      virtual int allocate() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int initialize() override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      virtual BusTypeT BusType() const override final
      {
        return BusTypeT::SLACK;
      }

      std::pair<const ScalarT&, const ScalarT&> getVoltage() const override
      {
        return {Vr_, Vi_};
      }

      void setVoltage(ScalarT vr, ScalarT vi)
      {
        Vr_ = vr;
        Vi_ = vi;
      }

      /// Current outputs of this bus, which has no solver equations.
      std::array<ScalarT, 2>& getCouplingResidual()
      {
        return h_;
      }

      ScalarT& Ir() override
      {
        return h_[0];
      }

      const ScalarT& Ir() const override
      {
        return h_[0];
      }

      ScalarT& Ii() override
      {
        return h_[1];
      }

      const ScalarT& Ii() const override
      {
        return h_[1];
      }

    private:
      ScalarT Vr_{0.0};
      ScalarT Vi_{0.0};
      std::array<ScalarT, 2> h_{};

      ScalarT VrB_{0.0};
      ScalarT ViB_{0.0};
      ScalarT IrB_{0.0};
      ScalarT IiB_{0.0};
    };

  } // namespace PhasorDynamics
} // namespace GridKit
