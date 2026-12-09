#pragma once

#include <GridKit/Model/PhasorDynamics/BusBase.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    /*!
     * @brief A subsystem's copy of a parent bus.
     *
     * Subsystem devices read the voltage from the copy and connect their
     * currents to the parent bus, which evaluates the bus residual.
     */
    template <typename scalar_type, typename index_type>
    class BusExternal : public BusBase<scalar_type, index_type>
    {
      using BusBase<scalar_type, index_type>::bus_id_;
      using BusBase<scalar_type, index_type>::size_;
      using BusBase<scalar_type, index_type>::y_;
      using BusBase<scalar_type, index_type>::variable_indices_;
      using BusBase<scalar_type, index_type>::residual_indices_;

    private:
      using ScalarT  = scalar_type;
      using IdxT     = index_type;
      using RealT    = typename BusBase<ScalarT, IdxT>::RealT;
      using VectorT  = typename BusBase<ScalarT, IdxT>::VectorT;
      using BusTypeT = typename BusBase<ScalarT, IdxT>::BusTypeT;

    public:
      explicit BusExternal(BusBase<ScalarT, IdxT>* bus);
      virtual ~BusExternal();

      int  bindCopy(VectorT& y, IdxT offset);
      void copy();

      virtual int setBusID(IdxT) override final;
      virtual int allocate() override final;
      virtual int tagDifferentiable() override final;
      virtual int setAbsoluteTolerance(RealT rel_tol) override final;
      virtual int initialize() override final;
      virtual int evaluateResidual() override final;
      virtual int evaluateJacobian() override final;

      void connectCurrent(IdxT index) override final
      {
        bus_->connectCurrent(index);
      }

      virtual BusTypeT BusType() const override final
      {
        return bus_->BusType();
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
        return bus_->Ir();
      }

      const ScalarT& Ir() const override
      {
        return bus_->Ir();
      }

      ScalarT& Ii() override
      {
        return bus_->Ii();
      }

      const ScalarT& Ii() const override
      {
        return bus_->Ii();
      }

    private:
      BusBase<ScalarT, IdxT>* bus_;
    };

  } // namespace PhasorDynamics
} // namespace GridKit
