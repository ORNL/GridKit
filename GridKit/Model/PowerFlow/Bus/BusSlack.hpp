
#pragma once

#include <GridKit/Model/PowerFlow/Bus/BaseBus.hpp>
#include <GridKit/Model/PowerFlow/PowerFlowData.hpp>

namespace GridKit
{
  /*!
   * @brief Implementation of a slack bus.
   *
   * Slack bus sets voltage _V_ and phase _theta_ as constants.
   * Active and reactive power, _P_ and _Q_, are component model outputs,
   * but are computed outside the BusSlack class.
   *
   *
   */
  template <typename scalar_type, typename index_type>
  class BusSlack : public BaseBus<scalar_type, index_type>
  {
    using BaseBus<scalar_type, index_type>::size_;
    using BaseBus<scalar_type, index_type>::y_;
    using BaseBus<scalar_type, index_type>::yp_;
    using BaseBus<scalar_type, index_type>::f_;
    using BaseBus<scalar_type, index_type>::g_;

  private:
    using ScalarT = scalar_type;
    using IdxT    = index_type;
    using RealT   = typename ModelEvaluatorImpl<ScalarT, IdxT>::RealT;
    using BusData = GridKit::PowerFlowData::BusData<RealT, IdxT>;

  public:
    BusSlack();
    BusSlack(ScalarT V, ScalarT theta);
    BusSlack(BusData& data);
    virtual ~BusSlack();
    virtual int evaluateResidual();
    virtual int evaluateAdjointResidual();

    /// @todo Should slack bus allow changing voltage?
    virtual ScalarT& V()
    {
      return V_;
    }

    virtual const ScalarT& V() const
    {
      return V_;
    }

    /// @todo Should slack bus allow changing phase?
    virtual ScalarT& theta()
    {
      return theta_;
    }

    virtual const ScalarT& theta() const
    {
      return theta_;
    }

    virtual ScalarT& P()
    {
      return P_;
    }

    virtual const ScalarT& P() const
    {
      return P_;
    }

    virtual ScalarT& Q()
    {
      return Q_;
    }

    virtual const ScalarT& Q() const
    {
      return Q_;
    }

    /// @todo Should slack bus allow changing voltage?
    virtual ScalarT& lambdaP()
    {
      return thetaB_;
    }

    virtual const ScalarT& lambdaP() const
    {
      return thetaB_;
    }

    /// @todo Should slack bus allow changing phase?
    virtual ScalarT& lambdaQ()
    {
      return VB_;
    }

    virtual const ScalarT& lambdaQ() const
    {
      return VB_;
    }

    virtual ScalarT& PB()
    {
      return PB_;
    }

    virtual const ScalarT& PB() const
    {
      return PB_;
    }

    virtual ScalarT& QB()
    {
      return QB_;
    }

    virtual const ScalarT& QB() const
    {
      return QB_;
    }

    virtual int BusType() const
    {
      return BaseBus<ScalarT, IdxT>::BusType::Slack;
    }

  private:
    ScalarT V_;
    ScalarT theta_;
    ScalarT P_;
    ScalarT Q_;

    ScalarT VB_;
    ScalarT thetaB_;
    ScalarT PB_;
    ScalarT QB_;

  }; // class BusSlack

} // namespace GridKit
