/**
 * @file VscdctImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VSCDCT VSC DC line model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/Vscdct.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/VscdctData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a VSCDCT VSC DC line from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vscdct<scalar_type, index_type>::Vscdct(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<VscdctInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<VscdctExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<VscdctCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Vscdct<scalar_type, index_type>::~Vscdct() = default;

      /**
       * @brief Validate the VSCDCT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vscdct<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vscdct");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "SMAXFROM must be positive");
        checks.check(SMAXTO_ > ZERO<RealT>, "SMAXTO must be positive");
        checks.check(DCMODEFROM_ != DCMODETO_, "one of DCMODEFROM and DCMODETO must be 1");
        checks.check(vset_ > ZERO<RealT>, "DC voltage setpoint of the voltage-controlling end must be positive");
        checks.check(PWFFROM_ <= ONE<RealT>, "PWFFROM must not exceed 1");
        checks.check(Kp1_ > ZERO<RealT>, "Kp1 must be positive");
        checks.check(qlo1_ < qhi1_, "Qmin1 must be less than Qmax1");
        checks.check(Iacmax1_ > ZERO<RealT>, "Iacmax1 must be positive");
        checks.check(PWFTO_ <= ONE<RealT>, "PWFTO must not exceed 1");
        checks.check(Kp2_ > ZERO<RealT>, "Kp2 must be positive");
        checks.check(qlo2_ < qhi2_, "Qmin2 must be less than Qmax2");
        checks.check(Iacmax2_ > ZERO<RealT>, "Iacmax2 must be positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Vscdct: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y    = y_.getData();
        auto*       w    = w_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();

        const ScalarT vr1 = w[VR1];
        const ScalarT vi1 = w[VI1];
        const ScalarT ec1 = std::sqrt(vr1 * vr1 + vi1 * vi1);
        const ScalarT vr2 = w[VR2];
        const ScalarT vi2 = w[VI2];
        const ScalarT ec2 = std::sqrt(vr2 * vr2 + vi2 * vi2);
        const ScalarT ir1{ir1_};
        const ScalarT ii1{ii1_};
        const ScalarT ir2{ir2_};
        const ScalarT ii2{ii2_};
        const ScalarT idc{idc_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT vqref1{vqref1_};
        const ScalarT vqref2{vqref2_};

        const ScalarT iqx1 = Math::ramp(ec1 - Vcmx1_);
        const ScalarT vsq1 = vr1 * vr1 + vi1 * vi1;
        const ScalarT vtt1{std::sqrt(vsq1 * vsq1 + static_cast<RealT>(1.0e-8))};
        const ScalarT vt1  = std::sqrt(vtt1);
        const ScalarT iqo1 = vt1 / (ec1 * ec1) * this->toComponentBase(vi1 * ir1 - vr1 * ii1) + iqx1;
        const ScalarT q1   = vt1 * (iqo1 - iqx1);
        const ScalarT iqx2 = Math::ramp(ec2 - Vcmx2_);
        const ScalarT vsq2 = vr2 * vr2 + vi2 * vi2;
        const ScalarT vtt2{std::sqrt(vsq2 * vsq2 + static_cast<RealT>(1.0e-8))};
        const ScalarT vt2  = std::sqrt(vtt2);
        const ScalarT iqo2 = vt2 / (ec2 * ec2) * this->toComponentBase(vi2 * ir2 - vr2 * ii2) / ks_ + iqx2;
        const ScalarT q2   = vt2 * (iqo2 - iqx2);
        const ScalarT ipo1 = vt1 / (ec1 * ec1) * this->toComponentBase(vr1 * ir1 + vi1 * ii1);
        const ScalarT aq1{(ONE<RealT> - mix1_) * (ONE<RealT> - mix1_) * ipo1 * ipo1 + mix1_ * mix1_ * iqo1 * iqo1 + static_cast<RealT>(1.0e-9)};
        const ScalarT bq1   = (ONE<RealT> - mix1_) * ipo1 * ipo1 + mix1_ * iqo1 * iqo1;
        const ScalarT over1 = ipo1 * ipo1 + iqo1 * iqo1 - Iacmax1_ * Iacmax1_;
        const ScalarT pdes1 = vt1 * ipo1;
        const ScalarT uq1   = Kp1_ * ((ac1_on_ + (ONE<RealT> - ac1_on_) * this->toComponentBase(ONE<RealT>)) * vqref1 - (ac1_on_ * (ec1 + Droop1_ * q1) + (ONE<RealT> - ac1_on_) * q1));
        const ScalarT ipo2  = vt2 / (ec2 * ec2) * this->toComponentBase(vr2 * ir2 + vi2 * ii2) / ks_;
        const ScalarT aq2{(ONE<RealT> - mix2_) * (ONE<RealT> - mix2_) * ipo2 * ipo2 + mix2_ * mix2_ * iqo2 * iqo2 + static_cast<RealT>(1.0e-9)};
        const ScalarT bq2   = (ONE<RealT> - mix2_) * ipo2 * ipo2 + mix2_ * iqo2 * iqo2;
        const ScalarT over2 = ipo2 * ipo2 + iqo2 * iqo2 - Iacmax2_ * Iacmax2_;
        const ScalarT pdes2 = vt2 * ipo2;
        const ScalarT uq2   = Kp2_ * ((ac2_on_ + (ONE<RealT> - ac2_on_) * this->toComponentBase(ONE<RealT>) / ks_) * vqref2 - (ac2_on_ * (ec2 + Droop2_ * q2) + (ONE<RealT> - ac2_on_) * q2));
        const ScalarT pv    = from_on_ * ks_ * pdes2 + (ONE<RealT> - from_on_) * pdes1;
        const ScalarT plt{vmw_ * idc - rmw_ * idc * idc - (from_on_ * converterLoss(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_) + (ONE<RealT> - from_on_) * converterLoss(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_)) / SMAXFROM_};
        const ScalarT lim1 = vt1 * ipo1;
        const ScalarT lim2 = ks_ * vt2 * ipo2;
        const ScalarT limp = from_on_ * lim1 + (ONE<RealT> - from_on_) * lim2;
        const ScalarT both{Math::sigmoid(std::sqrt(plt * plt + static_cast<RealT>(1.0e-12)) - std::sqrt(limp * limp + static_cast<RealT>(1.0e-12)))};
        const ScalarT full1{Math::sigmoid(std::sqrt((ONE<RealT> - p1_on_) * iqo1 * iqo1 + ipo1 * ipo1 + static_cast<RealT>(1.0e-12)) - Iacmax1_)};
        const ScalarT full2{Math::sigmoid(std::sqrt((ONE<RealT> - p2_on_) * iqo2 * iqo2 + ipo2 * ipo2 + static_cast<RealT>(1.0e-12)) - Iacmax2_)};
        const ScalarT fullp = from_on_ * full1 + (ONE<RealT> - from_on_) * full2;
        const ScalarT fullv = from_on_ * full2 + (ONE<RealT> - from_on_) * full1;
        const ScalarT plin  = (ONE<RealT> - fullp) * (ONE<RealT> - fullv) * pref + fullp * (ONE<RealT> - fullv) * limp + (ONE<RealT> - fullp) * fullv * plt + fullp * fullv * (both * limp + (ONE<RealT> - both) * plt);
        dpv_                = static_cast<RealT>(pv + vmw_ * idc + (from_on_ * converterLoss(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_) + (ONE<RealT> - from_on_) * converterLoss(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_)) / SMAXFROM_);

        y[PDES1]  = pdes1;
        y[XQ1]    = vt1 * iqo1 - uq1;
        y[VM1]    = ec1;
        y[PDES2]  = pdes2;
        y[XQ2]    = vt2 * iqo2 - uq2;
        y[VM2]    = ec2;
        y[VTR1]   = vr1;
        y[VTR2]   = vr2;
        y[VTI1]   = vi1;
        y[VTI2]   = vi2;
        y[PDCORD] = from_on_ * pdes1 + (ONE<RealT> - from_on_) * ks_ * pdes2;
        y[PDCLIM] = plin;
        y[PLIN]   = plin;
        y[IDC]    = idc_;
        y[PV]     = pv;
        y[ILT]    = idc;
        y[PLT]    = plt;
        y[Q1]     = q1;
        y[UQ1]    = uq1;
        y[IPD1]   = ipo1;
        y[IQD1]   = iqo1;
        y[ICIR1]  = sqrtramp((Iacmax1_ - q1_on_ * iqo1 - p1_on_ * ipo1) * (Iacmax1_ + q1_on_ * iqo1 + p1_on_ * ipo1));
        y[LAM1]   = -Math::ramp(over1) / (bq1 + sqrtramp(bq1 * bq1 - aq1 * Math::ramp(over1)) + static_cast<RealT>(1.0e-9));
        y[IPO1]   = ipo1;
        y[IQO1]   = iqo1;
        y[IQX1]   = iqx1;
        y[Q2]     = q2;
        y[UQ2]    = uq2;
        y[IPD2]   = ipo2;
        y[IQD2]   = iqo2;
        y[ICIR2]  = sqrtramp((Iacmax2_ - q2_on_ * iqo2 - p2_on_ * ipo2) * (Iacmax2_ + q2_on_ * iqo2 + p2_on_ * ipo2));
        y[LAM2]   = -Math::ramp(over2) / (bq2 + sqrtramp(bq2 * bq2 - aq2 * Math::ramp(over2)) + static_cast<RealT>(1.0e-9));
        y[IPO2]   = ipo2;
        y[IQO2]   = iqo2;
        y[IQX2]   = iqx2;
        y[Y_IR1]  = ir1_;
        y[Y_II1]  = ii1_;
        y[Y_IR2]  = ir2_;
        y[Y_II2]  = ii2_;

        w[PREF]   = ScalarT{pref_};
        w[VQREF1] = ScalarT{vqref1_};
        w[VQREF2] = ScalarT{vqref2_};

        w_.setDataUpdated();
        auto* h  = h_.getData();
        h[H_IR1] = y[Y_IR1];
        h[H_II1] = y[Y_II1];
        h[H_IR2] = y[Y_IR2];
        h[H_II2] = y[Y_II2];
        h_.setDataUpdated();
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        // For DependencyTracking::Variable, set variable numbers
        if constexpr (std::is_same_v<scalar_type, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }

        return 0;
      }

      /**
       * @brief Identify the differential variables
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PDES1]  = in_service_;
        tag_[XQ1]    = in_service_;
        tag_[VM1]    = in_service_;
        tag_[PDES2]  = in_service_;
        tag_[XQ2]    = in_service_;
        tag_[VM2]    = in_service_;
        tag_[VTR1]   = in_service_;
        tag_[VTR2]   = in_service_;
        tag_[VTI1]   = in_service_;
        tag_[VTI2]   = in_service_;
        tag_[PDCORD] = in_service_;
        tag_[PDCLIM] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus1      = bus_ports_.template get<ModelDataT::Buses::bus1>();
        bus1.setVoltageIndices(&w_indices[VR1]);
        bus1.setCurrentIndices(&h_indices[H_IR1], &h_.getData()[H_IR1]);
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        bus2.setVoltageIndices(&w_indices[VR2]);
        bus2.setCurrentIndices(&h_indices[H_IR2], &h_.getData()[H_IR2]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w    = w_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        w[VR1]           = bus1->Vr();
        w[VI1]           = bus1->Vi();
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        w[VR2]           = bus2->Vr();
        w[VI2]           = bus2->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::scatter()
      {
        const auto* h    = h_.getData();
        const auto& bus1 = bus_ports_.template get<ModelDataT::Buses::bus1>();
        if (bus1.canScatter())
        {
          bus1->Ir() += h[H_IR1];
          bus1->Ii() += h[H_II1];
        }
        const auto& bus2 = bus_ports_.template get<ModelDataT::Buses::bus2>();
        if (bus2.canScatter())
        {
          bus2->Ir() += h[H_IR2];
          bus2->Ii() += h[H_II2];
        }
      }

      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vscdct<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vscdct<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT pdes1  = y[PDES1];
        const ScalarT xq1    = y[XQ1];
        const ScalarT vm1    = y[VM1];
        const ScalarT pdes2  = y[PDES2];
        const ScalarT xq2    = y[XQ2];
        const ScalarT vm2    = y[VM2];
        const ScalarT vtr1   = y[VTR1];
        const ScalarT vtr2   = y[VTR2];
        const ScalarT vti1   = y[VTI1];
        const ScalarT vti2   = y[VTI2];
        const ScalarT pdcord = y[PDCORD];
        const ScalarT pdclim = y[PDCLIM];
        const ScalarT plin   = y[PLIN];
        const ScalarT idc    = y[IDC];
        const ScalarT pv     = y[PV];
        const ScalarT ilt    = y[ILT];
        const ScalarT plt    = y[PLT];
        const ScalarT q1     = y[Q1];
        const ScalarT uq1    = y[UQ1];
        const ScalarT ipd1   = y[IPD1];
        const ScalarT iqd1   = y[IQD1];
        const ScalarT icir1  = y[ICIR1];
        const ScalarT lam1   = y[LAM1];
        const ScalarT ipo1   = y[IPO1];
        const ScalarT iqo1   = y[IQO1];
        const ScalarT iqx1   = y[IQX1];
        const ScalarT q2     = y[Q2];
        const ScalarT uq2    = y[UQ2];
        const ScalarT ipd2   = y[IPD2];
        const ScalarT iqd2   = y[IQD2];
        const ScalarT icir2  = y[ICIR2];
        const ScalarT lam2   = y[LAM2];
        const ScalarT ipo2   = y[IPO2];
        const ScalarT iqo2   = y[IQO2];
        const ScalarT iqx2   = y[IQX2];
        const ScalarT ir1    = y[Y_IR1];
        const ScalarT ii1    = y[Y_II1];
        const ScalarT ir2    = y[Y_IR2];
        const ScalarT ii2    = y[Y_II2];

        const ScalarT pdes1_dot  = yp[PDES1];
        const ScalarT xq1_dot    = yp[XQ1];
        const ScalarT vm1_dot    = yp[VM1];
        const ScalarT pdes2_dot  = yp[PDES2];
        const ScalarT xq2_dot    = yp[XQ2];
        const ScalarT vm2_dot    = yp[VM2];
        const ScalarT vtr1_dot   = yp[VTR1];
        const ScalarT vtr2_dot   = yp[VTR2];
        const ScalarT vti1_dot   = yp[VTI1];
        const ScalarT vti2_dot   = yp[VTI2];
        const ScalarT pdcord_dot = yp[PDCORD];
        const ScalarT pdclim_dot = yp[PDCLIM];

        const ScalarT pref   = this->toComponentBase(w[PREF]);
        const ScalarT vqref1 = w[VQREF1];
        const ScalarT vqref2 = w[VQREF2];

        const ScalarT vr1    = w[VR1];
        const ScalarT vi1    = w[VI1];
        const ScalarT vr2    = w[VR2];
        const ScalarT vi2    = w[VI2];
        const ScalarT ec1    = std::sqrt(w[VR1] * w[VR1] + w[VI1] * w[VI1]);
        const ScalarT ec2    = std::sqrt(w[VR2] * w[VR2] + w[VI2] * w[VI2]);
        const ScalarT pmain  = pref;
        const ScalarT minabs = Math::sigmoid(std::sqrt(pdclim * pdclim + static_cast<RealT>(1.0e-12)) - std::sqrt(pmain * pmain + static_cast<RealT>(1.0e-12)));
        const ScalarT vsq1   = vtr1 * vtr1 + vti1 * vti1;
        const ScalarT vtt1   = std::sqrt(vsq1 * vsq1 + static_cast<RealT>(1.0e-8));
        const ScalarT vt1    = std::sqrt(vtt1);
        const ScalarT full1  = Math::sigmoid(std::sqrt((ONE<RealT> - p1_on_) * iqd1 * iqd1 + ipd1 * ipd1 + static_cast<RealT>(1.0e-12)) - Iacmax1_);
        const ScalarT lim1   = vt1 * ipo1;
        const ScalarT over1  = ipd1 * ipd1 + iqd1 * iqd1 - Iacmax1_ * Iacmax1_;
        const ScalarT aq1    = (ONE<RealT> - mix1_) * (ONE<RealT> - mix1_) * ipd1 * ipd1 + mix1_ * mix1_ * iqd1 * iqd1 + static_cast<RealT>(1.0e-9);
        const ScalarT bq1    = (ONE<RealT> - mix1_) * ipd1 * ipd1 + mix1_ * iqd1 * iqd1;
        const ScalarT root1  = Math::sigmoid(bq1 * bq1 / aq1 - over1);
        const ScalarT vsq2   = vtr2 * vtr2 + vti2 * vti2;
        const ScalarT vtt2   = std::sqrt(vsq2 * vsq2 + static_cast<RealT>(1.0e-8));
        const ScalarT vt2    = std::sqrt(vtt2);
        const ScalarT full2  = Math::sigmoid(std::sqrt((ONE<RealT> - p2_on_) * iqd2 * iqd2 + ipd2 * ipd2 + static_cast<RealT>(1.0e-12)) - Iacmax2_);
        const ScalarT lim2   = ks_ * vt2 * ipo2;
        const ScalarT over2  = ipd2 * ipd2 + iqd2 * iqd2 - Iacmax2_ * Iacmax2_;
        const ScalarT aq2    = (ONE<RealT> - mix2_) * (ONE<RealT> - mix2_) * ipd2 * ipd2 + mix2_ * mix2_ * iqd2 * iqd2 + static_cast<RealT>(1.0e-9);
        const ScalarT bq2    = (ONE<RealT> - mix2_) * ipd2 * ipd2 + mix2_ * iqd2 * iqd2;
        const ScalarT root2  = Math::sigmoid(bq2 * bq2 / aq2 - over2);
        const ScalarT fullp  = from_on_ * full1 + (ONE<RealT> - from_on_) * full2;
        const ScalarT fullv  = from_on_ * full2 + (ONE<RealT> - from_on_) * full1;
        const ScalarT limp   = from_on_ * lim1 + (ONE<RealT> - from_on_) * lim2;
        const ScalarT limv   = from_on_ * lim2 + (ONE<RealT> - from_on_) * lim1;
        const ScalarT both   = Math::sigmoid(std::sqrt(plt * plt + static_cast<RealT>(1.0e-12)) - std::sqrt(limp * limp + static_cast<RealT>(1.0e-12)));
        const ScalarT pvsc1  = from_on_ * pdcord + (ONE<RealT> - from_on_) * pv;
        const ScalarT pvsc2  = from_on_ * pv + (ONE<RealT> - from_on_) * pdcord;

        f[PDES1]  = -pdes1_dot + (pvsc1 - pdes1) / Tpo1_;
        f[XQ1]    = -xq1_dot + (uq1 - Kt1_ * (uq1 + xq1 - vt1 * iqd1) - Ktp1_ * (iqd1 - iqo1)) / Tac1_;
        f[VM1]    = -vm1_dot + (ec1 - vm1) / Tacm1_;
        f[PDES2]  = -pdes2_dot + (pvsc2 / ks_ - pdes2) / Tpo2_;
        f[XQ2]    = -xq2_dot + (uq2 - Kt2_ * (uq2 + xq2 - vt2 * iqd2) - Ktp2_ * (iqd2 - iqo2)) / Tac2_;
        f[VM2]    = -vm2_dot + (ec2 - vm2) / Tacm2_;
        f[VTR1]   = -vtr1_dot + (vr1 - vtr1) / tvolt_;
        f[VTR2]   = -vtr2_dot + (vr2 - vtr2) / tvolt_;
        f[VTI1]   = -vti1_dot + (vi1 - vti1) / tvolt_;
        f[VTI2]   = -vti2_dot + (vi2 - vti2) / tvolt_;
        f[PDCORD] = -pdcord_dot + (minabs * pmain + (ONE<RealT> - minabs) * pdclim - pdcord) / TpoDCL_;
        f[PDCLIM] = -pdclim_dot + (plin - pdclim) / Tpolim_;
        f[PLIN]   = -plin + (ONE<RealT> - fullp) * (ONE<RealT> - fullv) * pmain + fullp * (ONE<RealT> - fullv) * limp + (ONE<RealT> - fullp) * fullv * plt + fullp * fullv * (both * limp + (ONE<RealT> - both) * plt);
        f[IDC]    = -pdcord + vmw_ * idc - rmw_ * idc * idc - (from_on_ * converterLoss(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_) + (ONE<RealT> - from_on_) * converterLoss(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_)) / SMAXFROM_;
        f[PV]     = -pv + dpv_ - vmw_ * idc - (from_on_ * converterLoss(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_) + (ONE<RealT> - from_on_) * converterLoss(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_)) / SMAXFROM_;
        f[ILT]    = -limv + dpv_ - vmw_ * ilt - (from_on_ * converterLoss(ilt, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_) + (ONE<RealT> - from_on_) * converterLoss(ilt, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_)) / SMAXFROM_;
        f[PLT]    = -plt + vmw_ * ilt - rmw_ * ilt * ilt - (from_on_ * converterLoss(ilt, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_) + (ONE<RealT> - from_on_) * converterLoss(ilt, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_)) / SMAXFROM_;
        f[Q1]     = -q1 + vt1 * (iqo1 - iqx1);
        f[UQ1]    = -uq1 + Kp1_ * ((ac1_on_ + (ONE<RealT> - ac1_on_) * this->toComponentBase(ONE<RealT>)) * vqref1 - (ac1_on_ * (vm1 + Droop1_ * q1) + (ONE<RealT> - ac1_on_) * q1));
        f[IPD1]   = -ipd1 + pdes1 / vt1;
        f[IQD1]   = -iqd1 + Math::clamp(uq1 + xq1, qlo1_, qhi1_) / vt1;
        f[ICIR1]  = -icir1 + sqrtramp((Iacmax1_ - q1_on_ * iqd1 - p1_on_ * ipd1) * (Iacmax1_ + q1_on_ * iqd1 + p1_on_ * ipd1));
        f[LAM1]   = -lam1 - Math::ramp(over1) / (bq1 + sqrtramp(bq1 * bq1 - aq1 * Math::ramp(over1)) + static_cast<RealT>(1.0e-9));
        f[IPO1]   = -ipo1 + q1_on_ * Math::clamp(ipd1, -icir1, icir1) + p1_on_ * Math::clamp(ipd1, -Iacmax1_, Iacmax1_) + (ONE<RealT> - q1_on_ - p1_on_) * (root1 * (ONE<RealT> + (ONE<RealT> - mix1_) * lam1) * ipd1 + (ONE<RealT> - root1) * Iacmax1_ * ipd1 / std::sqrt(ipd1 * ipd1 + static_cast<RealT>(1.0e-12)));
        f[IQO1]   = -iqo1 + q1_on_ * Math::clamp(iqd1, -Iacmax1_, Iacmax1_) + p1_on_ * Math::clamp(iqd1, -icir1, icir1) + (ONE<RealT> - q1_on_ - p1_on_) * root1 * (ONE<RealT> + mix1_ * lam1) * iqd1;
        f[IQX1]   = -Math::min(iqx1, Vcmx1_ - ec1);
        f[Q2]     = -q2 + vt2 * (iqo2 - iqx2);
        f[UQ2]    = -uq2 + Kp2_ * ((ac2_on_ + (ONE<RealT> - ac2_on_) * this->toComponentBase(ONE<RealT>) / ks_) * vqref2 - (ac2_on_ * (vm2 + Droop2_ * q2) + (ONE<RealT> - ac2_on_) * q2));
        f[IPD2]   = -ipd2 + pdes2 / vt2;
        f[IQD2]   = -iqd2 + Math::clamp(uq2 + xq2, qlo2_, qhi2_) / vt2;
        f[ICIR2]  = -icir2 + sqrtramp((Iacmax2_ - q2_on_ * iqd2 - p2_on_ * ipd2) * (Iacmax2_ + q2_on_ * iqd2 + p2_on_ * ipd2));
        f[LAM2]   = -lam2 - Math::ramp(over2) / (bq2 + sqrtramp(bq2 * bq2 - aq2 * Math::ramp(over2)) + static_cast<RealT>(1.0e-9));
        f[IPO2]   = -ipo2 + q2_on_ * Math::clamp(ipd2, -icir2, icir2) + p2_on_ * Math::clamp(ipd2, -Iacmax2_, Iacmax2_) + (ONE<RealT> - q2_on_ - p2_on_) * (root2 * (ONE<RealT> + (ONE<RealT> - mix2_) * lam2) * ipd2 + (ONE<RealT> - root2) * Iacmax2_ * ipd2 / std::sqrt(ipd2 * ipd2 + static_cast<RealT>(1.0e-12)));
        f[IQO2]   = -iqo2 + q2_on_ * Math::clamp(iqd2, -Iacmax2_, Iacmax2_) + p2_on_ * Math::clamp(iqd2, -icir2, icir2) + (ONE<RealT> - q2_on_ - p2_on_) * root2 * (ONE<RealT> + mix2_ * lam2) * iqd2;
        f[IQX2]   = -Math::min(iqx2, Vcmx2_ - ec2);
        f[Y_IR1]  = -this->toComponentBase(ir1) + (ipo1 * vtr1 + (iqo1 - iqx1) * vti1) / vt1;
        f[Y_II1]  = -this->toComponentBase(ii1) + (ipo1 * vti1 - (iqo1 - iqx1) * vtr1) / vt1;
        f[Y_IR2]  = -this->toComponentBase(ir2) / ks_ + (ipo2 * vtr2 + (iqo2 - iqx2) * vti2) / vt2;
        f[Y_II2]  = -this->toComponentBase(ii2) / ks_ + (ipo2 * vti2 - (iqo2 - iqx2) * vtr2) / vt2;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vscdct<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR1] = in_service_ ? y[Y_IR1] : ScalarT{0};
        h[H_II1] = in_service_ ? y[Y_II1] : ScalarT{0};
        h[H_IR2] = in_service_ ? y[Y_IR2] : ScalarT{0};
        h[H_II2] = in_service_ ? y[Y_II2] : ScalarT{0};
        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Loss of a converter in MW
       *
       * @param[in] current DC current in kA.
       * @param[in] fixed Constant loss in MW.
       * @param[in] slope Loss per current in MW/kA.
       * @param[in] minimum Minimum loss in MW.
       * @param[in] on Mask of a minimum above the constant loss.
       * @return Larger one of the current-dependent and the minimum loss.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vscdct<scalar_type, index_type>::converterLoss(ScalarT current, RealT fixed, RealT slope, RealT minimum, RealT on)
      {
        const ScalarT loss = fixed + slope * std::sqrt(current * current + static_cast<RealT>(1.0e-12));
        return loss + on * Math::ramp(minimum - loss);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vscdct");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Vscdct");

        ir1_    = in_service_ ? initial_values.requireReal(InitialValue::ir1) : ZERO<RealT>;
        ii1_    = in_service_ ? initial_values.requireReal(InitialValue::ii1) : ZERO<RealT>;
        ir2_    = in_service_ ? initial_values.requireReal(InitialValue::ir2) : ZERO<RealT>;
        ii2_    = in_service_ ? initial_values.requireReal(InitialValue::ii2) : ZERO<RealT>;
        idc_    = initial_values.requireReal(InitialValue::idc);
        pref_   = initial_values.readReal(InitialValue::pref).value_or(pref_);
        vqref1_ = initial_values.readReal(InitialValue::vqref1).value_or(vqref1_);
        vqref2_ = initial_values.readReal(InitialValue::vqref2).value_or(vqref2_);

        SMAXFROM_    = reader.readReal(Params::SMAXFROM).value_or(SMAXFROM_);
        SMAXTO_      = reader.readReal(Params::SMAXTO).value_or(SMAXTO_);
        PWFFROM_     = reader.readNonNegative(Params::PWFFROM).value_or(PWFFROM_);
        PWFTO_       = reader.readNonNegative(Params::PWFTO).value_or(PWFTO_);
        ACMODEFROM_  = reader.readBool(Params::ACMODEFROM).value_or(ACMODEFROM_);
        ACMODETO_    = reader.readBool(Params::ACMODETO).value_or(ACMODETO_);
        DCMODEFROM_  = reader.readBool(Params::DCMODEFROM).value_or(DCMODEFROM_);
        DCMODETO_    = reader.readBool(Params::DCMODETO).value_or(DCMODETO_);
        RDC_         = reader.readNonNegative(Params::RDC).value_or(RDC_);
        FromVDCSet_  = reader.readReal(Params::FromVDCSet).value_or(FromVDCSet_);
        ToVDCSet_    = reader.readReal(Params::ToVDCSet).value_or(ToVDCSet_);
        FromMinLoss_ = reader.readNonNegative(Params::FromMinLoss).value_or(FromMinLoss_);
        FromALoss_   = reader.readNonNegative(Params::FromALoss).value_or(FromALoss_);
        FromBLoss_   = reader.readNonNegative(Params::FromBLoss).value_or(FromBLoss_);
        ToMinLoss_   = reader.readNonNegative(Params::ToMinLoss).value_or(ToMinLoss_);
        ToALoss_     = reader.readNonNegative(Params::ToALoss).value_or(ToALoss_);
        ToBLoss_     = reader.readNonNegative(Params::ToBLoss).value_or(ToBLoss_);
        Tpo1_        = reader.readNonNegative(Params::Tpo1).value_or(Tpo1_);
        Tacm1_       = reader.readNonNegative(Params::Tacm1).value_or(Tacm1_);
        Kp1_         = reader.readReal(Params::Kp1).value_or(Kp1_);
        Tac1_        = reader.readNonNegative(Params::Tac1).value_or(Tac1_);
        Droop1_      = reader.readNonNegative(Params::Droop1).value_or(Droop1_);
        Kt1_         = reader.readNonNegative(Params::Kt1).value_or(Kt1_);
        Ktp1_        = reader.readNonNegative(Params::Ktp1).value_or(Ktp1_);
        VCLimit1_    = reader.readNonNegative(Params::VCLimit1).value_or(VCLimit1_);
        Qmax1_       = reader.readReal(Params::Qmax1).value_or(Qmax1_);
        Qmin1_       = reader.readReal(Params::Qmin1).value_or(Qmin1_);
        Iacmax1_     = reader.readReal(Params::Iacmax1).value_or(Iacmax1_);
        Xreact1_     = reader.readNonNegative(Params::Xreact1).value_or(Xreact1_);
        Vcmx1_       = reader.readReal(Params::Vcmx1).value_or(Vcmx1_);
        Tpo2_        = reader.readNonNegative(Params::Tpo2).value_or(Tpo2_);
        Tacm2_       = reader.readNonNegative(Params::Tacm2).value_or(Tacm2_);
        Kp2_         = reader.readReal(Params::Kp2).value_or(Kp2_);
        Tac2_        = reader.readNonNegative(Params::Tac2).value_or(Tac2_);
        Droop2_      = reader.readNonNegative(Params::Droop2).value_or(Droop2_);
        Kt2_         = reader.readNonNegative(Params::Kt2).value_or(Kt2_);
        Ktp2_        = reader.readNonNegative(Params::Ktp2).value_or(Ktp2_);
        VCLimit2_    = reader.readNonNegative(Params::VCLimit2).value_or(VCLimit2_);
        Qmax2_       = reader.readReal(Params::Qmax2).value_or(Qmax2_);
        Qmin2_       = reader.readReal(Params::Qmin2).value_or(Qmin2_);
        Iacmax2_     = reader.readReal(Params::Iacmax2).value_or(Iacmax2_);
        Xreact2_     = reader.readNonNegative(Params::Xreact2).value_or(Xreact2_);
        Vcmx2_       = reader.readReal(Params::Vcmx2).value_or(Vcmx2_);
        TpoDCL_      = reader.readNonNegative(Params::TpoDCL).value_or(TpoDCL_);
        Tpolim_      = reader.readNonNegative(Params::Tpolim).value_or(Tpolim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::p1, [this]
                      { return w_.getData()[VR1] * y_.getData()[Y_IR1] + w_.getData()[VI1] * y_.getData()[Y_II1]; });
        monitor_->set(Variable::q1, [this]
                      { return w_.getData()[VI1] * y_.getData()[Y_IR1] - w_.getData()[VR1] * y_.getData()[Y_II1]; });
        monitor_->set(Variable::p2, [this]
                      { return w_.getData()[VR2] * y_.getData()[Y_IR2] + w_.getData()[VI2] * y_.getData()[Y_II2]; });
        monitor_->set(Variable::q2, [this]
                      { return w_.getData()[VI2] * y_.getData()[Y_IR2] - w_.getData()[VR2] * y_.getData()[Y_II2]; });
        monitor_->set(Variable::idc, [this]
                      { return y_.getData()[IDC]; });
        monitor_->set(Variable::vdcfrom, [this]
                      { return vset_ + from_on_ * RDC_ * y_.getData()[IDC]; });
        monitor_->set(Variable::vdcto, [this]
                      { return vset_ - (ONE<RealT> - from_on_) * RDC_ * y_.getData()[IDC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<VSCDCT_MANIFEST>({&Tpo1_, &Tacm1_, &Tac1_, &Tpo2_, &Tacm2_, &Tac2_, &TpoDCL_, &Tpolim_});

        this->setComponentBase(SMAXFROM_ * static_cast<RealT>(1.0e6));

        ks_ = SMAXTO_ / SMAXFROM_;
        if (DCMODEFROM_)
        {
          from_on_ = ONE<RealT>;
        }
        dir_  = ONE<RealT> - TWO<RealT> * from_on_;
        vset_ = from_on_ * ToVDCSet_ + (ONE<RealT> - from_on_) * FromVDCSet_;
        vmw_  = dir_ * vset_ / SMAXFROM_;
        rmw_  = RDC_ / SMAXFROM_;
        if (ACMODEFROM_)
        {
          ac1_on_ = ONE<RealT>;
        }
        if (FromMinLoss_ > FromALoss_)
        {
          min1_on_ = ONE<RealT>;
        }
        if (PWFFROM_ == ZERO<RealT>)
        {
          q1_on_ = ONE<RealT>;
        }
        if (PWFFROM_ == ONE<RealT>)
        {
          p1_on_ = ONE<RealT>;
        }
        mix1_ = PWFFROM_;
        if (q1_on_ + p1_on_ > ZERO<RealT>)
        {
          mix1_ = HALF<RealT>;
        }
        qlo1_ = Qmin1_ / SMAXFROM_;
        if (VCLimit1_ > ZERO<RealT>)
        {
          qlo1_ = -VCLimit1_;
        }
        qhi1_ = Qmax1_ / SMAXFROM_;
        if (VCLimit1_ > ZERO<RealT>)
        {
          qhi1_ = VCLimit1_;
        }
        if (ACMODETO_)
        {
          ac2_on_ = ONE<RealT>;
        }
        if (ToMinLoss_ > ToALoss_)
        {
          min2_on_ = ONE<RealT>;
        }
        if (PWFTO_ == ZERO<RealT>)
        {
          q2_on_ = ONE<RealT>;
        }
        if (PWFTO_ == ONE<RealT>)
        {
          p2_on_ = ONE<RealT>;
        }
        mix2_ = PWFTO_;
        if (q2_on_ + p2_on_ > ZERO<RealT>)
        {
          mix2_ = HALF<RealT>;
        }
        qlo2_ = Qmin2_ / SMAXTO_;
        if (VCLimit2_ > ZERO<RealT>)
        {
          qlo2_ = -VCLimit2_;
        }
        qhi2_ = Qmax2_ / SMAXTO_;
        if (VCLimit2_ > ZERO<RealT>)
        {
          qhi2_ = VCLimit2_;
        }
        tvolt_ = TIME_CONSTANT_MINIMUM<RealT>;
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
