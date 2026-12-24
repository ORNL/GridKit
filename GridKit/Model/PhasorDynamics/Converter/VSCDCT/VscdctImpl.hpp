/**
 * @file VscdctImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VSCDCT VSC DC line model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/Vscdct.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VSCDCT/VscdctData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<VscdctInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Vscdct<scalar_type, index_type>::~Vscdct()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(4);
        wb_.setToZero();
        wb_indices_.assign(4, INVALID_INDEX<IdxT>);
        h_.resize(4);
        h_.setToZero();
        h_indices_.assign(4, INVALID_INDEX<IdxT>);

        const auto signal_size = Utilities::enum_size<VscdctExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the VSCDCT configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vscdct<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vscdct");

        bus_ports_.verify(checks);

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

        auto check_attached_signal = [&]<VscdctSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<VscdctSignalInputs::pref>("pref");
        check_attached_signal.template operator()<VscdctSignalInputs::vqref1>("vqref1");
        check_attached_signal.template operator()<VscdctSignalInputs::vqref2>("vqref2");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the terminal currents
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::initialize()
      {
        const auto PDES1  = static_cast<size_t>(VscdctInternalVariables::PDES1);
        const auto XQ1    = static_cast<size_t>(VscdctInternalVariables::XQ1);
        const auto VM1    = static_cast<size_t>(VscdctInternalVariables::VM1);
        const auto PDES2  = static_cast<size_t>(VscdctInternalVariables::PDES2);
        const auto XQ2    = static_cast<size_t>(VscdctInternalVariables::XQ2);
        const auto VM2    = static_cast<size_t>(VscdctInternalVariables::VM2);
        const auto VTR1   = static_cast<size_t>(VscdctInternalVariables::VTR1);
        const auto VTR2   = static_cast<size_t>(VscdctInternalVariables::VTR2);
        const auto VTI1   = static_cast<size_t>(VscdctInternalVariables::VTI1);
        const auto VTI2   = static_cast<size_t>(VscdctInternalVariables::VTI2);
        const auto PDCORD = static_cast<size_t>(VscdctInternalVariables::PDCORD);
        const auto PDCLIM = static_cast<size_t>(VscdctInternalVariables::PDCLIM);
        const auto PLIN   = static_cast<size_t>(VscdctInternalVariables::PLIN);
        const auto IDC    = static_cast<size_t>(VscdctInternalVariables::IDC);
        const auto PV     = static_cast<size_t>(VscdctInternalVariables::PV);
        const auto ILT    = static_cast<size_t>(VscdctInternalVariables::ILT);
        const auto PLT    = static_cast<size_t>(VscdctInternalVariables::PLT);
        const auto Q1     = static_cast<size_t>(VscdctInternalVariables::Q1);
        const auto UQ1    = static_cast<size_t>(VscdctInternalVariables::UQ1);
        const auto IPD1   = static_cast<size_t>(VscdctInternalVariables::IPD1);
        const auto IQD1   = static_cast<size_t>(VscdctInternalVariables::IQD1);
        const auto ICIR1  = static_cast<size_t>(VscdctInternalVariables::ICIR1);
        const auto LAM1   = static_cast<size_t>(VscdctInternalVariables::LAM1);
        const auto IPO1   = static_cast<size_t>(VscdctInternalVariables::IPO1);
        const auto IQO1   = static_cast<size_t>(VscdctInternalVariables::IQO1);
        const auto IQX1   = static_cast<size_t>(VscdctInternalVariables::IQX1);
        const auto Q2     = static_cast<size_t>(VscdctInternalVariables::Q2);
        const auto UQ2    = static_cast<size_t>(VscdctInternalVariables::UQ2);
        const auto IPD2   = static_cast<size_t>(VscdctInternalVariables::IPD2);
        const auto IQD2   = static_cast<size_t>(VscdctInternalVariables::IQD2);
        const auto ICIR2  = static_cast<size_t>(VscdctInternalVariables::ICIR2);
        const auto LAM2   = static_cast<size_t>(VscdctInternalVariables::LAM2);
        const auto IPO2   = static_cast<size_t>(VscdctInternalVariables::IPO2);
        const auto IQO2   = static_cast<size_t>(VscdctInternalVariables::IQO2);
        const auto IQX2   = static_cast<size_t>(VscdctInternalVariables::IQX2);
        const auto IR1    = static_cast<size_t>(VscdctInternalVariables::IR1);
        const auto II1    = static_cast<size_t>(VscdctInternalVariables::II1);
        const auto IR2    = static_cast<size_t>(VscdctInternalVariables::IR2);
        const auto II2    = static_cast<size_t>(VscdctInternalVariables::II2);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Vscdct: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT vr1 = static_cast<RealT>(Vr1());
        const RealT vi1 = static_cast<RealT>(Vi1());
        const RealT vr2 = static_cast<RealT>(Vr2());
        const RealT vi2 = static_cast<RealT>(Vi2());
        const RealT ir1 = ir1_;
        const RealT ii1 = ii1_;
        const RealT ir2 = ir2_;
        const RealT ii2 = ii2_;
        const RealT ec1 = std::sqrt(vr1 * vr1 + vi1 * vi1);
        const RealT ec2 = std::sqrt(vr2 * vr2 + vi2 * vi2);

        ret = std::isfinite(vr1) && std::isfinite(vi1) && std::isfinite(vr2) && std::isfinite(vi2) && std::isfinite(ir1) && std::isfinite(ii1) && std::isfinite(ir2) && std::isfinite(ii2);
        if (!ret)
        {
          Log::error() << "Vscdct: initial terminal values must be finite\n";
          return 1;
        }

        ret = ec1 > ZERO<RealT> && ec2 > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Vscdct: initial bus voltages must be nonzero\n";
          return 1;
        }
        const RealT vt1        = std::sqrt(std::sqrt(ec1 * ec1 * ec1 * ec1 + static_cast<RealT>(1.0e-8)));
        const RealT p1         = vt1 * vt1 / (ec1 * ec1) * this->toComponentBase(vr1 * ir1 + vi1 * ii1);
        const RealT q1         = vt1 * vt1 / (ec1 * ec1) * this->toComponentBase(vi1 * ir1 - vr1 * ii1);
        const RealT vt2        = std::sqrt(std::sqrt(ec2 * ec2 * ec2 * ec2 + static_cast<RealT>(1.0e-8)));
        const RealT p2         = vt2 * vt2 / (ec2 * ec2) * this->toComponentBase(vr2 * ir2 + vi2 * ii2) / ks_;
        const RealT q2         = vt2 * vt2 / (ec2 * ec2) * this->toComponentBase(vi2 * ir2 - vr2 * ii2) / ks_;
        const auto  squareRoot = [](RealT x)
        {
          return static_cast<RealT>(sqrtramp(static_cast<ScalarT>(x)));
        };
        const auto lossOf = [](RealT current, RealT fixed, RealT slope, RealT minimum, RealT on)
        {
          return static_cast<RealT>(converterLoss(static_cast<ScalarT>(current), fixed, slope, minimum, on));
        };
        const RealT sending = from_on_ * ks_ * p2 + (ONE<RealT> - from_on_) * p1;
        const RealT power   = from_on_ * p1 + (ONE<RealT> - from_on_) * ks_ * p2;
        const RealT milli   = static_cast<RealT>(1.0e-3);
        const RealT fixed   = milli * (from_on_ * FromALoss_ + (ONE<RealT> - from_on_) * ToALoss_);
        const RealT slope   = from_on_ * FromBLoss_ + (ONE<RealT> - from_on_) * ToBLoss_;
        const RealT minimum = milli * (from_on_ * FromMinLoss_ + (ONE<RealT> - from_on_) * ToMinLoss_);
        const RealT line    = dir_ * lineCurrent(power * SMAXFROM_, fixed, slope, minimum);

        ret = std::isfinite(line);
        if (!ret)
        {
          Log::error() << "Vscdct: initial active power is beyond the maximum power transfer of the DC line\n";
          return 1;
        }

        const RealT loss1    = std::max(milli * FromALoss_ + FromBLoss_ * std::abs(line), milli * FromMinLoss_);
        const RealT loss2    = std::max(milli * ToALoss_ + ToBLoss_ * std::abs(line), milli * ToMinLoss_);
        const RealT expected = -power - (loss1 + loss2 + RDC_ * line * line) / SMAXFROM_;
        ret                  = std::abs(sending - expected) <= static_cast<RealT>(1.0e-4);
        if (!ret)
        {
          Log::error() << "Vscdct: initial active power of the voltage-controlling end must be " << expected * SMAXFROM_ << " MW after the losses, not " << sending * SMAXFROM_ << " MW\n";
          return 1;
        }

        ret = ec1 < Vcmx1_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial voltage of bus 1 must be below Vcmx1\n";
          return 1;
        }

        const RealT vm1  = ec1;
        const RealT vtr1 = vr1;
        const RealT vti1 = vi1;
        const RealT iqx1 = Vcmx1_ - ec1 - inverseRamp(Vcmx1_ - ec1);
        const RealT ipo1 = p1 / vt1;
        const RealT iqo1 = q1 / vt1 + iqx1;

        ret = ipo1 * ipo1 + iqo1 * iqo1 < Iacmax1_ * Iacmax1_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial current of the From converter must be below Iacmax1\n";
          return 1;
        }

        RealT ipd1  = ipo1;
        RealT iqd1  = iqo1;
        RealT icir1 = Iacmax1_;
        RealT lam1  = ZERO<RealT>;
        RealT miss1 = ONE<RealT>;
        for (int n = 0; n < 500; ++n)
        {
          const RealT over1  = ipd1 * ipd1 + iqd1 * iqd1 - Iacmax1_ * Iacmax1_;
          const RealT aq1    = (ONE<RealT> - mix1_) * (ONE<RealT> - mix1_) * ipd1 * ipd1 + mix1_ * mix1_ * iqd1 * iqd1 + static_cast<RealT>(1.0e-9);
          const RealT bq1    = (ONE<RealT> - mix1_) * ipd1 * ipd1 + mix1_ * iqd1 * iqd1;
          const RealT root1  = Math::sigmoid(bq1 * bq1 / aq1 - over1);
          icir1              = squareRoot((Iacmax1_ - q1_on_ * iqd1 - p1_on_ * ipd1) * (Iacmax1_ + q1_on_ * iqd1 + p1_on_ * ipd1));
          lam1               = -Math::ramp(over1) / (bq1 + squareRoot(bq1 * bq1 - aq1 * Math::ramp(over1)) + static_cast<RealT>(1.0e-9));
          const RealT dp     = ipo1 - (q1_on_ * (Math::ramp(ipd1 + icir1) - Math::ramp(ipd1 - icir1) - icir1) + p1_on_ * Math::clamp(ipd1, -Iacmax1_, Iacmax1_) + (ONE<RealT> - q1_on_ - p1_on_) * (root1 * (ONE<RealT> + (ONE<RealT> - mix1_) * lam1) * ipd1 + (ONE<RealT> - root1) * Iacmax1_ * ipd1 / std::sqrt(ipd1 * ipd1 + static_cast<RealT>(1.0e-12))));
          const RealT dq     = iqo1 - (q1_on_ * Math::clamp(iqd1, -Iacmax1_, Iacmax1_) + p1_on_ * (Math::ramp(iqd1 + icir1) - Math::ramp(iqd1 - icir1) - icir1) + (ONE<RealT> - q1_on_ - p1_on_) * root1 * (ONE<RealT> + mix1_ * lam1) * iqd1);
          ipd1              += dp;
          iqd1              += dq;
          miss1              = std::abs(dp) + std::abs(dq);
        }

        ret = miss1 < static_cast<RealT>(1.0e-12);
        if (!ret)
        {
          Log::error() << "Vscdct: initial current of the From converter is too close to Iacmax1\n";
          return 1;
        }

        const RealT pdes1 = ipd1 * vt1;

        ret = iqd1 * vt1 > qlo1_ && iqd1 * vt1 < qhi1_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial reactive power of the From converter must be between its limits\n";
          return 1;
        }

        const RealT qraw1 = inverseClamp(iqd1 * vt1, qlo1_, qhi1_);
        const RealT uq1   = Kt1_ * (qraw1 - iqd1 * vt1) + Ktp1_ * (iqd1 - iqo1);
        const RealT xq1   = qraw1 - uq1;

        ret = ec2 < Vcmx2_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial voltage of bus 2 must be below Vcmx2\n";
          return 1;
        }

        const RealT vm2  = ec2;
        const RealT vtr2 = vr2;
        const RealT vti2 = vi2;
        const RealT iqx2 = Vcmx2_ - ec2 - inverseRamp(Vcmx2_ - ec2);
        const RealT ipo2 = p2 / vt2;
        const RealT iqo2 = q2 / vt2 + iqx2;

        ret = ipo2 * ipo2 + iqo2 * iqo2 < Iacmax2_ * Iacmax2_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial current of the To converter must be below Iacmax2\n";
          return 1;
        }

        RealT ipd2  = ipo2;
        RealT iqd2  = iqo2;
        RealT icir2 = Iacmax2_;
        RealT lam2  = ZERO<RealT>;
        RealT miss2 = ONE<RealT>;
        for (int n = 0; n < 500; ++n)
        {
          const RealT over2  = ipd2 * ipd2 + iqd2 * iqd2 - Iacmax2_ * Iacmax2_;
          const RealT aq2    = (ONE<RealT> - mix2_) * (ONE<RealT> - mix2_) * ipd2 * ipd2 + mix2_ * mix2_ * iqd2 * iqd2 + static_cast<RealT>(1.0e-9);
          const RealT bq2    = (ONE<RealT> - mix2_) * ipd2 * ipd2 + mix2_ * iqd2 * iqd2;
          const RealT root2  = Math::sigmoid(bq2 * bq2 / aq2 - over2);
          icir2              = squareRoot((Iacmax2_ - q2_on_ * iqd2 - p2_on_ * ipd2) * (Iacmax2_ + q2_on_ * iqd2 + p2_on_ * ipd2));
          lam2               = -Math::ramp(over2) / (bq2 + squareRoot(bq2 * bq2 - aq2 * Math::ramp(over2)) + static_cast<RealT>(1.0e-9));
          const RealT dp     = ipo2 - (q2_on_ * (Math::ramp(ipd2 + icir2) - Math::ramp(ipd2 - icir2) - icir2) + p2_on_ * Math::clamp(ipd2, -Iacmax2_, Iacmax2_) + (ONE<RealT> - q2_on_ - p2_on_) * (root2 * (ONE<RealT> + (ONE<RealT> - mix2_) * lam2) * ipd2 + (ONE<RealT> - root2) * Iacmax2_ * ipd2 / std::sqrt(ipd2 * ipd2 + static_cast<RealT>(1.0e-12))));
          const RealT dq     = iqo2 - (q2_on_ * Math::clamp(iqd2, -Iacmax2_, Iacmax2_) + p2_on_ * (Math::ramp(iqd2 + icir2) - Math::ramp(iqd2 - icir2) - icir2) + (ONE<RealT> - q2_on_ - p2_on_) * root2 * (ONE<RealT> + mix2_ * lam2) * iqd2);
          ipd2              += dp;
          iqd2              += dq;
          miss2              = std::abs(dp) + std::abs(dq);
        }

        ret = miss2 < static_cast<RealT>(1.0e-12);
        if (!ret)
        {
          Log::error() << "Vscdct: initial current of the To converter is too close to Iacmax2\n";
          return 1;
        }

        const RealT pdes2 = ipd2 * vt2;

        ret = iqd2 * vt2 > qlo2_ && iqd2 * vt2 < qhi2_;
        if (!ret)
        {
          Log::error() << "Vscdct: initial reactive power of the To converter must be between its limits\n";
          return 1;
        }

        const RealT qraw2  = inverseClamp(iqd2 * vt2, qlo2_, qhi2_);
        const RealT uq2    = Kt2_ * (qraw2 - iqd2 * vt2) + Ktp2_ * (iqd2 - iqo2);
        const RealT xq2    = qraw2 - uq2;
        const RealT pdcord = from_on_ * pdes1 + (ONE<RealT> - from_on_) * ks_ * pdes2;
        RealT       idc    = line;
        for (int n = 0; n < 50; ++n)
        {
          idc -= (-pdcord + vmw_ * idc - rmw_ * idc * idc - (from_on_ * lossOf(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_) + (ONE<RealT> - from_on_) * lossOf(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_)) / SMAXFROM_) / (vmw_ - TWO<RealT> * rmw_ * idc);
        }
        const RealT pv    = from_on_ * ks_ * pdes2 + (ONE<RealT> - from_on_) * pdes1;
        dpv_              = pv + vmw_ * idc + (from_on_ * lossOf(idc, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_) + (ONE<RealT> - from_on_) * lossOf(idc, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_)) / SMAXFROM_;
        const RealT full1 = Math::sigmoid(std::sqrt((ONE<RealT> - p1_on_) * iqd1 * iqd1 + ipd1 * ipd1 + static_cast<RealT>(1.0e-12)) - Iacmax1_);
        const RealT lim1  = vt1 * ipo1;
        const RealT full2 = Math::sigmoid(std::sqrt((ONE<RealT> - p2_on_) * iqd2 * iqd2 + ipd2 * ipd2 + static_cast<RealT>(1.0e-12)) - Iacmax2_);
        const RealT lim2  = ks_ * vt2 * ipo2;
        const RealT fullp = from_on_ * full1 + (ONE<RealT> - from_on_) * full2;
        const RealT fullv = from_on_ * full2 + (ONE<RealT> - from_on_) * full1;
        const RealT limp  = from_on_ * lim1 + (ONE<RealT> - from_on_) * lim2;
        const RealT limv  = from_on_ * lim2 + (ONE<RealT> - from_on_) * lim1;
        RealT       ilt   = idc;
        for (int n = 0; n < 50; ++n)
        {
          ilt -= (-(-limv + dpv_ - vmw_ * ilt - (from_on_ * lossOf(ilt, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_) + (ONE<RealT> - from_on_) * lossOf(ilt, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_)) / SMAXFROM_)) / (vmw_);
        }
        const RealT plt   = vmw_ * ilt - rmw_ * ilt * ilt - (from_on_ * lossOf(ilt, static_cast<RealT>(1.0e-3) * FromALoss_, FromBLoss_, static_cast<RealT>(1.0e-3) * FromMinLoss_, min1_on_) + (ONE<RealT> - from_on_) * lossOf(ilt, static_cast<RealT>(1.0e-3) * ToALoss_, ToBLoss_, static_cast<RealT>(1.0e-3) * ToMinLoss_, min2_on_)) / SMAXFROM_;
        const RealT both  = Math::sigmoid(std::sqrt(plt * plt + static_cast<RealT>(1.0e-12)) - std::sqrt(limp * limp + static_cast<RealT>(1.0e-12)));
        RealT       pmain = pdcord;
        RealT       plin  = pdcord;
        for (int n = 0; n < 200; ++n)
        {
          plin                = (ONE<RealT> - fullp) * (ONE<RealT> - fullv) * pmain + fullp * (ONE<RealT> - fullv) * limp + (ONE<RealT> - fullp) * fullv * plt + fullp * fullv * (both * limp + (ONE<RealT> - both) * plt);
          const RealT minabs  = Math::sigmoid(std::abs(plin) - std::abs(pmain));
          pmain              += pdcord - (minabs * pmain + (ONE<RealT> - minabs) * plin);
        }
        const RealT pdclim = plin;

        y[PDES1]  = pdes1;
        y[XQ1]    = xq1;
        y[VM1]    = vm1;
        y[PDES2]  = pdes2;
        y[XQ2]    = xq2;
        y[VM2]    = vm2;
        y[VTR1]   = vtr1;
        y[VTR2]   = vtr2;
        y[VTI1]   = vti1;
        y[VTI2]   = vti2;
        y[PDCORD] = pdcord;
        y[PDCLIM] = pdclim;
        y[PLIN]   = plin;
        y[IDC]    = idc;
        y[PV]     = pv;
        y[ILT]    = ilt;
        y[PLT]    = plt;
        y[Q1]     = q1;
        y[UQ1]    = uq1;
        y[IPD1]   = ipd1;
        y[IQD1]   = iqd1;
        y[ICIR1]  = icir1;
        y[LAM1]   = lam1;
        y[IPO1]   = ipo1;
        y[IQO1]   = iqo1;
        y[IQX1]   = iqx1;
        y[Q2]     = q2;
        y[UQ2]    = uq2;
        y[IPD2]   = ipd2;
        y[IQD2]   = iqd2;
        y[ICIR2]  = icir2;
        y[LAM2]   = lam2;
        y[IPO2]   = ipo2;
        y[IQO2]   = iqo2;
        y[IQX2]   = iqx2;
        y[IR1]    = ir1;
        y[II1]    = ii1;
        y[IR2]    = ir2;
        y[II2]    = ii2;

        pref_set_ = this->toSystemBase(pmain);
        if (auto port = ports_.in.template get<VscdctSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        vqref1_set_ = (ac1_on_ * (vm1 + Droop1_ * q1) + (ONE<RealT> - ac1_on_) * q1 + uq1 / Kp1_) / (ac1_on_ + (ONE<RealT> - ac1_on_) * this->toComponentBase(ONE<RealT>));
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref1>())
        {
          port.writeValue(vqref1_set_);
        }
        vqref2_set_ = (ac2_on_ * (vm2 + Droop2_ * q2) + (ONE<RealT> - ac2_on_) * q2 + uq2 / Kp2_) / (ac2_on_ + (ONE<RealT> - ac2_on_) * this->toComponentBase(ONE<RealT>) / ks_);
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref2>())
        {
          port.writeValue(vqref2_set_);
        }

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
        const auto PDES1  = static_cast<size_t>(VscdctInternalVariables::PDES1);
        const auto XQ1    = static_cast<size_t>(VscdctInternalVariables::XQ1);
        const auto VM1    = static_cast<size_t>(VscdctInternalVariables::VM1);
        const auto PDES2  = static_cast<size_t>(VscdctInternalVariables::PDES2);
        const auto XQ2    = static_cast<size_t>(VscdctInternalVariables::XQ2);
        const auto VM2    = static_cast<size_t>(VscdctInternalVariables::VM2);
        const auto VTR1   = static_cast<size_t>(VscdctInternalVariables::VTR1);
        const auto VTR2   = static_cast<size_t>(VscdctInternalVariables::VTR2);
        const auto VTI1   = static_cast<size_t>(VscdctInternalVariables::VTI1);
        const auto VTI2   = static_cast<size_t>(VscdctInternalVariables::VTI2);
        const auto PDCORD = static_cast<size_t>(VscdctInternalVariables::PDCORD);
        const auto PDCLIM = static_cast<size_t>(VscdctInternalVariables::PDCLIM);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PDES1]  = true;
        tag_[XQ1]    = true;
        tag_[VM1]    = true;
        tag_[PDES2]  = true;
        tag_[XQ2]    = true;
        tag_[VM2]    = true;
        tag_[VTR1]   = true;
        tag_[VTR2]   = true;
        tag_[VTI1]   = true;
        tag_[VTI2]   = true;
        tag_[PDCORD] = true;
        tag_[PDCLIM] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::setSignalIndices()
      {
        const auto PREF   = static_cast<size_t>(VscdctExternalVariables::PREF);
        const auto VQREF1 = static_cast<size_t>(VscdctExternalVariables::VQREF1);
        const auto VQREF2 = static_cast<size_t>(VscdctExternalVariables::VQREF2);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<VscdctSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref1>())
        {
          ws_indices_[VQREF1] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref2>())
        {
          ws_indices_[VQREF2] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Vscdct<scalar_type, index_type>::evaluateResidual()
      {
        const auto PREF   = static_cast<size_t>(VscdctExternalVariables::PREF);
        const auto VQREF1 = static_cast<size_t>(VscdctExternalVariables::VQREF1);
        const auto VQREF2 = static_cast<size_t>(VscdctExternalVariables::VQREF2);

        auto* ws = ws_.getData();

        ws[PREF]   = pref_set_;
        ws[VQREF1] = vqref1_set_;
        ws[VQREF2] = vqref2_set_;

        if (auto port = ports_.in.template get<VscdctSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref1>())
        {
          ws[VQREF1] = port.readSignal();
        }
        if (auto port = ports_.in.template get<VscdctSignalInputs::vqref2>())
        {
          ws[VQREF2] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr1();
        wb[1]    = Vi1();
        wb[2]    = Vr2();
        wb[3]    = Vi2();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir1() += h[0];
        Ii1() += h[1];
        Ir2() += h[2];
        Ii2() += h[3];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus1>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus2>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Vscdct<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Voltage components of both terminal buses.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vscdct<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto PDES1  = static_cast<size_t>(VscdctInternalVariables::PDES1);
        const auto XQ1    = static_cast<size_t>(VscdctInternalVariables::XQ1);
        const auto VM1    = static_cast<size_t>(VscdctInternalVariables::VM1);
        const auto PDES2  = static_cast<size_t>(VscdctInternalVariables::PDES2);
        const auto XQ2    = static_cast<size_t>(VscdctInternalVariables::XQ2);
        const auto VM2    = static_cast<size_t>(VscdctInternalVariables::VM2);
        const auto VTR1   = static_cast<size_t>(VscdctInternalVariables::VTR1);
        const auto VTR2   = static_cast<size_t>(VscdctInternalVariables::VTR2);
        const auto VTI1   = static_cast<size_t>(VscdctInternalVariables::VTI1);
        const auto VTI2   = static_cast<size_t>(VscdctInternalVariables::VTI2);
        const auto PDCORD = static_cast<size_t>(VscdctInternalVariables::PDCORD);
        const auto PDCLIM = static_cast<size_t>(VscdctInternalVariables::PDCLIM);
        const auto PLIN   = static_cast<size_t>(VscdctInternalVariables::PLIN);
        const auto IDC    = static_cast<size_t>(VscdctInternalVariables::IDC);
        const auto PV     = static_cast<size_t>(VscdctInternalVariables::PV);
        const auto ILT    = static_cast<size_t>(VscdctInternalVariables::ILT);
        const auto PLT    = static_cast<size_t>(VscdctInternalVariables::PLT);
        const auto Q1     = static_cast<size_t>(VscdctInternalVariables::Q1);
        const auto UQ1    = static_cast<size_t>(VscdctInternalVariables::UQ1);
        const auto IPD1   = static_cast<size_t>(VscdctInternalVariables::IPD1);
        const auto IQD1   = static_cast<size_t>(VscdctInternalVariables::IQD1);
        const auto ICIR1  = static_cast<size_t>(VscdctInternalVariables::ICIR1);
        const auto LAM1   = static_cast<size_t>(VscdctInternalVariables::LAM1);
        const auto IPO1   = static_cast<size_t>(VscdctInternalVariables::IPO1);
        const auto IQO1   = static_cast<size_t>(VscdctInternalVariables::IQO1);
        const auto IQX1   = static_cast<size_t>(VscdctInternalVariables::IQX1);
        const auto Q2     = static_cast<size_t>(VscdctInternalVariables::Q2);
        const auto UQ2    = static_cast<size_t>(VscdctInternalVariables::UQ2);
        const auto IPD2   = static_cast<size_t>(VscdctInternalVariables::IPD2);
        const auto IQD2   = static_cast<size_t>(VscdctInternalVariables::IQD2);
        const auto ICIR2  = static_cast<size_t>(VscdctInternalVariables::ICIR2);
        const auto LAM2   = static_cast<size_t>(VscdctInternalVariables::LAM2);
        const auto IPO2   = static_cast<size_t>(VscdctInternalVariables::IPO2);
        const auto IQO2   = static_cast<size_t>(VscdctInternalVariables::IQO2);
        const auto IQX2   = static_cast<size_t>(VscdctInternalVariables::IQX2);
        const auto IR1    = static_cast<size_t>(VscdctInternalVariables::IR1);
        const auto II1    = static_cast<size_t>(VscdctInternalVariables::II1);
        const auto IR2    = static_cast<size_t>(VscdctInternalVariables::IR2);
        const auto II2    = static_cast<size_t>(VscdctInternalVariables::II2);

        const auto PREF   = static_cast<size_t>(VscdctExternalVariables::PREF);
        const auto VQREF1 = static_cast<size_t>(VscdctExternalVariables::VQREF1);
        const auto VQREF2 = static_cast<size_t>(VscdctExternalVariables::VQREF2);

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
        const ScalarT ir1    = y[IR1];
        const ScalarT ii1    = y[II1];
        const ScalarT ir2    = y[IR2];
        const ScalarT ii2    = y[II2];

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

        const ScalarT pref   = this->toComponentBase(ws[PREF]);
        const ScalarT vqref1 = ws[VQREF1];
        const ScalarT vqref2 = ws[VQREF2];

        const ScalarT vr1    = wb[0];
        const ScalarT vi1    = wb[1];
        const ScalarT vr2    = wb[2];
        const ScalarT vi2    = wb[3];
        const ScalarT ec1    = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT ec2    = std::sqrt(wb[2] * wb[2] + wb[3] * wb[3]);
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
        f[IPO1]   = -ipo1 + q1_on_ * clampMoving(ipd1, -icir1, icir1) + p1_on_ * Math::clamp(ipd1, -Iacmax1_, Iacmax1_) + (ONE<RealT> - q1_on_ - p1_on_) * (root1 * (ONE<RealT> + (ONE<RealT> - mix1_) * lam1) * ipd1 + (ONE<RealT> - root1) * Iacmax1_ * ipd1 / std::sqrt(ipd1 * ipd1 + static_cast<RealT>(1.0e-12)));
        f[IQO1]   = -iqo1 + q1_on_ * Math::clamp(iqd1, -Iacmax1_, Iacmax1_) + p1_on_ * clampMoving(iqd1, -icir1, icir1) + (ONE<RealT> - q1_on_ - p1_on_) * root1 * (ONE<RealT> + mix1_ * lam1) * iqd1;
        f[IQX1]   = -Math::min(iqx1, Vcmx1_ - ec1);
        f[Q2]     = -q2 + vt2 * (iqo2 - iqx2);
        f[UQ2]    = -uq2 + Kp2_ * ((ac2_on_ + (ONE<RealT> - ac2_on_) * this->toComponentBase(ONE<RealT>) / ks_) * vqref2 - (ac2_on_ * (vm2 + Droop2_ * q2) + (ONE<RealT> - ac2_on_) * q2));
        f[IPD2]   = -ipd2 + pdes2 / vt2;
        f[IQD2]   = -iqd2 + Math::clamp(uq2 + xq2, qlo2_, qhi2_) / vt2;
        f[ICIR2]  = -icir2 + sqrtramp((Iacmax2_ - q2_on_ * iqd2 - p2_on_ * ipd2) * (Iacmax2_ + q2_on_ * iqd2 + p2_on_ * ipd2));
        f[LAM2]   = -lam2 - Math::ramp(over2) / (bq2 + sqrtramp(bq2 * bq2 - aq2 * Math::ramp(over2)) + static_cast<RealT>(1.0e-9));
        f[IPO2]   = -ipo2 + q2_on_ * clampMoving(ipd2, -icir2, icir2) + p2_on_ * Math::clamp(ipd2, -Iacmax2_, Iacmax2_) + (ONE<RealT> - q2_on_ - p2_on_) * (root2 * (ONE<RealT> + (ONE<RealT> - mix2_) * lam2) * ipd2 + (ONE<RealT> - root2) * Iacmax2_ * ipd2 / std::sqrt(ipd2 * ipd2 + static_cast<RealT>(1.0e-12)));
        f[IQO2]   = -iqo2 + q2_on_ * Math::clamp(iqd2, -Iacmax2_, Iacmax2_) + p2_on_ * clampMoving(iqd2, -icir2, icir2) + (ONE<RealT> - q2_on_ - p2_on_) * root2 * (ONE<RealT> + mix2_ * lam2) * iqd2;
        f[IQX2]   = -Math::min(iqx2, Vcmx2_ - ec2);
        f[IR1]    = -this->toComponentBase(ir1) + (ipo1 * vtr1 + (iqo1 - iqx1) * vti1) / vt1;
        f[II1]    = -this->toComponentBase(ii1) + (ipo1 * vti1 - (iqo1 - iqx1) * vtr1) / vt1;
        f[IR2]    = -this->toComponentBase(ir2) / ks_ + (ipo2 * vtr2 + (iqo2 - iqx2) * vti2) / vt2;
        f[II2]    = -this->toComponentBase(ii2) / ks_ + (ipo2 * vti2 - (iqo2 - iqx2) * vtr2) / vt2;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contributions to both buses
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Voltage components of both terminal buses.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Vscdct<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR1 = static_cast<size_t>(VscdctInternalVariables::IR1);
        const auto II1 = static_cast<size_t>(VscdctInternalVariables::II1);
        const auto IR2 = static_cast<size_t>(VscdctInternalVariables::IR2);
        const auto II2 = static_cast<size_t>(VscdctInternalVariables::II2);

        h[0] = y[IR1];
        h[1] = y[II1];
        h[2] = y[IR2];
        h[3] = y[II2];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Vscdct<scalar_type, index_type>::RealT Vscdct<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Vscdct<scalar_type, index_type>::RealT Vscdct<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Smooth clamp between moving limits
       *
       * Math::clamp asserts the order of the limits, which solver iterates can violate at zero current.
       *
       * @param[in] x Argument.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Limited argument.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vscdct<scalar_type, index_type>::clampMoving(ScalarT x, ScalarT lower, ScalarT upper)
      {
        return lower + Math::ramp(x - lower) - Math::ramp(x - upper);
      }

      /**
       * @brief Smooth nonnegative square root
       *
       * Differentiable where the current circle closes.
       *
       * @param[in] x Argument.
       * @return Square root of the positive part of @p x.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Vscdct<scalar_type, index_type>::sqrtramp(ScalarT x)
      {
        const RealT   width  = ONE<RealT> / Math::MU<RealT>;
        const RealT   knee   = static_cast<RealT>(1.0e-6);
        const ScalarT hinged = HALF<RealT> * (x + std::sqrt(x * x + knee * knee));
        return hinged / std::sqrt(hinged + width * width);
      }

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
       * @brief Solve the DC current of an AC power at the power-controlling end
       *
       * Used only by initialize(). The branch of low current and high voltage; not finite beyond the maximum power transfer.
       *
       * @param[in] power AC power into the bus in MW.
       * @param[in] fixed Constant loss in MW.
       * @param[in] slope Loss per current in MW/kA.
       * @param[in] minimum Minimum loss in MW.
       * @return DC current toward the power-controlling end in kA.
       */
      template <typename scalar_type, typename index_type>
      typename Vscdct<scalar_type, index_type>::RealT Vscdct<scalar_type, index_type>::lineCurrent(RealT power, RealT fixed, RealT slope, RealT minimum) const
      {
        const RealT four = static_cast<RealT>(4.0);

        RealT voltage = vset_ - slope;
        if (power < ZERO<RealT>)
        {
          voltage = vset_ + slope;
        }
        RealT current = TWO<RealT> * (power + fixed) / (voltage + std::sqrt(voltage * voltage - four * RDC_ * (power + fixed)));
        if (fixed + slope * std::abs(current) < minimum)
        {
          current = TWO<RealT> * (power + minimum) / (vset_ + std::sqrt(vset_ * vset_ - four * RDC_ * (power + minimum)));
        }
        return current;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vscdct");
        const Model::ParameterReader    reader(data, "Vscdct");

        ir1_         = initial_values.readReal(InitialValue::ir1).value_or(ir1_);
        ii1_         = initial_values.readReal(InitialValue::ii1).value_or(ii1_);
        ir2_         = initial_values.readReal(InitialValue::ir2).value_or(ir2_);
        ii2_         = initial_values.readReal(InitialValue::ii2).value_or(ii2_);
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
                      { return Vr1() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IR1)] + Vi1() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::II1)]; });
        monitor_->set(Variable::q1, [this]
                      { return Vi1() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IR1)] - Vr1() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::II1)]; });
        monitor_->set(Variable::p2, [this]
                      { return Vr2() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IR2)] + Vi2() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::II2)]; });
        monitor_->set(Variable::q2, [this]
                      { return Vi2() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IR2)] - Vr2() * y_.getData()[static_cast<size_t>(VscdctInternalVariables::II2)]; });
        monitor_->set(Variable::idc, [this]
                      { return y_.getData()[static_cast<size_t>(VscdctInternalVariables::IDC)]; });
        monitor_->set(Variable::vdcfrom, [this]
                      { return vset_ + from_on_ * RDC_ * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IDC)]; });
        monitor_->set(Variable::vdcto, [this]
                      { return vset_ - (ONE<RealT> - from_on_) * RDC_ * y_.getData()[static_cast<size_t>(VscdctInternalVariables::IDC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Vscdct: Tpo1, Tacm1, Tac1, Tpo2, Tacm2, Tac2, TpoDCL, and Tpolim below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vscdct<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpo1_ < TIME_CONSTANT_MINIMUM || Tacm1_ < TIME_CONSTANT_MINIMUM || Tac1_ < TIME_CONSTANT_MINIMUM || Tpo2_ < TIME_CONSTANT_MINIMUM || Tacm2_ < TIME_CONSTANT_MINIMUM || Tac2_ < TIME_CONSTANT_MINIMUM || TpoDCL_ < TIME_CONSTANT_MINIMUM || Tpolim_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpo1_   = std::max(Tpo1_, TIME_CONSTANT_MINIMUM);
        Tacm1_  = std::max(Tacm1_, TIME_CONSTANT_MINIMUM);
        Tac1_   = std::max(Tac1_, TIME_CONSTANT_MINIMUM);
        Tpo2_   = std::max(Tpo2_, TIME_CONSTANT_MINIMUM);
        Tacm2_  = std::max(Tacm2_, TIME_CONSTANT_MINIMUM);
        Tac2_   = std::max(Tac2_, TIME_CONSTANT_MINIMUM);
        TpoDCL_ = std::max(TpoDCL_, TIME_CONSTANT_MINIMUM);
        Tpolim_ = std::max(Tpolim_, TIME_CONSTANT_MINIMUM);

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
        tvolt_ = TIME_CONSTANT_MINIMUM;
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Vr1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Vi1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Ir1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Ii1()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus1>()->Ii();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Vr2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Vi2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Ir2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vscdct<scalar_type, index_type>::Ii2()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus2>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
