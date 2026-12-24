/**
 * @file GastwdairImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GASTWDAIR governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWDAIR/Gastwdair.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/GASTWDAIR/GastwdairData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a GASTWDAIR governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gastwdair<scalar_type, index_type>::Gastwdair(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<GastwdairInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Gastwdair<scalar_type, index_type>::~Gastwdair()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(GastwdairInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<GastwdairExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<GastwdairSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the GASTWDAIR configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gastwdair<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gastwdair");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp or Ki must be positive");
        checks.check(Kdroop_ == ZERO<RealT> || ports_.in.template get<GastwdairSignalInputs::pelec>().connected(), "pelec signal is required when Kdroop is nonzero");
        checks.check(T_ == ZERO<RealT> && Ecr_ == ZERO<RealT> && Etd_ == ZERO<RealT>, "transport delays T, Ecr and Etd are not supported");
        checks.check(MinLimit_ < MaxLimit_, "MinLimit must be less than MaxLimit");
        checks.check(K3_ > ZERO<RealT> && A_ > ZERO<RealT> && Bf2_ > ZERO<RealT>, "K3, A and Bf2 must be positive");
        checks.check(C_ + Kf_ > ZERO<RealT>, "C or Kf must be positive");
        checks.check(TauT_ > ZERO<RealT> && T5_ > ZERO<RealT>, "TauT and T5 must be positive");
        checks.check(ports_.out.template get<GastwdairSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        auto check_attached_signal = [&]<GastwdairSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<GastwdairSignalInputs::speed>("speed");
        check_attached_signal.template operator()<GastwdairSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<GastwdairSignalInputs::wref>("wref");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::initialize()
      {
        const auto XE    = static_cast<size_t>(GastwdairInternalVariables::XE);
        const auto XV    = static_cast<size_t>(GastwdairInternalVariables::XV);
        const auto WF    = static_cast<size_t>(GastwdairInternalVariables::WF);
        const auto XRS   = static_cast<size_t>(GastwdairInternalVariables::XRS);
        const auto TEX   = static_cast<size_t>(GastwdairInternalVariables::TEX);
        const auto XTC   = static_cast<size_t>(GastwdairInternalVariables::XTC);
        const auto WF2   = static_cast<size_t>(GastwdairInternalVariables::WF2);
        const auto XI    = static_cast<size_t>(GastwdairInternalVariables::XI);
        const auto XD    = static_cast<size_t>(GastwdairInternalVariables::XD);
        const auto VCE   = static_cast<size_t>(GastwdairInternalVariables::VCE);
        const auto PMECH = static_cast<size_t>(GastwdairInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Gastwdair: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<GastwdairSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<GastwdairSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Gastwdair: initial values must be finite\n";
          return 1;
        }

        const RealT wf2   = (this->toComponentBase(pmech) / (ONE<RealT> + omega) - Af2_ + Cf2_ * omega) / Bf2_;
        const RealT wf    = wf2;
        const RealT xv    = wf;
        const RealT vce   = ((C_ / A_ + Kf_) * wf - K6_) / (K3_ * (ONE<RealT> + omega));
        const RealT xrs   = Tr_ - Af1_ * (ONE<RealT> - wf) - Bf1_ * omega - tair_;
        const RealT tex   = (K4_ + K5_) * xrs;
        const RealT xtc   = vce;
        const RealT vtemp = xtc + T5_ / TauT_ * (Tc_ - tex);

        ret = vce < vtemp;
        if (!ret)
        {
          Log::error() << "Gastwdair: temperature control is active at initialization\n";
          return 1;
        }

        const RealT vlim = inverseMin(vce, vtemp, ONE<RealT>);

        ret = vlim > MinLimit_ && vlim < MaxLimit_;
        if (!ret)
        {
          Log::error() << "Gastwdair: initial fuel demand is outside the limits\n";
          return 1;
        }

        const RealT vgov = inverseClamp(vlim, MinLimit_, MaxLimit_);
        RealT       err  = ZERO<RealT>;
        if (Ki_ == ZERO<RealT>)
        {
          err = vgov / Kp_;
        }
        const RealT xi = vgov - Kp_ * err;
        const RealT xd = err;
        const RealT xe = Kdroop_ * pelec;

        y[XE]  = xe;
        y[XV]  = xv;
        y[WF]  = wf;
        y[XRS] = xrs;
        y[TEX] = tex;
        y[XTC] = xtc;
        y[WF2] = wf2;
        y[XI]  = xi;
        y[XD]  = xd;
        y[VCE] = vce;

        wref_set_ = err + omega + xe;
        if (auto port = ports_.in.template get<GastwdairSignalInputs::wref>())
        {
          port.writeValue(wref_set_);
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
      int Gastwdair<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE  = static_cast<size_t>(GastwdairInternalVariables::XE);
        const auto XV  = static_cast<size_t>(GastwdairInternalVariables::XV);
        const auto WF  = static_cast<size_t>(GastwdairInternalVariables::WF);
        const auto XRS = static_cast<size_t>(GastwdairInternalVariables::XRS);
        const auto TEX = static_cast<size_t>(GastwdairInternalVariables::TEX);
        const auto XTC = static_cast<size_t>(GastwdairInternalVariables::XTC);
        const auto WF2 = static_cast<size_t>(GastwdairInternalVariables::WF2);
        const auto XI  = static_cast<size_t>(GastwdairInternalVariables::XI);
        const auto XD  = static_cast<size_t>(GastwdairInternalVariables::XD);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
        tag_[XV]  = true;
        tag_[WF]  = true;
        tag_[XRS] = true;
        tag_[TEX] = true;
        tag_[XTC] = true;
        tag_[WF2] = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(GastwdairExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(GastwdairExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(GastwdairExternalVariables::WREF);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<GastwdairSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<GastwdairSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<GastwdairSignalInputs::wref>())
        {
          ws_indices_[WREF] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Gastwdair<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(GastwdairExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(GastwdairExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(GastwdairExternalVariables::WREF);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;
        ws[WREF]  = wref_set_;

        if (auto port = ports_.in.template get<GastwdairSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<GastwdairSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<GastwdairSignalInputs::wref>())
        {
          ws[WREF] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Gastwdair<scalar_type, index_type>::getMonitor() const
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
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Gastwdair<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XE    = static_cast<size_t>(GastwdairInternalVariables::XE);
        const auto XV    = static_cast<size_t>(GastwdairInternalVariables::XV);
        const auto WF    = static_cast<size_t>(GastwdairInternalVariables::WF);
        const auto XRS   = static_cast<size_t>(GastwdairInternalVariables::XRS);
        const auto TEX   = static_cast<size_t>(GastwdairInternalVariables::TEX);
        const auto XTC   = static_cast<size_t>(GastwdairInternalVariables::XTC);
        const auto WF2   = static_cast<size_t>(GastwdairInternalVariables::WF2);
        const auto XI    = static_cast<size_t>(GastwdairInternalVariables::XI);
        const auto XD    = static_cast<size_t>(GastwdairInternalVariables::XD);
        const auto VCE   = static_cast<size_t>(GastwdairInternalVariables::VCE);
        const auto PMECH = static_cast<size_t>(GastwdairInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(GastwdairExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(GastwdairExternalVariables::PELEC);
        const auto WREF  = static_cast<size_t>(GastwdairExternalVariables::WREF);

        const ScalarT xe    = y[XE];
        const ScalarT xv    = y[XV];
        const ScalarT wf    = y[WF];
        const ScalarT xrs   = y[XRS];
        const ScalarT tex   = y[TEX];
        const ScalarT xtc   = y[XTC];
        const ScalarT wf2   = y[WF2];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT vce   = y[VCE];
        const ScalarT pmech = y[PMECH];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT xv_dot  = yp[XV];
        const ScalarT wf_dot  = yp[WF];
        const ScalarT xrs_dot = yp[XRS];
        const ScalarT tex_dot = yp[TEX];
        const ScalarT xtc_dot = yp[XTC];
        const ScalarT wf2_dot = yp[WF2];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT wref  = ws[WREF];

        const ScalarT err   = wref - omega - xe;
        const ScalarT dg    = Kd_ / TIME_CONSTANT_MINIMUM * (err - xd);
        const ScalarT vgov  = Kp_ * err + xi + dg;
        const ScalarT f1    = Tr_ - Af1_ * (ONE<RealT> - wf) - Bf1_ * omega - tair_;
        const ScalarT vtemp = xtc + T5_ / TauT_ * (Tc_ - tex);
        const ScalarT fuel  = K3_ * (ONE<RealT> + omega) * vce + K6_;

        f[XE]    = -xe_dot + (Kdroop_ * pelec - xe) / Td_;
        f[XV]    = -xv_dot + (A_ * (fuel - Kf_ * wf) - C_ * xv) / B_;
        f[WF]    = -wf_dot + (xv - wf) / TauF_;
        f[XRS]   = -xrs_dot + (f1 - xrs) / T3_;
        f[TEX]   = -tex_dot + (K4_ * f1 + K5_ * xrs - tex) / T4_;
        f[XTC]   = -xtc_dot + (vce - xtc) / T5_;
        f[WF2]   = -wf2_dot + (wf - wf2) / Tcd_;
        f[XI]    = -xi_dot + Math::antiwindup(vgov, Ki_ * err, MinLimit_, MaxLimit_);
        f[XD]    = -xd_dot + (err - xd) / TIME_CONSTANT_MINIMUM;
        f[VCE]   = -vce + Math::min(Math::clamp(vgov, MinLimit_, MaxLimit_), vtemp);
        f[PMECH] = -this->toComponentBase(pmech) + (ONE<RealT> + omega) * (Af2_ + Bf2_ * wf2 - Cf2_ * omega);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth ramp on its positive range
       *
       * Used only by initialize().
       *
       * @param[in] value Positive smooth-ramp output.
       * @return Input whose smooth-ramp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Gastwdair<scalar_type, index_type>::RealT Gastwdair<scalar_type, index_type>::inverseRamp(RealT value) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + std::log(-std::expm1(-mu * value)) / mu;
      }

      /**
       * @brief Invert the smooth low-value gate
       *
       * Used only by initialize().
       *
       * @param[in] value Gate output, below @p other when the gate is on.
       * @param[in] other Second gate input.
       * @param[in] on Gate mask.
       * @return First gate input.
       */
      template <typename scalar_type, typename index_type>
      typename Gastwdair<scalar_type, index_type>::RealT Gastwdair<scalar_type, index_type>::inverseMin(RealT value, RealT other, RealT on) const
      {
        if (on == ZERO<RealT>)
        {
          return value;
        }
        return other - inverseRamp(other - value);
      }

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
      typename Gastwdair<scalar_type, index_type>::RealT Gastwdair<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Gastwdair<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Gastwdair");

        Kdroop_ = reader.readNonNegative(Params::Kdroop).value_or(Kdroop_);
        Kp_     = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_     = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kd_     = reader.readNonNegative(Params::Kd).value_or(Kd_);
        Etd_    = reader.readReal(Params::Etd).value_or(Etd_);
        Tcd_    = reader.readNonNegative(Params::Tcd).value_or(Tcd_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        T_          = reader.readReal(Params::T).value_or(T_);
        MaxLimit_   = reader.readReal(Params::MaxLimit).value_or(MaxLimit_);
        MinLimit_   = reader.readReal(Params::MinLimit).value_or(MinLimit_);
        Ecr_        = reader.readReal(Params::Ecr).value_or(Ecr_);
        K3_         = reader.readReal(Params::K3).value_or(K3_);
        A_          = reader.readReal(Params::A).value_or(A_);
        B_          = reader.readNonNegative(Params::B).value_or(B_);
        C_          = reader.readNonNegative(Params::C).value_or(C_);
        TauF_       = reader.readNonNegative(Params::TauF).value_or(TauF_);
        Kf_         = reader.readNonNegative(Params::Kf).value_or(Kf_);
        K5_         = reader.readNonNegative(Params::K5).value_or(K5_);
        K4_         = reader.readNonNegative(Params::K4).value_or(K4_);
        T3_         = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_         = reader.readNonNegative(Params::T4).value_or(T4_);
        TauT_       = reader.readReal(Params::TauT).value_or(TauT_);
        T5_         = reader.readReal(Params::T5).value_or(T5_);
        Af1_        = reader.readReal(Params::Af1).value_or(Af1_);
        Bf1_        = reader.readReal(Params::Bf1).value_or(Bf1_);
        Af2_        = reader.readReal(Params::Af2).value_or(Af2_);
        Bf2_        = reader.readReal(Params::Bf2).value_or(Bf2_);
        Cf2_        = reader.readReal(Params::Cf2).value_or(Cf2_);
        Tr_         = reader.readReal(Params::Tr).value_or(Tr_);
        K6_         = reader.readReal(Params::K6).value_or(K6_);
        Tc_         = reader.readReal(Params::Tc).value_or(Tc_);
        Td_         = reader.readNonNegative(Params::Td).value_or(Td_);
        Cf1_        = reader.readReal(Params::Cf1).value_or(Cf1_);
        AirTemp_    = reader.readReal(Params::AirTemp).value_or(AirTemp_);
        AirTempNom_ = reader.readReal(Params::AirTempNom).value_or(AirTempNom_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gastwdair<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(GastwdairInternalVariables::PMECH)]; });
        monitor_->set(Variable::fueldemand, [this]
                      { return y_.getData()[static_cast<size_t>(GastwdairInternalVariables::VCE)]; });
        monitor_->set(Variable::fuel, [this]
                      { return y_.getData()[static_cast<size_t>(GastwdairInternalVariables::WF)]; });
        monitor_->set(Variable::temperature, [this]
                      { return y_.getData()[static_cast<size_t>(GastwdairInternalVariables::TEX)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Gastwdair<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Gastwdair: Tcd, B, TauF, T3, T4, and Td below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gastwdair<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tcd_ < TIME_CONSTANT_MINIMUM || B_ < TIME_CONSTANT_MINIMUM || TauF_ < TIME_CONSTANT_MINIMUM || T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tcd_  = std::max(Tcd_, TIME_CONSTANT_MINIMUM);
        B_    = std::max(B_, TIME_CONSTANT_MINIMUM);
        TauF_ = std::max(TauF_, TIME_CONSTANT_MINIMUM);
        T3_   = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_   = std::max(T4_, TIME_CONSTANT_MINIMUM);
        Td_   = std::max(Td_, TIME_CONSTANT_MINIMUM);

        tair_ = Cf1_ * (AirTempNom_ - AirTemp_);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
