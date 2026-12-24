/**
 * @file Ieeeg1pidImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEEEG1PID governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pid.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/IEEEG1PID/Ieeeg1pidData.hpp>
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
       * @brief Construct a IEEEG1PID governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieeeg1pid<scalar_type, index_type>::Ieeeg1pid(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieeeg1pidInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieeeg1pid<scalar_type, index_type>::~Ieeeg1pid()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::allocate()
      {
        const auto PMECH   = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECHLP);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Ieeeg1pidExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieeeg1pidSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }
        if (auto port = ports_.out.template get<Ieeeg1pidSignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &(this->getVariableIndex(static_cast<IdxT>(PMECHLP))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEEEG1PID configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeeg1pid<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeeg1pid");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Kp_ > ZERO<RealT> || Ki_ > ZERO<RealT>, "Kp or Ki must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Pmin_ <= Pmax_, "Pmin must not exceed Pmax");
        checks.check(Pthrot_ > ZERO<RealT>, "Pthrot must be positive");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(klp_ > ZERO<RealT> || !ports_.out.template get<Ieeeg1pidSignalOutputs::pmechlp>().connected(), "K2 + K4 + K6 + K8 must be positive when pmechlp is assigned");
        checks.check(dbL_ <= ZERO<RealT> && ZERO<RealT> <= dbH_, "dbL must not be positive and dbH must not be negative");
        checks.check(ports_.out.template get<Ieeeg1pidSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<Ieeeg1pidSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Ieeeg1pidSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeeg1pidSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeeg1pidSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Ieeeg1pidSignalInputs::peleclp>("peleclp");
        check_attached_signal.template operator()<Ieeeg1pidSignalInputs::pref>("pref");
        check_attached_signal.template operator()<Ieeeg1pidSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::initialize()
      {
        const auto XDR     = static_cast<size_t>(Ieeeg1pidInternalVariables::XDR);
        const auto XI      = static_cast<size_t>(Ieeeg1pidInternalVariables::XI);
        const auto XD      = static_cast<size_t>(Ieeeg1pidInternalVariables::XD);
        const auto PV      = static_cast<size_t>(Ieeeg1pidInternalVariables::PV);
        const auto P5      = static_cast<size_t>(Ieeeg1pidInternalVariables::P5);
        const auto P6      = static_cast<size_t>(Ieeeg1pidInternalVariables::P6);
        const auto P7      = static_cast<size_t>(Ieeeg1pidInternalVariables::P7);
        const auto P8      = static_cast<size_t>(Ieeeg1pidInternalVariables::P8);
        const auto PMECH   = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECHLP);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieeeg1pid: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech   = static_cast<RealT>(y[PMECH]);
        const RealT pmechlp = static_cast<RealT>(y[PMECHLP]);

        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::peleclp>())
        {
          peleclp_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega   = static_cast<RealT>(omega_set_);
        const RealT pelec   = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT peleclp = this->toComponentBase(static_cast<RealT>(peleclp_set_));
        const RealT paux    = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(pmechlp) && std::isfinite(omega) && std::isfinite(pelec) && std::isfinite(peleclp) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Ieeeg1pid: initial values must be finite\n";
          return 1;
        }

        const RealT php = this->toComponentBase(pmech) + losshp_;
        const RealT plp = this->toComponentBase(pmechlp) + losslp_;
        const RealT p5  = php + plp;

        ret = p5 > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieeeg1pid: initial turbine power must be positive\n";
          return 1;
        }

        khinit_ = php / (khp_ * p5);
        klinit_ = ZERO<RealT>;
        if (klp_ > ZERO<RealT>)
        {
          klinit_ = plp / (klp_ * p5);
        }

        ret = klp_ > ZERO<RealT> || plp == ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieeeg1pid: K2 + K4 + K6 + K8 must be positive for a low-pressure power\n";
          return 1;
        }

        const RealT p6 = p5;
        const RealT p7 = p5;
        const RealT p8 = p5;
        const RealT pv = p5 / Pthrot_;

        ret = pv >= Pmin_ && pv <= Pmax_;
        if (!ret)
        {
          Log::error() << "Ieeeg1pid: initial valve opening is outside the limits\n";
          return 1;
        }

        const RealT ucv = pv + Tcv_ * inverseClamp(ZERO<RealT>, Uc_, Uo_);
        RealT       xi  = ucv;
        RealT       err = ZERO<RealT>;
        if (Ki_ == ZERO<RealT>)
        {
          xi  = ZERO<RealT>;
          err = ucv / Kp_;
        }
        const RealT xd  = err;
        const RealT xdr = Droop_ * (pelec + peleclp);
        const RealT wdb = Math::deadband2(kw_ * omega, kw_ * dbL_, kw_ * dbH_) / kw_;

        y[XDR] = xdr;
        y[XI]  = xi;
        y[XD]  = xd;
        y[PV]  = pv;
        y[P5]  = p5;
        y[P6]  = p6;
        y[P7]  = p7;
        y[P8]  = p8;

        pref_set_ = this->toSystemBase(err + xdr + wdb - paux);
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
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
      int Ieeeg1pid<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XDR = static_cast<size_t>(Ieeeg1pidInternalVariables::XDR);
        const auto XI  = static_cast<size_t>(Ieeeg1pidInternalVariables::XI);
        const auto XD  = static_cast<size_t>(Ieeeg1pidInternalVariables::XD);
        const auto PV  = static_cast<size_t>(Ieeeg1pidInternalVariables::PV);
        const auto P5  = static_cast<size_t>(Ieeeg1pidInternalVariables::P5);
        const auto P6  = static_cast<size_t>(Ieeeg1pidInternalVariables::P6);
        const auto P7  = static_cast<size_t>(Ieeeg1pidInternalVariables::P7);
        const auto P8  = static_cast<size_t>(Ieeeg1pidInternalVariables::P8);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XDR] = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        tag_[PV]  = true;
        tag_[P5]  = true;
        tag_[P6]  = true;
        tag_[P7]  = true;
        tag_[P8]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Ieeeg1pidExternalVariables::OMEGA);
        const auto PELEC   = static_cast<size_t>(Ieeeg1pidExternalVariables::PELEC);
        const auto PELECLP = static_cast<size_t>(Ieeeg1pidExternalVariables::PELECLP);
        const auto PREF    = static_cast<size_t>(Ieeeg1pidExternalVariables::PREF);
        const auto PAUX    = static_cast<size_t>(Ieeeg1pidExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::peleclp>())
        {
          ws_indices_[PELECLP] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieeeg1pid<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Ieeeg1pidExternalVariables::OMEGA);
        const auto PELEC   = static_cast<size_t>(Ieeeg1pidExternalVariables::PELEC);
        const auto PELECLP = static_cast<size_t>(Ieeeg1pidExternalVariables::PELECLP);
        const auto PREF    = static_cast<size_t>(Ieeeg1pidExternalVariables::PREF);
        const auto PAUX    = static_cast<size_t>(Ieeeg1pidExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA]   = omega_set_;
        ws[PELEC]   = pelec_set_;
        ws[PELECLP] = peleclp_set_;
        ws[PREF]    = pref_set_;
        ws[PAUX]    = paux_set_;

        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::peleclp>())
        {
          ws[PELECLP] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieeeg1pidSignalInputs::paux>())
        {
          ws[PAUX] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeeg1pid<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieeeg1pid<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XDR     = static_cast<size_t>(Ieeeg1pidInternalVariables::XDR);
        const auto XI      = static_cast<size_t>(Ieeeg1pidInternalVariables::XI);
        const auto XD      = static_cast<size_t>(Ieeeg1pidInternalVariables::XD);
        const auto PV      = static_cast<size_t>(Ieeeg1pidInternalVariables::PV);
        const auto P5      = static_cast<size_t>(Ieeeg1pidInternalVariables::P5);
        const auto P6      = static_cast<size_t>(Ieeeg1pidInternalVariables::P6);
        const auto P7      = static_cast<size_t>(Ieeeg1pidInternalVariables::P7);
        const auto P8      = static_cast<size_t>(Ieeeg1pidInternalVariables::P8);
        const auto PMECH   = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(Ieeeg1pidInternalVariables::PMECHLP);

        const auto OMEGA   = static_cast<size_t>(Ieeeg1pidExternalVariables::OMEGA);
        const auto PELEC   = static_cast<size_t>(Ieeeg1pidExternalVariables::PELEC);
        const auto PELECLP = static_cast<size_t>(Ieeeg1pidExternalVariables::PELECLP);
        const auto PREF    = static_cast<size_t>(Ieeeg1pidExternalVariables::PREF);
        const auto PAUX    = static_cast<size_t>(Ieeeg1pidExternalVariables::PAUX);

        const ScalarT xdr     = y[XDR];
        const ScalarT xi      = y[XI];
        const ScalarT xd      = y[XD];
        const ScalarT pv      = y[PV];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT p8      = y[P8];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT xdr_dot = yp[XDR];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT pv_dot  = yp[PV];
        const ScalarT p5_dot  = yp[P5];
        const ScalarT p6_dot  = yp[P6];
        const ScalarT p7_dot  = yp[P7];
        const ScalarT p8_dot  = yp[P8];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT pelec   = this->toComponentBase(ws[PELEC]);
        const ScalarT peleclp = this->toComponentBase(ws[PELECLP]);
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT paux    = this->toComponentBase(ws[PAUX]);

        const ScalarT wdb = Math::deadband2(kw_ * omega, kw_ * dbL_, kw_ * dbH_) / kw_;
        const ScalarT err = pref + paux - xdr - wdb;
        const ScalarT ucv = Kp_ * err + xi + Kd_ / Td_ * (err - xd);

        f[XDR]     = -xdr_dot + (Droop_ * (pelec + peleclp) - xdr) / Tdc_;
        f[XI]      = -xi_dot + limitIntegral(xi, Ki_ * err, pv);
        f[XD]      = -xd_dot + (err - xd) / Td_;
        f[PV]      = -pv_dot + Math::antiwindup(pv, Math::clamp((ucv - pv) / Tcv_, Uc_, Uo_), Pmin_, Pmax_);
        f[P5]      = -p5_dot + (Pthrot_ * pv - p5) / Tb_;
        f[P6]      = -p6_dot + (p5 - p6) / Trh_;
        f[P7]      = -p7_dot + (p6 - p7) / Tco_;
        f[P8]      = -p8_dot + (p7 - p8) / Trhd_;
        f[PMECH]   = -this->toComponentBase(pmech) + khinit_ * (K1_ * p5 + K3_ * p6 + K5_ * p7 + K7_ * p8) - losshp_;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + klinit_ * (K2_ * p5 + K4_ * p6 + K6_ * p7 + K8_ * p8) - losslp_;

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
      typename Ieeeg1pid<scalar_type, index_type>::RealT Ieeeg1pid<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Limit the controller integrator while the valve is at its limit
       *
       * @param[in] x Integrator state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] valve Valve opening.
       * @return Limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Ieeeg1pid<scalar_type, index_type>::limitIntegral(ScalarT x, ScalarT f, ScalarT valve) const
      {
        const ScalarT high   = Math::above(x, Pmax_ + Dlim_) * Math::above(valve, Pmax_);
        const ScalarT low    = Math::below(x, Pmin_ - Dlim_) * Math::below(valve, Pmin_);
        const ScalarT rising = Math::sigmoid(f);
        return (ONE<RealT> - high * rising - low * (ONE<RealT> - rising)) * f;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeeg1pid");

        Droop_   = reader.readNonNegative(Params::Droop).value_or(Droop_);
        Tdc_     = reader.readNonNegative(Params::Tdc).value_or(Tdc_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kd_      = reader.readNonNegative(Params::Kd).value_or(Kd_);
        Td_      = reader.readNonNegative(Params::Td).value_or(Td_);
        Tcv_     = reader.readNonNegative(Params::Tcv).value_or(Tcv_);
        Uo_      = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_      = reader.readReal(Params::Uc).value_or(Uc_);
        Pmax_    = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_    = reader.readReal(Params::Pmin).value_or(Pmin_);
        Pthrot_  = reader.readReal(Params::Pthrot).value_or(Pthrot_);
        Tb_      = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K1_      = reader.readReal(Params::K1).value_or(K1_);
        K2_      = reader.readReal(Params::K2).value_or(K2_);
        Trh_     = reader.readNonNegative(Params::Trh).value_or(Trh_);
        K3_      = reader.readReal(Params::K3).value_or(K3_);
        K4_      = reader.readReal(Params::K4).value_or(K4_);
        Tco_     = reader.readNonNegative(Params::Tco).value_or(Tco_);
        K5_      = reader.readReal(Params::K5).value_or(K5_);
        K6_      = reader.readReal(Params::K6).value_or(K6_);
        Trhd_    = reader.readNonNegative(Params::Trhd).value_or(Trhd_);
        K7_      = reader.readReal(Params::K7).value_or(K7_);
        K8_      = reader.readReal(Params::K8).value_or(K8_);
        Plosshp_ = reader.readNonNegative(Params::Plosshp).value_or(Plosshp_);
        Plosslp_ = reader.readNonNegative(Params::Plosslp).value_or(Plosslp_);
        MBaseH_  = reader.readNonNegative(Params::MBaseH).value_or(MBaseH_);
        MBaseL_  = reader.readNonNegative(Params::MBaseL).value_or(MBaseL_);
        Dlim_    = reader.readNonNegative(Params::Dlim).value_or(Dlim_);
        dbH_     = reader.readReal(Params::dbH).value_or(dbH_);
        dbL_     = reader.readReal(Params::dbL).value_or(dbL_);
        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1pidInternalVariables::PMECH)]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1pidInternalVariables::PMECHLP)]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1pidInternalVariables::PV)]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[static_cast<size_t>(Ieeeg1pidInternalVariables::XI)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeeg1pid: Tdc, Td, Tcv, Tb, Trh, Tco, and Trhd below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeeg1pid<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tdc_ < TIME_CONSTANT_MINIMUM || Td_ < TIME_CONSTANT_MINIMUM || Tcv_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Trh_ < TIME_CONSTANT_MINIMUM || Tco_ < TIME_CONSTANT_MINIMUM || Trhd_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tdc_  = std::max(Tdc_, TIME_CONSTANT_MINIMUM);
        Td_   = std::max(Td_, TIME_CONSTANT_MINIMUM);
        Tcv_  = std::max(Tcv_, TIME_CONSTANT_MINIMUM);
        Tb_   = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Trh_  = std::max(Trh_, TIME_CONSTANT_MINIMUM);
        Tco_  = std::max(Tco_, TIME_CONSTANT_MINIMUM);
        Trhd_ = std::max(Trhd_, TIME_CONSTANT_MINIMUM);

        kw_     = std::max(Kp_, ONE<RealT>);
        khp_    = K1_ + K3_ + K5_ + K7_;
        klp_    = K2_ + K4_ + K6_ + K8_;
        losshp_ = Plosshp_ * MBaseH_ * static_cast<RealT>(1.0e6) / va_component_base_;
        losslp_ = Plosslp_ * MBaseL_ * static_cast<RealT>(1.0e6) / va_component_base_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
