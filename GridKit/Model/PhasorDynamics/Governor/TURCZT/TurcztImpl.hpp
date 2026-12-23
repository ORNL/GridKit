/**
 * @file TurcztImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TURCZT governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/Turczt.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TURCZT/TurcztData.hpp>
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
       * @brief Construct a TURCZT governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Turczt<scalar_type, index_type>::Turczt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<TurcztInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Turczt<scalar_type, index_type>::~Turczt()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::allocate()
      {
        const auto PMECH = static_cast<size_t>(TurcztInternalVariables::PMECH);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<TurcztExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<TurcztSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the TURCZT configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Turczt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Turczt");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(fMin_ < fMax_, "fMin must be less than fMax");
        checks.check(KM_ > ZERO<RealT>, "KM must be positive");
        checks.check(ki_ > ZERO<RealT> || KP_ > ZERO<RealT>, "KP must be positive when TI is zero");
        checks.check(NTmin_ < NTmax_, "NTmin must be less than NTmax");
        checks.check(Gmin_ < Gmax_, "Gmin must be less than Gmax");
        checks.check(Vmin_ < ZERO<RealT> && ZERO<RealT> < Vmax_, "Vmin must be negative and Vmax positive");
        checks.check(KKOR_ == ZERO<RealT> || ports_.in.template get<TurcztSignalInputs::freq>().connected(), "freq signal is required when KKOR is nonzero");
        checks.check(ports_.out.template get<TurcztSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.in.template get<TurcztSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<TurcztSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<TurcztSignalInputs::speed>("speed");
        check_attached_signal.template operator()<TurcztSignalInputs::freq>("freq");
        check_attached_signal.template operator()<TurcztSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<TurcztSignalInputs::pref>("pref");
        check_attached_signal.template operator()<TurcztSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::initialize()
      {
        const auto PMEAS = static_cast<size_t>(TurcztInternalVariables::PMEAS);
        const auto XNT   = static_cast<size_t>(TurcztInternalVariables::XNT);
        const auto XEHP  = static_cast<size_t>(TurcztInternalVariables::XEHP);
        const auto GATE  = static_cast<size_t>(TurcztInternalVariables::GATE);
        const auto XHP   = static_cast<size_t>(TurcztInternalVariables::XHP);
        const auto XW    = static_cast<size_t>(TurcztInternalVariables::XW);
        const auto XR    = static_cast<size_t>(TurcztInternalVariables::XR);
        const auto PMECH = static_cast<size_t>(TurcztInternalVariables::PMECH);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Turczt: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech = static_cast<RealT>(y[PMECH]);

        if (auto port = ports_.in.template get<TurcztSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<TurcztSignalInputs::freq>())
        {
          freq_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<TurcztSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<TurcztSignalInputs::paux>())
        {
          paux_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT freq  = static_cast<RealT>(freq_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));
        const RealT paux  = this->toComponentBase(static_cast<RealT>(paux_set_));

        ret = std::isfinite(pmech) && std::isfinite(omega) && std::isfinite(freq) && std::isfinite(pelec) && std::isfinite(paux);
        if (!ret)
        {
          Log::error() << "Turczt: initial values must be finite\n";
          return 1;
        }

        const RealT gate = KM_ * this->toComponentBase(pmech);

        ret = gate >= Gmin_ && gate <= Gmax_;
        if (!ret)
        {
          Log::error() << "Turczt: initial valve opening is outside the limits\n";
          return 1;
        }

        const RealT xhp      = gate;
        const RealT xw       = gate;
        const RealT xr       = gate;
        const RealT pstat    = Math::deadband2(KSTAT_ * omega, -KSTAT_ * SDEAD_, KSTAT_ * SDEAD_);
        const RealT xehp     = gate + pstat + TV_ * inverseClamp(ZERO<RealT>, Vmin_, Vmax_);
        RealT       integral = xehp;
        RealT       ep       = ZERO<RealT>;
        if (ki_ == ZERO<RealT>)
        {
          integral = ZERO<RealT>;
          ep       = xehp / KP_;
        }

        ret = ki_ == ZERO<RealT> || (integral >= NTmin_ && integral <= NTmax_);
        if (!ret)
        {
          Log::error() << "Turczt: initial power controller integral is outside the limits\n";
          return 1;
        }

        const RealT xnt   = integral;
        const RealT pmeas = pelec;
        const RealT pfreq = Math::clamp(Math::deadband2(KKOR_ * (freq - ONE<RealT>), -KKOR_ * fDEAD_, KKOR_ * fDEAD_), KKOR_ * fMin_, KKOR_ * fMax_);

        y[PMEAS] = pmeas;
        y[XNT]   = xnt;
        y[XEHP]  = xehp;
        y[GATE]  = gate;
        y[XHP]   = xhp;
        y[XW]    = xw;
        y[XR]    = xr;

        pref_set_ = this->toSystemBase(ep + pfreq + KM_ * pmeas - paux);
        if (auto port = ports_.in.template get<TurcztSignalInputs::pref>())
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
      int Turczt<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PMEAS = static_cast<size_t>(TurcztInternalVariables::PMEAS);
        const auto XNT   = static_cast<size_t>(TurcztInternalVariables::XNT);
        const auto XEHP  = static_cast<size_t>(TurcztInternalVariables::XEHP);
        const auto GATE  = static_cast<size_t>(TurcztInternalVariables::GATE);
        const auto XHP   = static_cast<size_t>(TurcztInternalVariables::XHP);
        const auto XW    = static_cast<size_t>(TurcztInternalVariables::XW);
        const auto XR    = static_cast<size_t>(TurcztInternalVariables::XR);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PMEAS] = true;
        tag_[XNT]   = true;
        tag_[XEHP]  = true;
        tag_[GATE]  = true;
        tag_[XHP]   = true;
        tag_[XW]    = true;
        tag_[XR]    = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(TurcztExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(TurcztExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(TurcztExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(TurcztExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(TurcztExternalVariables::PAUX);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<TurcztSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::freq>())
        {
          ws_indices_[FREQ] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::paux>())
        {
          ws_indices_[PAUX] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Turczt<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(TurcztExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(TurcztExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(TurcztExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(TurcztExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(TurcztExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[FREQ]  = freq_set_;
        ws[PELEC] = pelec_set_;
        ws[PREF]  = pref_set_;
        ws[PAUX]  = paux_set_;

        if (auto port = ports_.in.template get<TurcztSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::freq>())
        {
          ws[FREQ] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<TurcztSignalInputs::paux>())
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
      const Model::VariableMonitorBase* Turczt<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Turczt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PMEAS = static_cast<size_t>(TurcztInternalVariables::PMEAS);
        const auto XNT   = static_cast<size_t>(TurcztInternalVariables::XNT);
        const auto XEHP  = static_cast<size_t>(TurcztInternalVariables::XEHP);
        const auto GATE  = static_cast<size_t>(TurcztInternalVariables::GATE);
        const auto XHP   = static_cast<size_t>(TurcztInternalVariables::XHP);
        const auto XW    = static_cast<size_t>(TurcztInternalVariables::XW);
        const auto XR    = static_cast<size_t>(TurcztInternalVariables::XR);
        const auto PMECH = static_cast<size_t>(TurcztInternalVariables::PMECH);

        const auto OMEGA = static_cast<size_t>(TurcztExternalVariables::OMEGA);
        const auto FREQ  = static_cast<size_t>(TurcztExternalVariables::FREQ);
        const auto PELEC = static_cast<size_t>(TurcztExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(TurcztExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(TurcztExternalVariables::PAUX);

        const ScalarT pmeas = y[PMEAS];
        const ScalarT xnt   = y[XNT];
        const ScalarT xehp  = y[XEHP];
        const ScalarT gate  = y[GATE];
        const ScalarT xhp   = y[XHP];
        const ScalarT xw    = y[XW];
        const ScalarT xr    = y[XR];
        const ScalarT pmech = y[PMECH];

        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xnt_dot   = yp[XNT];
        const ScalarT xehp_dot  = yp[XEHP];
        const ScalarT gate_dot  = yp[GATE];
        const ScalarT xhp_dot   = yp[XHP];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xr_dot    = yp[XR];

        const ScalarT omega = ws[OMEGA];
        const ScalarT freq  = ws[FREQ];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT pfreq  = Math::clamp(Math::deadband2(KKOR_ * (freq - ONE<RealT>), -KKOR_ * fDEAD_, KKOR_ * fDEAD_), KKOR_ * fMin_, KKOR_ * fMax_);
        const ScalarT ep     = pref + paux - pfreq - KM_ * pmeas;
        const ScalarT pstat  = Math::deadband2(KSTAT_ * omega, -KSTAT_ * SDEAD_, KSTAT_ * SDEAD_);
        const ScalarT psteam = KHP_ * xhp + (ONE<RealT> - KHP_) * xr;
        const ScalarT phydro = static_cast<RealT>(3.0) * xw - TWO<RealT> * gate;

        f[PMEAS] = -pmeas_dot + (pelec - pmeas) / TC_;
        f[XNT]   = -xnt_dot + Math::antiwindup(xnt, ki_ * ep, NTmin_, NTmax_);
        f[XEHP]  = -xehp_dot + (KP_ * ep + xnt - xehp) / TEHP_;
        f[GATE]  = -gate_dot + Math::antiwindup(gate, Math::clamp((xehp - pstat - gate) / TV_, Vmin_, Vmax_), Gmin_, Gmax_);
        f[XHP]   = -xhp_dot + (gate - xhp) / THP_;
        f[XW]    = -xw_dot + TWO<RealT> * (gate - xw) / TW_;
        f[XR]    = -xr_dot + (xhp - xr) / TR_;
        f[PMECH] = -this->toComponentBase(pmech) + (phydro + steam_on_ * (psteam - phydro)) / KM_;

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
      typename Turczt<scalar_type, index_type>::RealT Turczt<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Turczt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Turczt");

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        SWITCH_ = reader.readBool(Params::SWITCH).value_or(SWITCH_);
        fDEAD_  = reader.readNonNegative(Params::fDEAD).value_or(fDEAD_);
        fMin_   = reader.readReal(Params::fMin).value_or(fMin_);
        fMax_   = reader.readReal(Params::fMax).value_or(fMax_);
        KKOR_   = reader.readNonNegative(Params::KKOR).value_or(KKOR_);
        KM_     = reader.readReal(Params::KM).value_or(KM_);
        KP_     = reader.readNonNegative(Params::KP).value_or(KP_);
        SDEAD_  = reader.readNonNegative(Params::SDEAD).value_or(SDEAD_);
        KSTAT_  = reader.readNonNegative(Params::KSTAT).value_or(KSTAT_);
        KHP_    = reader.readReal(Params::KHP).value_or(KHP_);
        TC_     = reader.readNonNegative(Params::TC).value_or(TC_);
        TI_     = reader.readNonNegative(Params::TI).value_or(TI_);
        TEHP_   = reader.readNonNegative(Params::TEHP).value_or(TEHP_);
        TV_     = reader.readNonNegative(Params::TV).value_or(TV_);
        THP_    = reader.readNonNegative(Params::THP).value_or(THP_);
        TR_     = reader.readNonNegative(Params::TR).value_or(TR_);
        TW_     = reader.readNonNegative(Params::TW).value_or(TW_);
        NTmax_  = reader.readReal(Params::NTmax).value_or(NTmax_);
        NTmin_  = reader.readReal(Params::NTmin).value_or(NTmin_);
        Gmax_   = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_   = reader.readReal(Params::Gmin).value_or(Gmin_);
        Vmin_   = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_   = reader.readReal(Params::Vmax).value_or(Vmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Turczt<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[static_cast<size_t>(TurcztInternalVariables::PMECH)]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[static_cast<size_t>(TurcztInternalVariables::GATE)]; });
        monitor_->set(Variable::integral, [this]
                      { return y_.getData()[static_cast<size_t>(TurcztInternalVariables::XNT)]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[static_cast<size_t>(TurcztInternalVariables::PMEAS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Turczt<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Turczt: TC, TEHP, TV, THP, TR, and TW below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Turczt<scalar_type, index_type>::setDerivedParameters()
      {
        if (TC_ < TIME_CONSTANT_MINIMUM || TEHP_ < TIME_CONSTANT_MINIMUM || TV_ < TIME_CONSTANT_MINIMUM || THP_ < TIME_CONSTANT_MINIMUM || TR_ < TIME_CONSTANT_MINIMUM || TW_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        TC_   = std::max(TC_, TIME_CONSTANT_MINIMUM);
        TEHP_ = std::max(TEHP_, TIME_CONSTANT_MINIMUM);
        TV_   = std::max(TV_, TIME_CONSTANT_MINIMUM);
        THP_  = std::max(THP_, TIME_CONSTANT_MINIMUM);
        TR_   = std::max(TR_, TIME_CONSTANT_MINIMUM);
        TW_   = std::max(TW_, TIME_CONSTANT_MINIMUM);

        if (SWITCH_)
        {
          steam_on_ = ONE<RealT>;
        }
        if (TI_ > ZERO<RealT>)
        {
          ki_ = ONE<RealT> / TI_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
