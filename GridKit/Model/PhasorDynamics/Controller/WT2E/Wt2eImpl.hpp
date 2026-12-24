/**
 * @file Wt2eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT2E rotor-resistance control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E/Wt2e.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/WT2E/Wt2eData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT2E rotor-resistance control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt2e<scalar_type, index_type>::Wt2e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt2eInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt2e<scalar_type, index_type>::~Wt2e()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::allocate()
      {
        const auto REXT = static_cast<size_t>(Wt2eInternalVariables::REXT);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt2eExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt2eSignalOutputs::rext>())
        {
          port.link(&y[REXT], &(this->getVariableIndex(static_cast<IdxT>(REXT))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT2E configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt2e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt2e");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Rmin_ < Rmax_, "Rmin must be less than Rmax");
        checks.check(Power_Ref_1_ <= Power_Ref_2_ && Power_Ref_2_ <= Power_Ref_3_ && Power_Ref_3_ <= Power_Ref_4_ && Power_Ref_4_ <= Power_Ref_5_, "Power_Ref_1 to Power_Ref_5 must not decrease");
        checks.check(Slip_1_ < Slip_2_ && Slip_2_ < Slip_3_ && Slip_3_ < Slip_4_ && Slip_4_ < Slip_5_, "Slip_1 to Slip_5 must be increasing");
        checks.check(ports_.out.template get<Wt2eSignalOutputs::rext>().connected(), "rext output signal must be assigned");
        checks.check(ports_.in.template get<Wt2eSignalInputs::speed>().connected(), "speed input signal must be assigned");
        checks.check(ports_.in.template get<Wt2eSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt2eSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt2eSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Wt2eSignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::initialize()
      {
        const auto XR   = static_cast<size_t>(Wt2eInternalVariables::XR);
        const auto SF   = static_cast<size_t>(Wt2eInternalVariables::SF);
        const auto PF   = static_cast<size_t>(Wt2eInternalVariables::PF);
        const auto ERR  = static_cast<size_t>(Wt2eInternalVariables::ERR);
        const auto REXT = static_cast<size_t>(Wt2eInternalVariables::REXT);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Wt2e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT rext = static_cast<RealT>(y[REXT]);

        if (auto port = ports_.in.template get<Wt2eSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Wt2eSignalInputs::pelec>())
        {
          pelec_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega = static_cast<RealT>(omega_set_);
        const RealT pelec = this->toComponentBase(static_cast<RealT>(pelec_set_));

        ret = std::isfinite(rext) && std::isfinite(omega) && std::isfinite(pelec);
        if (!ret)
        {
          Log::error() << "Wt2e: initial values must be finite\n";
          return 1;
        }

        const RealT sf  = Kw_ * omega;
        const RealT pf  = Kp_ * pelec;
        const RealT err = pf - static_cast<RealT>(powerSlip(static_cast<ScalarT>(sf)));

        ret = std::abs(err) <= static_cast<RealT>(1.0e-5);
        if (!ret)
        {
          Log::error() << "Wt2e: initial power and speed must lie on the power-slip curve\n";
          return 1;
        }

        ret = rext >= Rmin_ && rext <= Rmax_;
        if (!ret)
        {
          Log::error() << "Wt2e: initial external rotor resistance is outside the limits\n";
          return 1;
        }

        const RealT xr = limiterInput((rext - Rmin_) / dR_, ZERO<RealT>, ONE<RealT>) - Kpp_ / dR_ * err;

        y[XR]  = xr;
        y[SF]  = sf;
        y[PF]  = pf;
        y[ERR] = err;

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
      int Wt2e<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XR = static_cast<size_t>(Wt2eInternalVariables::XR);
        const auto SF = static_cast<size_t>(Wt2eInternalVariables::SF);
        const auto PF = static_cast<size_t>(Wt2eInternalVariables::PF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XR] = true;
        tag_[SF] = true;
        tag_[PF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Wt2eExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt2eExternalVariables::PELEC);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Wt2eSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Wt2eSignalInputs::pelec>())
        {
          ws_indices_[PELEC] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt2e<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Wt2eExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt2eExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[OMEGA] = omega_set_;
        ws[PELEC] = pelec_set_;

        if (auto port = ports_.in.template get<Wt2eSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Wt2eSignalInputs::pelec>())
        {
          ws[PELEC] = port.readSignal();
        }

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt2e<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt2e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto XR   = static_cast<size_t>(Wt2eInternalVariables::XR);
        const auto SF   = static_cast<size_t>(Wt2eInternalVariables::SF);
        const auto PF   = static_cast<size_t>(Wt2eInternalVariables::PF);
        const auto ERR  = static_cast<size_t>(Wt2eInternalVariables::ERR);
        const auto REXT = static_cast<size_t>(Wt2eInternalVariables::REXT);

        const auto OMEGA = static_cast<size_t>(Wt2eExternalVariables::OMEGA);
        const auto PELEC = static_cast<size_t>(Wt2eExternalVariables::PELEC);

        const ScalarT xr   = y[XR];
        const ScalarT sf   = y[SF];
        const ScalarT pf   = y[PF];
        const ScalarT err  = y[ERR];
        const ScalarT rext = y[REXT];

        const ScalarT xr_dot = yp[XR];
        const ScalarT sf_dot = yp[SF];
        const ScalarT pf_dot = yp[PF];

        const ScalarT omega = ws[OMEGA];
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT pcurve = powerSlip(sf);

        f[XR]   = -xr_dot + Math::antiwindup(xr, Kip_ / dR_ * err, ZERO<RealT>, ONE<RealT>);
        f[SF]   = -sf_dot + (Kw_ * omega - sf) / Tw_;
        f[PF]   = -pf_dot + (Kp_ * pelec - pf) / Tp_;
        f[ERR]  = -err + pf - pcurve;
        f[REXT] = -rext + Rmin_ + dR_ * Math::clamp(xr + Kpp_ / dR_ * err, ZERO<RealT>, ONE<RealT>);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Invert the smooth clamp on its closed range
       *
       * Used only by initialize(). A value at a limit is inverted a margin inside it.
       *
       * @param[in] value Smooth-clamp output on or between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value within the margin.
       */
      template <typename scalar_type, typename index_type>
      typename Wt2e<scalar_type, index_type>::RealT Wt2e<scalar_type, index_type>::limiterInput(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu     = Math::MU<RealT>;
        const RealT margin = static_cast<RealT>(1.0e-12);
        const RealT above  = std::max(value - lower, margin);
        const RealT below  = std::max(upper - value, margin);
        return value + (std::log(-std::expm1(-mu * above)) - std::log(-std::expm1(-mu * below))) / mu;
      }

      /**
       * @brief Power reference of the power-slip curve
       *
       * @param[in] slip Generator speed deviation.
       * @return Power reference on component base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Wt2e<scalar_type, index_type>::powerSlip(ScalarT slip) const
      {
        return Power_Ref_1_
               + Math::linseg((slip - Slip_1_) / (Slip_2_ - Slip_1_), ZERO<RealT>, ONE<RealT>, Power_Ref_2_ - Power_Ref_1_)
               + Math::linseg((slip - Slip_2_) / (Slip_3_ - Slip_2_), ZERO<RealT>, ONE<RealT>, Power_Ref_3_ - Power_Ref_2_)
               + Math::linseg((slip - Slip_3_) / (Slip_4_ - Slip_3_), ZERO<RealT>, ONE<RealT>, Power_Ref_4_ - Power_Ref_3_)
               + Math::linseg((slip - Slip_4_) / (Slip_5_ - Slip_4_), ZERO<RealT>, ONE<RealT>, Power_Ref_5_ - Power_Ref_4_);
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Wt2e");

        mva_         = reader.readReal(Params::mva).value_or(mva_);
        Tw_          = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Kw_          = reader.readReal(Params::Kw).value_or(Kw_);
        Tp_          = reader.readNonNegative(Params::Tp).value_or(Tp_);
        Kp_          = reader.readReal(Params::Kp).value_or(Kp_);
        Kpp_         = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_         = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Rmax_        = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_        = reader.readNonNegative(Params::Rmin).value_or(Rmin_);
        Slip_1_      = reader.readReal(Params::Slip_1).value_or(Slip_1_);
        Slip_2_      = reader.readReal(Params::Slip_2).value_or(Slip_2_);
        Slip_3_      = reader.readReal(Params::Slip_3).value_or(Slip_3_);
        Slip_4_      = reader.readReal(Params::Slip_4).value_or(Slip_4_);
        Slip_5_      = reader.readReal(Params::Slip_5).value_or(Slip_5_);
        Power_Ref_1_ = reader.readReal(Params::Power_Ref_1).value_or(Power_Ref_1_);
        Power_Ref_2_ = reader.readReal(Params::Power_Ref_2).value_or(Power_Ref_2_);
        Power_Ref_3_ = reader.readReal(Params::Power_Ref_3).value_or(Power_Ref_3_);
        Power_Ref_4_ = reader.readReal(Params::Power_Ref_4).value_or(Power_Ref_4_);
        Power_Ref_5_ = reader.readReal(Params::Power_Ref_5).value_or(Power_Ref_5_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::rext, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2eInternalVariables::REXT)]; });
        monitor_->set(Variable::error, [this]
                      { return y_.getData()[static_cast<size_t>(Wt2eInternalVariables::ERR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt2e: Tw and Tp below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt2e<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tw_ < TIME_CONSTANT_MINIMUM || Tp_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tw_ = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Tp_ = std::max(Tp_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dR_ = Rmax_ - Rmin_;
      }
    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
