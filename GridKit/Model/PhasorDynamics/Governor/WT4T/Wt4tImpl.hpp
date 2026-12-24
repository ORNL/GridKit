/**
 * @file Wt4tImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT4T power-control model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4t.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT4T/Wt4tData.hpp>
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
       * @brief Construct a WT4T power-control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt4t<scalar_type, index_type>::Wt4t(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt4tInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt4t<scalar_type, index_type>::~Wt4t()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::allocate()
      {
        const auto PORD = static_cast<size_t>(Wt4tInternalVariables::PORD);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt4tExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt4tSignalOutputs::pord>())
        {
          port.link(&y[PORD], &(this->getVariableIndex(static_cast<IdxT>(PORD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT4T configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt4t<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt4t");

        checks.check(va_component_base_ > ZERO<RealT>, "MWCap must be positive");
        checks.check(dPmn_ < dPmx_, "dPmn must be less than dPmx");
        checks.check(ports_.out.template get<Wt4tSignalOutputs::pord>().connected(), "pord output signal must be assigned");
        checks.check(ports_.in.template get<Wt4tSignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt4tSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt4tSignalInputs::pelec>("pelec");
        check_attached_signal.template operator()<Wt4tSignalInputs::pref>("pref");
        check_attached_signal.template operator()<Wt4tSignalInputs::paux>("paux");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::initialize()
      {
        const auto PF   = static_cast<size_t>(Wt4tInternalVariables::PF);
        const auto XI   = static_cast<size_t>(Wt4tInternalVariables::XI);
        const auto XF   = static_cast<size_t>(Wt4tInternalVariables::XF);
        const auto DP   = static_cast<size_t>(Wt4tInternalVariables::DP);
        const auto PORD = static_cast<size_t>(Wt4tInternalVariables::PORD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wt4t: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT pord{pord_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT reference = pelec + paux;
        const ScalarT dp        = reference - this->toComponentBase(pord);

        y[PF]   = pelec;
        y[XI]   = dp;
        y[XF]   = dp;
        y[DP]   = dp;
        y[PORD] = pord_;

        ports_.in.template get<Wt4tSignalInputs::pelec>().writeValue(ScalarT{pelec_});
        ports_.in.template get<Wt4tSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<Wt4tSignalInputs::paux>().writeValue(ScalarT{paux_});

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
      int Wt4t<scalar_type, index_type>::tagDifferentiable()
      {
        const auto PF = static_cast<size_t>(Wt4tInternalVariables::PF);
        const auto XI = static_cast<size_t>(Wt4tInternalVariables::XI);
        const auto XF = static_cast<size_t>(Wt4tInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[PF] = true;
        tag_[XI] = true;
        tag_[XF] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::setSignalIndices()
      {
        const auto PELEC = static_cast<size_t>(Wt4tExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Wt4tExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wt4tExternalVariables::PAUX);

        ws_indices_[PELEC] = ports_.in.template get<Wt4tSignalInputs::pelec>().signalVariableIndex();
        ws_indices_[PREF]  = ports_.in.template get<Wt4tSignalInputs::pref>().signalVariableIndex();
        ws_indices_[PAUX]  = ports_.in.template get<Wt4tSignalInputs::paux>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt4t<scalar_type, index_type>::evaluateResidual()
      {
        const auto PELEC = static_cast<size_t>(Wt4tExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Wt4tExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wt4tExternalVariables::PAUX);

        auto* ws = ws_.getData();

        ws[PELEC] = ports_.in.template get<Wt4tSignalInputs::pelec>().readSignal();
        ws[PREF]  = ports_.in.template get<Wt4tSignalInputs::pref>().readSignal();
        ws[PAUX]  = ports_.in.template get<Wt4tSignalInputs::paux>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt4t<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt4t<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto PF   = static_cast<size_t>(Wt4tInternalVariables::PF);
        const auto XI   = static_cast<size_t>(Wt4tInternalVariables::XI);
        const auto XF   = static_cast<size_t>(Wt4tInternalVariables::XF);
        const auto DP   = static_cast<size_t>(Wt4tInternalVariables::DP);
        const auto PORD = static_cast<size_t>(Wt4tInternalVariables::PORD);

        const auto PELEC = static_cast<size_t>(Wt4tExternalVariables::PELEC);
        const auto PREF  = static_cast<size_t>(Wt4tExternalVariables::PREF);
        const auto PAUX  = static_cast<size_t>(Wt4tExternalVariables::PAUX);

        const ScalarT pf   = y[PF];
        const ScalarT xi   = y[XI];
        const ScalarT xf   = y[XF];
        const ScalarT dp   = y[DP];
        const ScalarT pord = y[PORD];

        const ScalarT pf_dot = yp[PF];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xf_dot = yp[XF];

        const ScalarT pelec = this->toComponentBase(ws[PELEC]);
        const ScalarT pref  = this->toComponentBase(ws[PREF]);
        const ScalarT paux  = this->toComponentBase(ws[PAUX]);

        const ScalarT ep  = pf - pref + paux - Kf_ / Tf_ * (dp - xf);
        const ScalarT udp = Kpp_ * ep + xi;

        f[PF]   = -pf_dot + (pelec - pf) / Tpw_;
        f[XI]   = -xi_dot + Kip_ * Math::antiwindup(udp, ep, dPmn_, dPmx_);
        f[XF]   = -xf_dot + (dp - xf) / Tf_;
        f[DP]   = -dp + Math::clamp(udp, dPmn_, dPmx_);
        f[PORD] = -this->toComponentBase(pord) + pref - dp;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt4t");
        const Model::ParameterReader    reader(data, "Wt4t");

        pord_  = initial_values.readReal(InitialValue::pord).value_or(pord_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        MWCap_ = reader.readReal(Params::MWCap).value_or(MWCap_);
        Tpw_   = reader.readNonNegative(Params::Tpw).value_or(Tpw_);
        Kpp_   = reader.readNonNegative(Params::Kpp).value_or(Kpp_);
        Kip_   = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kf_    = reader.readNonNegative(Params::Kf).value_or(Kf_);
        dPmx_  = reader.readReal(Params::dPmx).value_or(dPmx_);
        dPmn_  = reader.readReal(Params::dPmn).value_or(dPmn_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pord, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4tInternalVariables::PORD)]; });
        monitor_->set(Variable::dp, [this]
                      { return y_.getData()[static_cast<size_t>(Wt4tInternalVariables::DP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Wt4t: Tpw and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt4t<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tpw_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tpw_ = std::max(Tpw_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(MWCap_ * static_cast<RealT>(1.0e6));
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
