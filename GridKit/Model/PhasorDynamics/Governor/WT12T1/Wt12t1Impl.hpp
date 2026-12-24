/**
 * @file Wt12t1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT12T1 drive-train model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT12T1/Wt12t1.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/WT12T1/Wt12t1Data.hpp>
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
       * @brief Construct a WT12T1 drive-train from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt12t1<scalar_type, index_type>::Wt12t1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Wt12t1InternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Wt12t1<scalar_type, index_type>::~Wt12t1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::allocate()
      {
        const auto OMEGAT = static_cast<size_t>(Wt12t1InternalVariables::OMEGAT);
        const auto OMEGAG = static_cast<size_t>(Wt12t1InternalVariables::OMEGAG);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        const auto signal_size = Utilities::enum_size<Wt12t1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Wt12t1SignalOutputs::speedt>())
        {
          port.link(&y[OMEGAT], &(this->getVariableIndex(static_cast<IdxT>(OMEGAT))));
        }
        if (auto port = ports_.out.template get<Wt12t1SignalOutputs::speedg>())
        {
          port.link(&y[OMEGAG], &(this->getVariableIndex(static_cast<IdxT>(OMEGAG))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the WT12T1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt12t1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt12t1");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(H_ > ZERO<RealT>, "H must be positive");
        checks.check(Htfrac_ < ONE<RealT>, "Htfrac must be less than 1");
        checks.check(Freq1_ > ZERO<RealT>, "Freq1 must be positive");
        checks.check(ports_.in.template get<Wt12t1SignalInputs::pelec>().connected(), "pelec input signal must be assigned");

        auto check_attached_signal = [&]<Wt12t1SignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Wt12t1SignalInputs::pmech>("pmech");
        check_attached_signal.template operator()<Wt12t1SignalInputs::pelec>("pelec");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::initialize()
      {
        const auto OMEGAT = static_cast<size_t>(Wt12t1InternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(Wt12t1InternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(Wt12t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt12t1InternalVariables::DELTAG);

        if (!this->verifyAndLog())
        {
          Log::error() << "Wt12t1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT omegag{speedg_};
        const ScalarT pelec{this->toComponentBase(pelec_)};

        slip_               = static_cast<RealT>(omegag);
        const ScalarT tload = pelec + Damp_ * omegag;

        y[OMEGAT] = speedt_;
        y[TWIST]  = two_mass_ * TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_ * tload / Ks_;
        y[OMEGAG] = speedg_;
        y[DELTAG] = ZERO<RealT>;

        ports_.in.template get<Wt12t1SignalInputs::pmech>().writeValue(ScalarT{pmech_});
        ports_.in.template get<Wt12t1SignalInputs::pelec>().writeValue(ScalarT{pelec_});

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
      int Wt12t1<scalar_type, index_type>::tagDifferentiable()
      {
        const auto OMEGAT = static_cast<size_t>(Wt12t1InternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(Wt12t1InternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(Wt12t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt12t1InternalVariables::DELTAG);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[OMEGAT] = true;
        tag_[TWIST]  = true;
        tag_[OMEGAG] = true;
        tag_[DELTAG] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::setSignalIndices()
      {
        const auto PMECH = static_cast<size_t>(Wt12t1ExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(Wt12t1ExternalVariables::PELEC);

        ws_indices_[PMECH] = ports_.in.template get<Wt12t1SignalInputs::pmech>().signalVariableIndex();
        ws_indices_[PELEC] = ports_.in.template get<Wt12t1SignalInputs::pelec>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Wt12t1<scalar_type, index_type>::evaluateResidual()
      {
        const auto PMECH = static_cast<size_t>(Wt12t1ExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(Wt12t1ExternalVariables::PELEC);

        auto* ws = ws_.getData();

        ws[PMECH] = ports_.in.template get<Wt12t1SignalInputs::pmech>().readSignal();
        ws[PELEC] = ports_.in.template get<Wt12t1SignalInputs::pelec>().readSignal();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, nullptr, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt12t1<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Wt12t1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT*                  y,
          const ScalarT*                  yp,
          [[maybe_unused]] const ScalarT* wb,
          const ScalarT*                  ws,
          ScalarT*                        f)
      {
        const auto OMEGAT = static_cast<size_t>(Wt12t1InternalVariables::OMEGAT);
        const auto TWIST  = static_cast<size_t>(Wt12t1InternalVariables::TWIST);
        const auto OMEGAG = static_cast<size_t>(Wt12t1InternalVariables::OMEGAG);
        const auto DELTAG = static_cast<size_t>(Wt12t1InternalVariables::DELTAG);

        const auto PMECH = static_cast<size_t>(Wt12t1ExternalVariables::PMECH);
        const auto PELEC = static_cast<size_t>(Wt12t1ExternalVariables::PELEC);

        const ScalarT omegat = y[OMEGAT];
        const ScalarT twist  = y[TWIST];
        const ScalarT omegag = y[OMEGAG];

        const ScalarT omegat_dot = yp[OMEGAT];
        const ScalarT twist_dot  = yp[TWIST];
        const ScalarT omegag_dot = yp[OMEGAG];
        const ScalarT deltag_dot = yp[DELTAG];

        const ScalarT pmech = this->toComponentBase(ws[PMECH]);
        const ScalarT pelec = this->toComponentBase(ws[PELEC]);

        const ScalarT wbase  = static_cast<ScalarT>(TWO<RealT> * std::numbers::pi_v<RealT> * freq_system_base_);
        const ScalarT tshaft = Ks_ / wbase * twist + DShaft_ * (omegat - omegag);
        const ScalarT tload  = pelec + Damp_ * omegag;
        const ScalarT accel  = (pmech - two_mass_ * tshaft - (ONE<RealT> - two_mass_) * tload) / (TWO<RealT> * Ht_);

        f[OMEGAT] = -omegat_dot + accel;
        f[TWIST]  = -twist_dot + wbase * (omegat - omegag);
        f[OMEGAG] = -omegag_dot + two_mass_ * (tshaft - tload) / (TWO<RealT> * Hg_) + (ONE<RealT> - two_mass_) * accel;
        f[DELTAG] = -deltag_dot + wbase * (omegag - slip_);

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
      void Wt12t1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt12t1");
        const Model::ParameterReader    reader(data, "Wt12t1");

        speedt_ = initial_values.readReal(InitialValue::speedt).value_or(speedt_);
        speedg_ = initial_values.readReal(InitialValue::speedg).value_or(speedg_);
        pmech_  = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        pelec_  = initial_values.readReal(InitialValue::pelec).value_or(pelec_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        H_      = reader.readReal(Params::H).value_or(H_);
        Damp_   = reader.readNonNegative(Params::Damp).value_or(Damp_);
        Htfrac_ = reader.readNonNegative(Params::Htfrac).value_or(Htfrac_);
        Freq1_  = reader.readReal(Params::Freq1).value_or(Freq1_);
        DShaft_ = reader.readNonNegative(Params::DShaft).value_or(DShaft_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt12t1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::speedt, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12t1InternalVariables::OMEGAT)]; });
        monitor_->set(Variable::speedg, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12t1InternalVariables::OMEGAG)]; });
        monitor_->set(Variable::twist, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12t1InternalVariables::TWIST)]; });
        monitor_->set(Variable::deltag, [this]
                      { return y_.getData()[static_cast<size_t>(Wt12t1InternalVariables::DELTAG)]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt12t1<scalar_type, index_type>::setDerivedParameters()
      {
        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Htfrac_ > ZERO<RealT>)
        {
          two_mass_ = ONE<RealT>;
        }
        Ht_ = H_ * (Htfrac_ + ONE<RealT> - two_mass_);
        Hg_ = H_ * (ONE<RealT> - Htfrac_);
        Ks_ = TWO<RealT> * Ht_ * Hg_ / H_ * std::pow(TWO<RealT> * std::numbers::pi_v<RealT> * Freq1_, 2);
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
