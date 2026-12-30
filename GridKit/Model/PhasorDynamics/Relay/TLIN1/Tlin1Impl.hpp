/**
 * @file Tlin1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TLIN1 relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TLIN1/Tlin1.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/TLIN1/Tlin1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a TLIN1 relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tlin1<scalar_type, index_type>::Tlin1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tlin1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tlin1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tlin1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tlin1<scalar_type, index_type>::~Tlin1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tlin1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Tlin1SignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the TLIN1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tlin1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tlin1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Input_ == 0 || Input_ == 1, "Input must be 0 or 1");
        checks.check(Flag_ == 0, "Flag must be 0");
        checks.check(ZERO<RealT> < V1_ && V1_ < ONE<RealT>, "V1 must be between 0 and 1");
        checks.check(Input_ != 0 || ports_.in.template get<Tlin1SignalInputs::freq>().connected(), "freq signal is required if Input is 0");
        checks.check(ports_.out.template get<Tlin1SignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tlin1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tlin1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[FREQ] = ScalarT{freq_};
        w_.setDataUpdated();

        y[UFILT] = measured(w[VR], w[VI], w[FREQ]);
        y[X]     = ZERO<RealT>;
        y[S]     = trip_;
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
      int Tlin1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[UFILT] = true;
        tag_[X]     = true;
        tag_[S]     = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tlin1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tlin1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tlin1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tlin1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tlin1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ufilt = y[UFILT];
        const ScalarT x     = y[X];
        const ScalarT s     = y[S];

        const ScalarT ufilt_dot = yp[UFILT];
        const ScalarT x_dot     = yp[X];
        const ScalarT s_dot     = yp[S];

        const ScalarT freq = w[FREQ];
        const ScalarT vr   = w[VR];
        const ScalarT vi   = w[VI];

        const ScalarT p  = Math::sigmoid(gain_ * (ufilt * ufilt - V1_ * V1_));
        const ScalarT z  = Math::sigmoid(x - ONE<RealT>);
        const ScalarT fx = z / Tcb1_ + (ONE<RealT> - z) * (p / T1_ - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>);

        f[UFILT] = -ufilt_dot + (measured(vr, vi, freq) - ufilt) / Tf_;
        f[X]     = -x_dot + Math::antiwindup(x, fx, ZERO<RealT>, TWO<RealT>);
        f[S]     = -s_dot + Math::latch(s, Math::sigmoid(x - TWO<RealT>), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Terminal voltage or bus frequency
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tlin1<scalar_type, index_type>::measured(ScalarT vr, ScalarT vi, ScalarT freq) const
      {
        const ScalarT ec = std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());

        return s_voltage_ * ec + (ONE<RealT> - s_voltage_) * freq;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tlin1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tlin1");
        const Model::ParameterReader    reader(data, "Tlin1");

        trip_ = initial_values.readReal(InitialValue::trip).value_or(trip_);
        freq_ = initial_values.readReal(InitialValue::freq).value_or(freq_);

        Input_ = reader.readInteger(Params::Input).value_or(Input_);
        Flag_  = reader.readInteger(Params::Flag).value_or(Flag_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        V1_    = reader.readReal(Params::V1).value_or(V1_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        Tcb1_  = reader.readNonNegative(Params::Tcb1).value_or(Tcb1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tlin1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::ufilt, [this]
                      { return y_.getData()[UFILT]; });
        monitor_->set(Variable::x, [this]
                      { return y_.getData()[X]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tlin1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TLIN1_MANIFEST>({&Tf_, &T1_, &Tcb1_});

        s_voltage_ = static_cast<RealT>(Input_ == 1);
        gain_      = ONE<RealT> / (V1_ * V1_ - ONE<RealT>);
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
