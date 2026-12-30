/**
 * @file LhvrtImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LHVRT relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LHVRT/Lhvrt.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LHVRT/LhvrtData.hpp>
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
       * @brief Construct a LHVRT relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Lhvrt<scalar_type, index_type>::Lhvrt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<LhvrtInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<LhvrtExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<LhvrtCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Lhvrt<scalar_type, index_type>::~Lhvrt() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<LhvrtSignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the LHVRT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Lhvrt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Lhvrt");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Vref_ > ZERO<RealT>, "Vref must be positive");
        for (size_t k = 0; k < STAGES; ++k)
        {
          checks.check(dvtrp_[k] > -Vref_, "dvtrp1 to dvtrp10 must exceed the negative of Vref");
        }
        checks.check(ports_.out.template get<LhvrtSignalOutputs::trip>().connected(), "trip output signal must be assigned");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Lhvrt: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w_.setDataUpdated();

        for (size_t k = 0; k < STAGES; ++k)
        {
          y[X1 + k] = ZERO<RealT>;
        }
        y[S] = trip_;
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
      int Lhvrt<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), true);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::setIndices()
      {
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Lhvrt<scalar_type, index_type>::gather()
      {
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Lhvrt<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Lhvrt<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Lhvrt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT s = y[S];

        const ScalarT s_dot = yp[S];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT u2 = vr * vr + vi * vi;

        evaluateStage(0, u2, y, yp, f);
        evaluateStage(1, u2, y, yp, f);
        evaluateStage(2, u2, y, yp, f);
        evaluateStage(3, u2, y, yp, f);
        evaluateStage(4, u2, y, yp, f);
        evaluateStage(5, u2, y, yp, f);
        evaluateStage(6, u2, y, yp, f);
        evaluateStage(7, u2, y, yp, f);
        evaluateStage(8, u2, y, yp, f);
        evaluateStage(9, u2, y, yp, f);
        f[S] = -s_dot + Math::latch(s, trips_ * alarm(y), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Row of the timer of a stage from the square of the measured value
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline void Lhvrt<scalar_type, index_type>::evaluateStage(size_t k, ScalarT u2, const ScalarT* y, const ScalarT* yp, ScalarT* f) const
      {
        const ScalarT x     = y[X1 + k];
        const ScalarT x_dot = yp[X1 + k];

        const ScalarT p  = enabled_[k] * Math::sigmoid(gain_[k] * (u2 - pickup_[k] * pickup_[k]));
        const ScalarT fx = p / dttrp_[k] - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>;

        f[X1 + k] = -x_dot + Math::antiwindup(x, fx, ZERO<RealT>, ONE<RealT>);
      }

      /// Trip command before the alarm code
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Lhvrt<scalar_type, index_type>::alarm(const ScalarT* y) const
      {
        ScalarT waiting{ONE<RealT>};
        for (size_t k = 0; k < STAGES; ++k)
        {
          waiting *= ONE<RealT> - Math::sigmoid(y[X1 + k] - ONE<RealT>);
        }
        return ONE<RealT> - waiting;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Lhvrt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Lhvrt");
        const Model::ParameterReader    reader(data, "Lhvrt");

        trip_ = initial_values.readReal(InitialValue::trip).value_or(trip_);

        Vref_     = reader.readReal(Params::Vref).value_or(Vref_);
        dvtrp_[0] = reader.readReal(Params::dvtrp1).value_or(dvtrp_[0]);
        dvtrp_[1] = reader.readReal(Params::dvtrp2).value_or(dvtrp_[1]);
        dvtrp_[2] = reader.readReal(Params::dvtrp3).value_or(dvtrp_[2]);
        dvtrp_[3] = reader.readReal(Params::dvtrp4).value_or(dvtrp_[3]);
        dvtrp_[4] = reader.readReal(Params::dvtrp5).value_or(dvtrp_[4]);
        dvtrp_[5] = reader.readReal(Params::dvtrp6).value_or(dvtrp_[5]);
        dvtrp_[6] = reader.readReal(Params::dvtrp7).value_or(dvtrp_[6]);
        dvtrp_[7] = reader.readReal(Params::dvtrp8).value_or(dvtrp_[7]);
        dvtrp_[8] = reader.readReal(Params::dvtrp9).value_or(dvtrp_[8]);
        dvtrp_[9] = reader.readReal(Params::dvtrp10).value_or(dvtrp_[9]);
        dttrp_[0] = reader.readNonNegative(Params::dttrp1).value_or(dttrp_[0]);
        dttrp_[1] = reader.readNonNegative(Params::dttrp2).value_or(dttrp_[1]);
        dttrp_[2] = reader.readNonNegative(Params::dttrp3).value_or(dttrp_[2]);
        dttrp_[3] = reader.readNonNegative(Params::dttrp4).value_or(dttrp_[3]);
        dttrp_[4] = reader.readNonNegative(Params::dttrp5).value_or(dttrp_[4]);
        dttrp_[5] = reader.readNonNegative(Params::dttrp6).value_or(dttrp_[5]);
        dttrp_[6] = reader.readNonNegative(Params::dttrp7).value_or(dttrp_[6]);
        dttrp_[7] = reader.readNonNegative(Params::dttrp8).value_or(dttrp_[7]);
        dttrp_[8] = reader.readNonNegative(Params::dttrp9).value_or(dttrp_[8]);
        dttrp_[9] = reader.readNonNegative(Params::dttrp10).value_or(dttrp_[9]);
        Alarm_    = reader.readInteger(Params::Alarm).value_or(Alarm_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Lhvrt<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return alarm(y_.getData()); });
        monitor_->set(Variable::vt, [this]
                      { return std::sqrt(w_.getData()[VR] * w_.getData()[VR] + w_.getData()[VI] * w_.getData()[VI]); });
        monitor_->set(Variable::x1, [this]
                      { return y_.getData()[X1]; });
        monitor_->set(Variable::x2, [this]
                      { return y_.getData()[X2]; });
        monitor_->set(Variable::x3, [this]
                      { return y_.getData()[X3]; });
        monitor_->set(Variable::x4, [this]
                      { return y_.getData()[X4]; });
        monitor_->set(Variable::x5, [this]
                      { return y_.getData()[X5]; });
        monitor_->set(Variable::x6, [this]
                      { return y_.getData()[X6]; });
        monitor_->set(Variable::x7, [this]
                      { return y_.getData()[X7]; });
        monitor_->set(Variable::x8, [this]
                      { return y_.getData()[X8]; });
        monitor_->set(Variable::x9, [this]
                      { return y_.getData()[X9]; });
        monitor_->set(Variable::x10, [this]
                      { return y_.getData()[X10]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Lhvrt<scalar_type, index_type>::setDerivedParameters()
      {
        trips_ = static_cast<RealT>(static_cast<std::make_signed_t<IdxT>>(Alarm_) <= 0);
        for (size_t k = 0; k < STAGES; ++k)
        {
          floorTimeConstants<LHVRT_MANIFEST>({&dttrp_[k]});
          enabled_[k] = static_cast<RealT>(dvtrp_[k] != ZERO<RealT>);
          pickup_[k]  = enabled_[k] * (Vref_ + dvtrp_[k]);
          gain_[k]    = ONE<RealT> / (pickup_[k] * pickup_[k] - Vref_ * Vref_);
        }
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
