/**
 * @file LoctiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the LOCTI relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LOCTI/Locti.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/LOCTI/LoctiData.hpp>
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
       * @brief Construct a LOCTI relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Locti<scalar_type, index_type>::Locti(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<LoctiInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<LoctiExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<LoctiCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Locti<scalar_type, index_type>::~Locti() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<LoctiSignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the LOCTI configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Locti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Locti");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Monitor_ == 0 || Monitor_ == 1, "Monitor must be 0 or 1");
        checks.check(t3trip_ == 0, "t3trip must be 0");
        checks.check(0 <= direct_ && direct_ <= 2, "direct must be 0, 1, or 2");
        checks.check(ThresholdCurrent_ > ZERO<RealT>, "ThresholdCurrent must be positive");
        checks.check(Tdm_ > ZERO<RealT> && ResetTime_ > ZERO<RealT>, "Tdm and ResetTime must be positive");
        for (size_t k = 1; k < POINTS; ++k)
        {
          checks.check(M_[k - 1] < M_[k], "M1 to M5 must be greater than 1 and strictly increasing");
        }
        checks.check(ports_.in.template get<LoctiSignalInputs::ir>().connected(), "ir signal is required");
        checks.check(ports_.in.template get<LoctiSignalInputs::ii>().connected(), "ii signal is required");
        checks.check(ports_.out.template get<LoctiSignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Locti: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};
        w_.setDataUpdated();

        y[X] = ZERO<RealT>;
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
      int Locti<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X] = true;
        tag_[S] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Locti<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Locti<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Locti<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Locti<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x = y[X];
        const ScalarT s = y[S];

        const ScalarT x_dot = yp[X];
        const ScalarT s_dot = yp[S];

        const ScalarT ir = w[IR];
        const ScalarT ii = w[II];
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT pline   = -(vr * ir + vi * ii);
        const ScalarT qline   = -(vi * ir - vr * ii);
        const ScalarT sline   = std::sqrt(pline * pline + qline * qline + EPSILON_S * EPSILON_S);
        const ScalarT forward = ONE<RealT> - directional_ * (ONE<RealT> - Math::sigmoid((pline * cos_char_ + qline * sin_char_) / sline));

        const ScalarT d  = forward * (ir * ir + ii * ii) / (ThresholdCurrent_ * ThresholdCurrent_) - ONE<RealT>;
        const ScalarT p  = Math::sigmoid(d);
        const ScalarT m  = K_M * std::sqrt(ONE<RealT> + p * d);
        const ScalarT tm = Tm_[0]
                           + Math::linseg(m, K_M * M_[0], K_M * M_[1], Tm_[1] - Tm_[0])
                           + Math::linseg(m, K_M * M_[1], K_M * M_[2], Tm_[2] - Tm_[1])
                           + Math::linseg(m, K_M * M_[2], K_M * M_[3], Tm_[3] - Tm_[2])
                           + Math::linseg(m, K_M * M_[3], K_M * M_[4], Tm_[4] - Tm_[3])
                           + Math::linseg(m, K_M * M_[4], K_M * M_[5], Tm_[5] - Tm_[4]);
        const ScalarT z  = Math::sigmoid(x - ONE<RealT>);
        const ScalarT fx = z / BreakerTime_ + (ONE<RealT> - z) * (p / tm + (ONE<RealT> - p) * d * x / (ResetTime_ * std::sqrt(x * x + DELTA_X * DELTA_X))) / Tdm_;

        f[X] = -x_dot + Math::antiwindup(x, fx, ZERO<RealT>, TWO<RealT>);
        f[S] = -s_dot + Math::latch(s, trips_ * alarm(x), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Trip command before the monitor flag
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Locti<scalar_type, index_type>::alarm(ScalarT x) const
      {
        return Math::sigmoid(x - TWO<RealT>);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Locti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Locti");
        const Model::ParameterReader    reader(data, "Locti");

        trip_ = initial_values.readReal(InitialValue::trip).value_or(trip_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);

        Monitor_          = reader.readInteger(Params::Monitor).value_or(Monitor_);
        ThresholdCurrent_ = reader.readReal(Params::ThresholdCurrent).value_or(ThresholdCurrent_);
        Tdm_              = reader.readReal(Params::Tdm).value_or(Tdm_);
        BreakerTime_      = reader.readNonNegative(Params::BreakerTime).value_or(BreakerTime_);
        M_[1]             = reader.readReal(Params::M1).value_or(M_[1]);
        Tm_[1]            = reader.readNonNegative(Params::Tm1).value_or(Tm_[1]);
        M_[2]             = reader.readReal(Params::M2).value_or(M_[2]);
        Tm_[2]            = reader.readNonNegative(Params::Tm2).value_or(Tm_[2]);
        M_[3]             = reader.readReal(Params::M3).value_or(M_[3]);
        Tm_[3]            = reader.readNonNegative(Params::Tm3).value_or(Tm_[3]);
        M_[4]             = reader.readReal(Params::M4).value_or(M_[4]);
        Tm_[4]            = reader.readNonNegative(Params::Tm4).value_or(Tm_[4]);
        M_[5]             = reader.readReal(Params::M5).value_or(M_[5]);
        Tm_[5]            = reader.readNonNegative(Params::Tm5).value_or(Tm_[5]);
        ResetTime_        = reader.readNonNegative(Params::ResetTime).value_or(ResetTime_);
        t3trip_           = reader.readInteger(Params::t3trip).value_or(t3trip_);
        direct_           = reader.readInteger(Params::direct).value_or(direct_);
        CharAng_          = reader.readReal(Params::CharAng).value_or(CharAng_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Locti<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return alarm(y_.getData()[X]); });
        monitor_->set(Variable::im, [this]
                      { return std::sqrt(w_.getData()[IR] * w_.getData()[IR] + w_.getData()[II] * w_.getData()[II]); });
        monitor_->set(Variable::x, [this]
                      { return y_.getData()[X]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Locti<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<LOCTI_MANIFEST>({&BreakerTime_});

        for (size_t k = 1; k < POINTS; ++k)
        {
          floorTimeConstants<LOCTI_MANIFEST>({&Tm_[k]});
        }
        trips_       = static_cast<RealT>(Monitor_ == 1);
        directional_ = static_cast<RealT>(direct_ != 0);

        const RealT radians = std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        cos_char_           = std::cos(radians * CharAng_);
        sin_char_           = std::sin(radians * CharAng_);
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
