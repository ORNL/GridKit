/**
 * @file InverseTimeRelayImpl.hpp
 * @brief Implementation of the inverse-time relay.
 */

#include <cmath>
#include <format>
#include <stdexcept>
#include <type_traits>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/InverseTimeRelay/InverseTimeRelay.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Relay
    {
      template <typename scalar_type, typename index_type>
      InverseTimeRelay<scalar_type, index_type>::InverseTimeRelay(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        ports_.in[SignalInputsT::input_real].allowComputed();
        ports_.in[SignalInputsT::input_imag].allowComputed();
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<InternalVariablesT>());
      }

      template <typename scalar_type, typename index_type>
      InverseTimeRelay<scalar_type, index_type>::~InverseTimeRelay() = default;

      /// Read the required curve, pickup and timing parameters.
      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;
        const Model::ParameterReader parameters(data, "InverseTimeRelay");

        const auto required = [&](Parameter key)
        {
          const auto value = parameters.readReal(key);
          if (!value)
          {
            throw std::invalid_argument(std::format("InverseTimeRelay requires {}", Utilities::enum_name(key)));
          }
          return *value;
        };

        pickup_      = required(Parameter::pickup);
        TD_          = required(Parameter::TD);
        A_           = required(Parameter::A);
        B_           = required(Parameter::B);
        alpha_curve_ = required(Parameter::alpha);
        tr_          = required(Parameter::tr);
        Ts_          = required(Parameter::Ts);
      }

      /// Assign the component index within its system.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /// Bind the trip output to the differential state and its system index.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }

        const auto size = static_cast<size_t>(size_);
        tag_.resize(size);
        variable_indices_.resize(size);
        residual_indices_.resize(size);
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        ws_.resize(static_cast<IdxT>(Utilities::enum_size<ExternalVariablesT>()));
        ws_.setToZero();

        if (auto& trip = ports_.out[SignalOutputsT::trip])
        {
          trip.link(&y_.getData()[S], &this->getVariableIndex(S));
        }

        allocated_ = true;
        return 0;
      }

      /// Check required ports and the admissible ranges of the curve parameters.
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks InverseTimeRelay<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("InverseTimeRelay");

        checks.check(ports_.in[SignalInputsT::input_real].linked(), "input_real requires a linked source");
        checks.check(ports_.in[SignalInputsT::input_imag].linked(), "input_imag requires a linked source");
        checks.check(ports_.out[SignalOutputsT::trip].linked(), "trip output is required");

        checks.check(pickup_ > ZERO<RealT>, "pickup must be positive");
        checks.check(TD_ > ZERO<RealT>, "TD must be positive");
        checks.check(A_ > ZERO<RealT>, "A must be positive");
        checks.check(B_ >= ZERO<RealT>, "B must be nonnegative");
        checks.check(alpha_curve_ > ZERO<RealT>, "alpha must be positive");
        checks.check(tr_ > ZERO<RealT>, "tr must be positive");
        checks.check(Ts_ > ZERO<RealT>, "Ts must be positive");
        return checks;
      }

      /// Read both components of the measurement at the current iterate.
      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::readInputs()
      {
        auto* ws       = ws_.getData();
        ws[INPUT_REAL] = ports_.in[SignalInputsT::input_real].readSignal();
        ws[INPUT_IMAG] = ports_.in[SignalInputsT::input_imag].readSignal();
        ws_.setDataUpdated();
      }

      /// Clear the trip signal before evaluating feedback inputs.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::initializeOutputs()
      {
        y_.getData()[S] = ZERO<RealT>;
        y_.setDataUpdated();
        return 0;
      }

      /// Start untripped with zero travel and rates consistent with the inputs.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          return 1;
        }

        y_.setToZero();
        // With zero derivatives the differential residuals give the initial rates.
        const ScalarT zero[Utilities::enum_size<InternalVariablesT>()]{};
        readInputs();
        evaluateInternalResidual(y_.getData(), zero, nullptr, ws_.getData(), yp_.getData());
        yp_.setDataUpdated();

        if constexpr (std::is_same_v<ScalarT, DependencyTracking::Variable>)
        {
          this->initializeDependencyTrackingVariableNumbers();
        }
        return 0;
      }

      /// Travel and trip are both differential states.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[X] = true;
        tag_[S] = true;
        return 0;
      }

      /// Use the system tolerance for the two normalized states.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(ScalarT{rel_tol});
        return 0;
      }

      /// Evaluate the travel and lockout equations for a system-base measurement.
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int InverseTimeRelay<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y, const ScalarT* yp, const ScalarT*, const ScalarT* ws, ScalarT* f)
      {
        const ScalarT x = y[X];
        const ScalarT s = y[S];

        const ScalarT input_real = ws[INPUT_REAL];
        const ScalarT input_imag = ws[INPUT_IMAG];
        const ScalarT d          = (input_real * input_real + input_imag * input_imag) / (pickup_ * pickup_) - ONE<RealT>;

        // At 1.001 times pickup, keep the reset weight below 0.0001.
        const ScalarT p  = Math::above(RealT{20.0} * d, ZERO<RealT>);
        const ScalarT K  = std::exp(HALF<RealT> * alpha_curve_ * std::log1p(p * d)) - ONE<RealT>;
        const ScalarT fx = K / (TD_ * (A_ + B_ * Math::ramp(K))) + (ONE<RealT> - p) * d / (TD_ * tr_);

        const ScalarT set = Math::above(x, ONE<RealT>);

        // Establish lockout before the breaker starts opening at s = 1/2.
        f[X] = -yp[X] + (ONE<RealT> - s) * Math::antiwindup(x, fx, ZERO<RealT>, ONE<RealT>);
        f[S] = -yp[S] + Math::latch(s, set, ScalarT{0.0}, QUARTER<RealT>) / Ts_;
        return 0;
      }

      /// Evaluate the relay residual using the current signal values.
      template <typename scalar_type, typename index_type>
      int InverseTimeRelay<scalar_type, index_type>::evaluateResidual()
      {
        readInputs();
        evaluateInternalResidual(y_.getData(), yp_.getData(), nullptr, ws_.getData(), f_.getData());
        f_.setDataUpdated();
        return 0;
      }

      /// Return the configured relay monitors.
      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* InverseTimeRelay<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /// Bind the input magnitude, travel and trip monitors.
      template <typename scalar_type, typename index_type>
      void InverseTimeRelay<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;
        monitor_->set(Variable::input_mag, [this]
                      {
                        const auto input_real = ports_.in[SignalInputsT::input_real].readSignal();
                        const auto input_imag = ports_.in[SignalInputsT::input_imag].readSignal();
                        return std::sqrt(input_real * input_real + input_imag * input_imag); });
        monitor_->set(Variable::x, [this]
                      { return y_.getData()[X]; });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
