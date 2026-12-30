/**
 * @file Msr1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the MSR1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/MSR1/Msr1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/MSR1/Msr1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a MSR1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Msr1<scalar_type, index_type>::Msr1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Msr1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Msr1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Msr1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Msr1<scalar_type, index_type>::~Msr1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Msr1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Msr1SignalOutputs::ir>())
        {
          port.link(&h[IR], &h_indices[IR]);
        }
        if (auto port = ports_.out.template get<Msr1SignalOutputs::ii>())
        {
          port.link(&h[II], &h_indices[II]);
        }
        if (auto port = ports_.out.template get<Msr1SignalOutputs::qbranch>())
        {
          port.link(&h[QBRANCH], &h_indices[QBRANCH]);
        }
        return 0;
      }

      /**
       * @brief Validate the MSR1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Msr1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Msr1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Qnom_ < ZERO<RealT>, "Qnom must be negative");
        checks.check(ZERO<RealT> <= Vmin1_ && Vmin1_ < ONE<RealT>, "Vmin1 must be non-negative and less than 1");
        checks.check(ZERO<RealT> <= Vmin2_ && Vmin2_ < ONE<RealT>, "Vmin2 must be non-negative and less than 1");
        checks.check(Vmax1_ == ZERO<RealT> || Vmax1_ > ONE<RealT>, "Vmax1 must be 0 or greater than 1");
        checks.check(Vmax2_ == ZERO<RealT> || Vmax2_ > ONE<RealT>, "Vmax2 must be 0 or greater than 1");
        checks.check(connected_ == ZERO<RealT> || connected_ == ONE<RealT>, "connected must be 0 or 1");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Msr1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Msr1: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w_.setDataUpdated();

        b_ = Qnom_ * static_cast<RealT>(1.0e6) / va_system_base_;

        const RealT   tolerance = static_cast<RealT>(1.0e-3);
        const ScalarT esq       = w[VR] * w[VR] + w[VI] * w[VI];
        if (!(std::abs(qbranch_ - connected_ * b_ * esq) < tolerance * std::abs(b_)))
        {
          Log::error() << "Msr1: qbranch must be the reactive power of the connected state\n";
          return 1;
        }

        y[X1] = ZERO<RealT>;
        y[X2] = ZERO<RealT>;
        y[X3] = ZERO<RealT>;
        y[X4] = ZERO<RealT>;
        y[S]  = connected_;
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[IR]      = ScalarT{ir_};
        h[II]      = ScalarT{ii_};
        h[QBRANCH] = ScalarT{qbranch_};
        h_.setDataUpdated();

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
      int Msr1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = in_service_;
        tag_[X2] = in_service_;
        tag_[X3] = in_service_;
        tag_[X4] = in_service_;
        tag_[S]  = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Msr1<scalar_type, index_type>::setIndices()
      {
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        this->setPublishedCurrentIndices(bus, IR, ports_.out[Msr1SignalOutputs::ir], ports_.out[Msr1SignalOutputs::ii]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Msr1<scalar_type, index_type>::gather()
      {
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Msr1<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[IR];
          bus->Ii() += h[II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Msr1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Msr1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Msr1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1 = y[X1];
        const ScalarT x2 = y[X2];
        const ScalarT x3 = y[X3];
        const ScalarT x4 = y[X4];
        const ScalarT s  = y[S];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT s_dot  = yp[S];

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT esq = vr * vr + vi * vi;

        f[X1] = -x1_dot + timer(x1, beyond(esq, Vmax1_, m1_), Tin1_);
        f[X2] = -x2_dot + timer(x2, beyond(esq, Vmax2_, m2_), Tin2_);
        f[X3] = -x3_dot + timer(x3, beyond(esq, Vmin1_, m3_), Tout1_);
        f[X4] = -x4_dot + timer(x4, beyond(esq, Vmin2_, m4_), Tout2_);
        f[S]  = -s_dot + Math::latch(s, either(x1, x2), either(x3, x4)) / LATCH_TIME<RealT>;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Msr1<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT bs = b_ * switched(y[S], either(y[X3], y[X4]));

        h[IR]      = vi * bs;
        h[II]      = -vr * bs;
        h[QBRANCH] = (vr * vr + vi * vi) * bs;

        return 0;
      }

      //
      //  Private methods
      //

      /// 1 when the squared voltage is beyond a limit
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Msr1<scalar_type, index_type>::beyond(ScalarT esq, RealT limit, RealT mask) const
      {
        const RealT square = limit * limit;

        return mask * Math::sigmoid((square - esq) / (ONE<RealT> - square));
      }

      /// Rate of a normalized timer that counts while `p` is 1
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Msr1<scalar_type, index_type>::timer(ScalarT x, ScalarT p, RealT time) const
      {
        return Math::antiwindup(x, p / time - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, ONE<RealT>);
      }

      /// 1 when one of two timers has reached its end
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Msr1<scalar_type, index_type>::either(ScalarT xa, ScalarT xb) const
      {
        return ONE<RealT> - (ONE<RealT> - Math::sigmoid(xa - ONE<RealT>)) * (ONE<RealT> - Math::sigmoid(xb - ONE<RealT>));
      }

      /// Conducting share of a latch `s` with reset `b`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Msr1<scalar_type, index_type>::switched(ScalarT s, ScalarT b) const
      {
        const RealT threshold = static_cast<RealT>(0.6);
        const RealT band      = static_cast<RealT>(0.2);

        return Math::sigmoid(s - threshold + band * Math::sigmoid(b - QUARTER<RealT>));
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Msr1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Msr1");
        const Model::ParameterReader    reader(data, "Msr1");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir_ = initial_values.requireReal(InitialValue::ir);
          ii_ = initial_values.requireReal(InitialValue::ii);
        }
        qbranch_   = initial_values.requireReal(InitialValue::qbranch);
        connected_ = initial_values.requireReal(InitialValue::connected);

        Qnom_  = reader.readReal(Params::Qnom).value_or(Qnom_);
        Tin1_  = reader.readNonNegative(Params::Tin1).value_or(Tin1_);
        Vmin1_ = reader.readReal(Params::Vmin1).value_or(Vmin1_);
        Tout1_ = reader.readNonNegative(Params::Tout1).value_or(Tout1_);
        Vmax1_ = reader.readReal(Params::Vmax1).value_or(Vmax1_);
        Tin2_  = reader.readNonNegative(Params::Tin2).value_or(Tin2_);
        Vmin2_ = reader.readReal(Params::Vmin2).value_or(Vmin2_);
        Tout2_ = reader.readNonNegative(Params::Tout2).value_or(Tout2_);
        Vmax2_ = reader.readReal(Params::Vmax2).value_or(Vmax2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Msr1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return h_.getData()[IR]; });
        monitor_->set(Variable::ii, [this]
                      { return h_.getData()[II]; });
        monitor_->set(Variable::p, [this]
                      { return w_.getData()[VR] * h_.getData()[IR] + w_.getData()[VI] * h_.getData()[II]; });
        monitor_->set(Variable::q, [this]
                      { return h_.getData()[QBRANCH]; });
        monitor_->set(Variable::connected, [this]
                      { return y_.getData()[S]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Msr1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<MSR1_MANIFEST>({&Tin1_, &Tout1_, &Tin2_, &Tout2_});

        m1_ = static_cast<RealT>(Vmax1_ > ZERO<RealT>);
        m2_ = static_cast<RealT>(Vmax2_ > ZERO<RealT>);
        m3_ = static_cast<RealT>(Vmin1_ > ZERO<RealT>);
        m4_ = static_cast<RealT>(Vmin2_ > ZERO<RealT>);
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
