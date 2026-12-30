/**
 * @file Gp2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GP2 relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <type_traits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP2/Gp2.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP2/Gp2Data.hpp>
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
       * @brief Construct a GP2 relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gp2<scalar_type, index_type>::Gp2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Gp2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Gp2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Gp2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Gp2<scalar_type, index_type>::~Gp2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Gp2SignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the GP2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gp2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gp2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(ZERO<RealT> <= vuv_ && vuv_ < ONE<RealT>, "vuv must be at least 0 and below 1");
        checks.check(vov_ == ZERO<RealT> || vov_ > ONE<RealT>, "vov must be 0 or greater than 1");
        checks.check(ZERO<RealT> <= fuf_ && fuf_ < ONE<RealT>, "fuf must be at least 0 and below 1");
        checks.check(fof_ == ZERO<RealT> || fof_ > ONE<RealT>, "fof must be 0 or greater than 1");
        checks.check(ifoc_ > ZERO<RealT>, "ifoc must be positive");
        checks.check(kfoc_ > ZERO<RealT>, "kfoc must be positive");
        checks.check(isoc_ > ZERO<RealT>, "isoc must be positive");
        checks.check(ksoc_ > ZERO<RealT>, "ksoc must be positive");
        checks.check(affl_ > ZERO<RealT>, "affl must be positive");
        checks.check(afoc_ < U_MIN && asoc_ < U_MIN, "afoc and asoc must be below 1.05");
        checks.check(pmtr_ < ZERO<RealT>, "pmtr must be negative");
        checks.check(ports_.out.template get<Gp2SignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Gp2: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[OMEGA] = ScalarT{speed_};
        w[PELEC] = ScalarT{pelec_};
        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[IFD]   = ScalarT{ifd_};
        w_.setDataUpdated();

        y[XUV]  = ZERO<RealT>;
        y[XOV]  = ZERO<RealT>;
        y[XFOC] = ZERO<RealT>;
        y[XOF]  = ZERO<RealT>;
        y[XUF]  = ZERO<RealT>;
        y[XSOC] = ZERO<RealT>;
        y[XMTR] = ZERO<RealT>;
        y[S]    = trip_;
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
      int Gp2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), true);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Gp2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Gp2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Gp2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Gp2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xuv  = y[XUV];
        const ScalarT xov  = y[XOV];
        const ScalarT xfoc = y[XFOC];
        const ScalarT xof  = y[XOF];
        const ScalarT xuf  = y[XUF];
        const ScalarT xsoc = y[XSOC];
        const ScalarT xmtr = y[XMTR];
        const ScalarT s    = y[S];

        const ScalarT xuv_dot  = yp[XUV];
        const ScalarT xov_dot  = yp[XOV];
        const ScalarT xfoc_dot = yp[XFOC];
        const ScalarT xof_dot  = yp[XOF];
        const ScalarT xuf_dot  = yp[XUF];
        const ScalarT xsoc_dot = yp[XSOC];
        const ScalarT xmtr_dot = yp[XMTR];
        const ScalarT s_dot    = yp[S];

        const ScalarT omega = w[OMEGA];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT ifd   = w[IFD];
        const ScalarT vr    = w[VR];
        const ScalarT vi    = w[VI];

        const ScalarT v2     = vr * vr + vi * vi;
        const ScalarT speed2 = (ONE<RealT> + omega) * (ONE<RealT> + omega);
        const ScalarT ufoc   = ifd / (ifoc_ * affl_);
        const ScalarT dsoc   = (ir * ir + ii * ii) / (U_MIN * U_MIN * isoc_ * isoc_) - ONE<RealT>;

        const ScalarT puv  = enabled_uv_ * beyond(v2, vuv_);
        const ScalarT pov  = enabled_ov_ * beyond(v2, vov_);
        const ScalarT pfoc = Math::sigmoid(ufoc / U_MIN - ONE<RealT>);
        const ScalarT pof  = enabled_of_ * beyond(speed2, fof_);
        const ScalarT puf  = enabled_uf_ * beyond(speed2, fuf_);
        const ScalarT psoc = Math::sigmoid(dsoc);
        const ScalarT pmtr = Math::sigmoid(pelec / pmtr_ - ONE<RealT>);
        const ScalarT usoc = U_MIN * std::sqrt(ONE<RealT> + psoc * dsoc);

        f[XUV]  = -xuv_dot + timer(xuv, puv, puv / tuv_);
        f[XOV]  = -xov_dot + timer(xov, pov, pov / tov_);
        f[XFOC] = -xfoc_dot + timer(xfoc, pfoc, pfoc * ((ufoc - afoc_) / kfoc_));
        f[XOF]  = -xof_dot + timer(xof, pof, pof / tof_);
        f[XUF]  = -xuf_dot + timer(xuf, puf, puf / tuf_);
        f[XSOC] = -xsoc_dot + timer(xsoc, psoc, psoc * ((usoc - asoc_) / ksoc_));
        f[XMTR] = -xmtr_dot + timer(xmtr, pmtr, pmtr / tmtr_);
        f[S]    = -s_dot + Math::latch(s, trips_ * alarm(y), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Rate of a timer that advances at `drive` while `p` is one and resets at zero
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp2<scalar_type, index_type>::timer(ScalarT x, ScalarT p, ScalarT drive) const
      {
        return Math::antiwindup(x, drive - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, ONE<RealT>);
      }

      /// One when the square of a quantity is beyond a level away from one
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp2<scalar_type, index_type>::beyond(ScalarT square, RealT level) const
      {
        const RealT gain = ONE<RealT> / (level * level - ONE<RealT>);
        return Math::sigmoid(gain * (square - level * level));
      }

      /// Trip command of all elements
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp2<scalar_type, index_type>::alarm(const ScalarT* y) const
      {
        ScalarT waiting{ONE<RealT>};
        for (size_t k = 0; k < TIMERS; ++k)
        {
          waiting *= ONE<RealT> - Math::sigmoid(y[k] - ONE<RealT>);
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
      void Gp2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Gp2");
        const Model::ParameterReader    reader(data, "Gp2");

        trip_  = initial_values.readReal(InitialValue::trip).value_or(trip_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        flag_ = reader.readInteger(Params::flag).value_or(flag_);
        mva_  = reader.readReal(Params::mva).value_or(mva_);
        vuv_  = reader.readReal(Params::vuv).value_or(vuv_);
        tuv_  = reader.readNonNegative(Params::tuv).value_or(tuv_);
        vov_  = reader.readReal(Params::vov).value_or(vov_);
        tov_  = reader.readNonNegative(Params::tov).value_or(tov_);
        ifoc_ = reader.readReal(Params::ifoc).value_or(ifoc_);
        kfoc_ = reader.readNonNegative(Params::kfoc).value_or(kfoc_);
        afoc_ = reader.readReal(Params::afoc).value_or(afoc_);
        fof_  = reader.readReal(Params::fof).value_or(fof_);
        tof_  = reader.readNonNegative(Params::tof).value_or(tof_);
        fuf_  = reader.readReal(Params::fuf).value_or(fuf_);
        tuf_  = reader.readNonNegative(Params::tuf).value_or(tuf_);
        isoc_ = reader.readReal(Params::isoc).value_or(isoc_);
        ksoc_ = reader.readNonNegative(Params::ksoc).value_or(ksoc_);
        asoc_ = reader.readReal(Params::asoc).value_or(asoc_);
        pmtr_ = reader.readReal(Params::pmtr).value_or(pmtr_);
        tmtr_ = reader.readNonNegative(Params::tmtr).value_or(tmtr_);
        affl_ = reader.readReal(Params::affl).value_or(affl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gp2<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return alarm(y_.getData()); });
        monitor_->set(Variable::xuv, [this]
                      { return y_.getData()[XUV]; });
        monitor_->set(Variable::xov, [this]
                      { return y_.getData()[XOV]; });
        monitor_->set(Variable::xfoc, [this]
                      { return y_.getData()[XFOC]; });
        monitor_->set(Variable::xof, [this]
                      { return y_.getData()[XOF]; });
        monitor_->set(Variable::xuf, [this]
                      { return y_.getData()[XUF]; });
        monitor_->set(Variable::xsoc, [this]
                      { return y_.getData()[XSOC]; });
        monitor_->set(Variable::xmtr, [this]
                      { return y_.getData()[XMTR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gp2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<GP2_MANIFEST>({&tuv_, &tov_, &tof_, &tuf_, &tmtr_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        trips_      = static_cast<RealT>(static_cast<std::make_signed_t<IdxT>>(flag_) > 0);
        enabled_uv_ = static_cast<RealT>(vuv_ > ZERO<RealT>);
        enabled_ov_ = static_cast<RealT>(vov_ > ZERO<RealT>);
        enabled_of_ = static_cast<RealT>(fof_ > ZERO<RealT>);
        enabled_uf_ = static_cast<RealT>(fuf_ > ZERO<RealT>);
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
