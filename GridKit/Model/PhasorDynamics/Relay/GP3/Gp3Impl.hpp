/**
 * @file Gp3Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the GP3 relay model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP3/Gp3.hpp>
#include <GridKit/Model/PhasorDynamics/Relay/GP3/Gp3Data.hpp>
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
       * @brief Construct a GP3 relay from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Gp3<scalar_type, index_type>::Gp3(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Gp3InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Gp3ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Gp3CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Gp3<scalar_type, index_type>::~Gp3() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Gp3<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Gp3SignalOutputs::trip>())
        {
          port.link(&y[S], &y_indices[S]);
        }
        return 0;
      }

      /**
       * @brief Validate the GP3 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Gp3<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Gp3");

        bus_ports_.verify(checks, this->parent_);

        checks.check(flag1_ == 0 || flag1_ == 1, "flag1 must be 0 or 1");
        checks.check(flag2_ == 1, "flag2 must be 1");
        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(vhz_ == ZERO<RealT> || vhz_ > ONE<RealT>, "vhz must be 0 or greater than 1");
        checks.check(vov_ == ZERO<RealT> || vov_ > ONE<RealT>, "vov must be 0 or greater than 1");
        checks.check(fof_ == ZERO<RealT> || fof_ > ONE<RealT>, "fof must be 0 or greater than 1");
        checks.check(ZERO<RealT> <= vuv_ && vuv_ < ONE<RealT>, "vuv must be at least 0 and below 1");
        checks.check(ZERO<RealT> <= fuf_ && fuf_ < ONE<RealT>, "fuf must be at least 0 and below 1");
        checks.check(pmtr_ < ZERO<RealT> && Xoff_ < ZERO<RealT>, "pmtr and Xoff must be negative");
        checks.check(Xz1_ > ZERO<RealT>, "Xz1 must be positive");
        checks.check(Xz2_ > ZERO<RealT>, "Xz2 must be positive");
        checks.check(ioc_ > ZERO<RealT>, "ioc must be positive");
        checks.check(koc_ > ZERO<RealT>, "koc must be positive");
        checks.check(poc_ > ZERO<RealT>, "poc must be positive");
        checks.check(delp_ > ZERO<RealT>, "delp must be positive");
        checks.check(ifoc_ > ZERO<RealT>, "ifoc must be positive");
        checks.check(ports_.out.template get<Gp3SignalOutputs::trip>().connected(), "trip output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Gp3<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Gp3: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        w[OMEGA] = ScalarT{speed_};
        w[PMECH] = ScalarT{pmech_};
        w[PELEC] = ScalarT{pelec_};
        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[IFD]   = ScalarT{ifd_};
        w_.setDataUpdated();

        y[XVHZ] = ZERO<RealT>;
        y[XUV]  = ZERO<RealT>;
        y[XOV]  = ZERO<RealT>;
        y[XMTR] = ZERO<RealT>;
        y[XZ1]  = ZERO<RealT>;
        y[XZ2]  = ZERO<RealT>;
        y[XOF]  = ZERO<RealT>;
        y[XUF]  = ZERO<RealT>;
        y[XPLU] = ZERO<RealT>;
        y[XFOC] = ZERO<RealT>;
        y[XSOC] = ZERO<RealT>;
        y[SV]   = beyond(w[VR] * w[VR] + w[VI] * w[VI], V_BLK);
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
      int Gp3<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), true);
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Gp3<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Gp3<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Gp3<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Gp3<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Gp3<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xvhz = y[XVHZ];
        const ScalarT xuv  = y[XUV];
        const ScalarT xov  = y[XOV];
        const ScalarT xmtr = y[XMTR];
        const ScalarT xz1  = y[XZ1];
        const ScalarT xz2  = y[XZ2];
        const ScalarT xof  = y[XOF];
        const ScalarT xuf  = y[XUF];
        const ScalarT xplu = y[XPLU];
        const ScalarT xfoc = y[XFOC];
        const ScalarT xsoc = y[XSOC];
        const ScalarT sv   = y[SV];
        const ScalarT s    = y[S];

        const ScalarT xvhz_dot = yp[XVHZ];
        const ScalarT xuv_dot  = yp[XUV];
        const ScalarT xov_dot  = yp[XOV];
        const ScalarT xmtr_dot = yp[XMTR];
        const ScalarT xz1_dot  = yp[XZ1];
        const ScalarT xz2_dot  = yp[XZ2];
        const ScalarT xof_dot  = yp[XOF];
        const ScalarT xuf_dot  = yp[XUF];
        const ScalarT xplu_dot = yp[XPLU];
        const ScalarT xfoc_dot = yp[XFOC];
        const ScalarT xsoc_dot = yp[XSOC];
        const ScalarT sv_dot   = yp[SV];
        const ScalarT s_dot    = yp[S];

        const ScalarT omega = w[OMEGA];
        const ScalarT pmech = this->toComponentBase(w[PMECH]);
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT ifd   = w[IFD];
        const ScalarT vr    = w[VR];
        const ScalarT vi    = w[VI];

        const ScalarT v2     = vr * vr + vi * vi;
        const ScalarT speed2 = (ONE<RealT> + omega) * (ONE<RealT> + omega);
        const ScalarT ip2    = ioc_ * ioc_ * Math::clamp(v2, QUARTER<RealT> * QUARTER<RealT>, ONE<RealT>);
        const ScalarT dsoc   = (ir * ir + ii * ii) * (ONE<RealT> / ip2) - ONE<RealT>;
        const ScalarT dvhz   = (v2 - vhz_ * vhz_ * speed2) / (vhz_ * vhz_ - ONE<RealT>);

        const ScalarT pvhz = enabled_vhz_ * Math::sigmoid(dvhz);
        const ScalarT puv  = enabled_uv_ * beyond(v2, vuv_);
        const ScalarT pov  = enabled_ov_ * beyond(v2, vov_);
        const ScalarT pmtr = Math::sigmoid(pelec / pmtr_ - ONE<RealT>);
        const ScalarT pz1  = Math::sigmoid(lossOfField(w, Xz1_, Xc1_));
        const ScalarT pz2  = Math::sigmoid(lossOfField(w, Xz2_, Xc2_));
        const ScalarT pof  = (ONE<RealT> - sv) * enabled_of_ * beyond(speed2, fof_);
        const ScalarT puf  = (ONE<RealT> - sv) * enabled_uf_ * beyond(speed2, fuf_);
        const ScalarT pplu = Math::sigmoid((pmech - pelec) / delp_ - ONE<RealT>);
        const ScalarT pfoc = Math::sigmoid(ifd / ifoc_ - ONE<RealT>);
        const ScalarT psoc = Math::sigmoid(dsoc);

        const ScalarT excess = psoc * dsoc;
        const ScalarT m      = std::exp(HALF<RealT> * poc_ * std::log(ONE<RealT> + excess)) - ONE<RealT>;
        const ScalarT slope  = xsoc / std::sqrt(xsoc * xsoc + DELTA_X * DELTA_X) / troc_;
        const ScalarT fsoc   = m * (ONE<RealT> / (koc_ + boc_ * Math::ramp(m))) + (dsoc - excess) * slope;
        const ScalarT normal = Math::sigmoid((v2 - V_REL * V_REL) / (ONE<RealT> - V_REL * V_REL));

        f[XVHZ] = -xvhz_dot + timer(xvhz, pvhz, pvhz / tvhz_);
        f[XUV]  = -xuv_dot + timer(xuv, puv, puv / tvuv_);
        f[XOV]  = -xov_dot + timer(xov, pov, pov / tvov_);
        f[XMTR] = -xmtr_dot + timer(xmtr, pmtr, pmtr / tpmr_);
        f[XZ1]  = -xz1_dot + timer(xz1, pz1, pz1 / tz1_);
        f[XZ2]  = -xz2_dot + timer(xz2, pz2, pz2 / tz2_);
        f[XOF]  = -xof_dot + timer(xof, pof, pof / tof_);
        f[XUF]  = -xuf_dot + timer(xuf, puf, puf / tuf_);
        f[XPLU] = -xplu_dot + timer(xplu, pplu, pplu / tdelp_);
        f[XFOC] = -xfoc_dot + timer(xfoc, pfoc, pfoc / tfoc_);
        f[XSOC] = -xsoc_dot + Math::antiwindup(xsoc, fsoc, ZERO<RealT>, ONE<RealT>);
        f[SV]   = -sv_dot + Math::latch(sv, beyond(v2, V_BLK), normal) / LATCH_TIME<RealT>;
        f[S]    = -s_dot + Math::latch(s, trips_ * alarm(y), ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      //
      //  Private methods
      //

      /// Rate of a timer that advances at `drive` while `p` is one and resets at zero
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp3<scalar_type, index_type>::timer(ScalarT x, ScalarT p, ScalarT drive) const
      {
        return Math::antiwindup(x, drive - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, ONE<RealT>);
      }

      /// One when the square of a quantity is beyond a level away from one
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp3<scalar_type, index_type>::beyond(ScalarT square, RealT level) const
      {
        const RealT gain = ONE<RealT> / (level * level - ONE<RealT>);
        return Math::sigmoid(gain * (square - level * level));
      }

      /// Trip command of all elements
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp3<scalar_type, index_type>::alarm(const ScalarT* y) const
      {
        ScalarT waiting{ONE<RealT>};
        for (size_t k = 0; k < TIMERS; ++k)
        {
          waiting *= ONE<RealT> - Math::sigmoid(y[k] - ONE<RealT>);
        }
        return ONE<RealT> - waiting;
      }

      /// Margin inside a loss-of-field circle multiplied by the squared current
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Gp3<scalar_type, index_type>::lossOfField(const ScalarT* w, RealT diameter, RealT center) const
      {
        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);
        const ScalarT dr = w[VR] + center * ii;
        const ScalarT di = w[VI] - center * ir;
        return QUARTER<RealT> * diameter * diameter * (ir * ir + ii * ii) - dr * dr - di * di;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Gp3<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Gp3");
        const Model::ParameterReader    reader(data, "Gp3");

        trip_  = initial_values.readReal(InitialValue::trip).value_or(trip_);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pmech_ = initial_values.readReal(InitialValue::pmech).value_or(pmech_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        flag1_ = reader.readInteger(Params::flag1).value_or(flag1_);
        flag2_ = reader.readInteger(Params::flag2).value_or(flag2_);
        mva_   = reader.readReal(Params::mva).value_or(mva_);
        vhz_   = reader.readReal(Params::vhz).value_or(vhz_);
        tvhz_  = reader.readNonNegative(Params::tvhz).value_or(tvhz_);
        vuv_   = reader.readReal(Params::vuv).value_or(vuv_);
        tvuv_  = reader.readNonNegative(Params::tvuv).value_or(tvuv_);
        vov_   = reader.readReal(Params::vov).value_or(vov_);
        tvov_  = reader.readNonNegative(Params::tvov).value_or(tvov_);
        pmtr_  = reader.readReal(Params::pmtr).value_or(pmtr_);
        tpmr_  = reader.readNonNegative(Params::tpmr).value_or(tpmr_);
        Xz1_   = reader.readReal(Params::Xz1).value_or(Xz1_);
        Xz2_   = reader.readReal(Params::Xz2).value_or(Xz2_);
        Xoff_  = reader.readReal(Params::Xoff).value_or(Xoff_);
        tz1_   = reader.readNonNegative(Params::tz1).value_or(tz1_);
        tz2_   = reader.readNonNegative(Params::tz2).value_or(tz2_);
        ioc_   = reader.readReal(Params::ioc).value_or(ioc_);
        koc_   = reader.readNonNegative(Params::koc).value_or(koc_);
        boc_   = reader.readNonNegative(Params::boc).value_or(boc_);
        poc_   = reader.readReal(Params::poc).value_or(poc_);
        troc_  = reader.readNonNegative(Params::troc).value_or(troc_);
        fof_   = reader.readReal(Params::fof).value_or(fof_);
        tof_   = reader.readNonNegative(Params::tof).value_or(tof_);
        fuf_   = reader.readReal(Params::fuf).value_or(fuf_);
        tuf_   = reader.readNonNegative(Params::tuf).value_or(tuf_);
        delp_  = reader.readReal(Params::delp).value_or(delp_);
        tdelp_ = reader.readNonNegative(Params::tdelp).value_or(tdelp_);
        ifoc_  = reader.readReal(Params::ifoc).value_or(ifoc_);
        tfoc_  = reader.readNonNegative(Params::tfoc).value_or(tfoc_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Gp3<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
        monitor_->set(Variable::alarm, [this]
                      { return alarm(y_.getData()); });
        monitor_->set(Variable::xvhz, [this]
                      { return y_.getData()[XVHZ]; });
        monitor_->set(Variable::xuv, [this]
                      { return y_.getData()[XUV]; });
        monitor_->set(Variable::xov, [this]
                      { return y_.getData()[XOV]; });
        monitor_->set(Variable::xmtr, [this]
                      { return y_.getData()[XMTR]; });
        monitor_->set(Variable::xz1, [this]
                      { return y_.getData()[XZ1]; });
        monitor_->set(Variable::xz2, [this]
                      { return y_.getData()[XZ2]; });
        monitor_->set(Variable::xsoc, [this]
                      { return y_.getData()[XSOC]; });
        monitor_->set(Variable::xof, [this]
                      { return y_.getData()[XOF]; });
        monitor_->set(Variable::xuf, [this]
                      { return y_.getData()[XUF]; });
        monitor_->set(Variable::xplu, [this]
                      { return y_.getData()[XPLU]; });
        monitor_->set(Variable::xfoc, [this]
                      { return y_.getData()[XFOC]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Gp3<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<GP3_MANIFEST>({&tvhz_, &tvuv_, &tvov_, &tpmr_, &tz1_, &tz2_, &tof_, &tuf_, &tdelp_, &tfoc_, &troc_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
        trips_       = static_cast<RealT>(flag1_ == 1);
        enabled_vhz_ = static_cast<RealT>(vhz_ > ZERO<RealT>);
        enabled_uv_  = static_cast<RealT>(vuv_ > ZERO<RealT>);
        enabled_ov_  = static_cast<RealT>(vov_ > ZERO<RealT>);
        enabled_of_  = static_cast<RealT>(fof_ > ZERO<RealT>);
        enabled_uf_  = static_cast<RealT>(fuf_ > ZERO<RealT>);
        Xc1_         = Xoff_ - HALF<RealT> * Xz1_;
        Xc2_         = Xoff_ - HALF<RealT> * Xz2_;
      }
    } // namespace Relay
  } // namespace PhasorDynamics
} // namespace GridKit
