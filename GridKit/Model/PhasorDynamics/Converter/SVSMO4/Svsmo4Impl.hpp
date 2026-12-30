/**
 * @file Svsmo4Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO4 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO4/Svsmo4.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO4/Svsmo4Data.hpp>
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
       * @brief Construct a SVSMO4 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo4<scalar_type, index_type>::Svsmo4(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Svsmo4InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo4ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo4CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Svsmo4<scalar_type, index_type>::~Svsmo4() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo4<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y         = y_.getData();
        auto* y_indices = y_indices_.getData();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Svsmo4SignalOutputs::ir>())
        {
          port.link(&h[IR], &h_indices[IR]);
        }
        if (auto port = ports_.out.template get<Svsmo4SignalOutputs::ii>())
        {
          port.link(&h[II], &h_indices[II]);
        }
        if (auto port = ports_.out.template get<Svsmo4SignalOutputs::qbranch>())
        {
          port.link(&h[QBRANCH], &h_indices[QBRANCH]);
        }
        if (auto port = ports_.out.template get<Svsmo4SignalOutputs::iqcmd>())
        {
          port.link(&y[IQCMD], &y_indices[IQCMD]);
        }
        return 0;
      }

      /**
       * @brief Validate the SVSMO4 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo4<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo4");

        bus_ports_.verify(checks, this->parent_);

        const RealT rated = powerBase() * static_cast<RealT>(1.0e-6);

        checks.check(MVASTAT_ >= ZERO<RealT>, "MVASTAT must be non-negative");
        checks.check(Qtsr_ <= ZERO<RealT>, "Qtsr must not be positive");
        checks.check(Flag2_ == 0 || Flag2_ == 1 || Flag2_ == 2, "Flag2 must be 0, 1 or 2");
        checks.check(Ki_ > ZERO<RealT> && Imaxc_ > ZERO<RealT> && Idbd_ > ZERO<RealT>, "Ki, Imaxc and Idbd must be positive");
        checks.check(vemin_ < ZERO<RealT> && vemax_ > ZERO<RealT>, "vemin must be negative and vemax positive");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(Kdbd_ >= ONE<RealT>, "Kdbd must be at least 1");
        checks.check(dbd_ == ZERO<RealT> || (!Flag1_ && Flag2_ == 0), "dbd must be 0 with the slow reset or a nonlinear slope");
        checks.check(ZERO<RealT> <= UV_ && UV_ < ONE<RealT>, "UV must be non-negative and less than 1");
        checks.check(OV_ == ZERO<RealT> || OV_ > ONE<RealT>, "OV must be 0 or greater than 1");
        checks.check(Icout_ < ZERO<RealT> && Icin_ > ZERO<RealT>, "Icout must be negative and Icin positive");
        checks.check(Ilin_ < ZERO<RealT> && Ilout_ > ZERO<RealT>, "Ilin must be negative and Ilout positive");
        checks.check((Icin_ - Icout_) * rated > Qtsc_, "Icin and Icout must differ by more than the capacitor current");
        checks.check((Ilout_ - Ilin_) * rated > -Qtsr_, "Ilin and Ilout must differ by more than the reactor current");
        checks.check(Vc2_ < Vc1_, "Vc2 must be less than Vc1");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");
        checks.check(tsc_ == ZERO<RealT> || tsc_ == ONE<RealT>, "tsc must be 0 or 1");
        checks.check(tsr_ == ZERO<RealT> || tsr_ == ONE<RealT>, "tsr must be 0 or 1");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo4<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Svsmo4: cannot initialize with invalid configuration\n";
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

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[IAUX] = ScalarT{iaux_};
        w_.setDataUpdated();

        this->setComponentBase(powerBase());
        bc_ = Qtsc_ * static_cast<RealT>(1.0e6) / va_component_base_;
        bl_ = Qtsr_ * static_cast<RealT>(1.0e6) / va_component_base_;

        const ScalarT ec = terminalVoltage(w[VR], w[VI]);
        const ScalarT iq = this->toComponentBase(ScalarT{qbranch_}) / ec;
        const ScalarT it = iq + this->toComponentBase(w[IAUX]);
        const ScalarT x3 = iq - (bc_ * tsc_ + bl_ * tsr_) * ec;
        if (!(Icout_ < x3 && x3 < Icin_))
        {
          Log::error() << "Svsmo4: the converter current must be between Icout and Icin\n";
          return 1;
        }
        if (!(Ilin_ < x3 && x3 < Ilout_))
        {
          Log::error() << "Svsmo4: the converter current must be between Ilin and Ilout\n";
          return 1;
        }

        y[X1]    = ec;
        y[X2]    = it;
        y[X3]    = x3;
        y[X4]    = ZERO<RealT>;
        y[X5]    = voltageError(ec, w[VREF], w[VS], it, y[X4], y[SD]);
        y[VF]    = ec;
        y[IQCMD] = iqcmd_;
        y[SC]    = tsc_;
        y[SL]    = tsr_;
        y[SP]    = ZERO<RealT>;
        y[XP]    = ZERO<RealT>;
        y[SD]    = ZERO<RealT>;
        y[XD]    = ZERO<RealT>;
        y[XOV]   = ZERO<RealT>;
        y[S]     = ZERO<RealT>;
        y[IT]    = it;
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
      int Svsmo4<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]    = in_service_;
        tag_[X2]    = in_service_;
        tag_[X3]    = in_service_;
        tag_[X4]    = in_service_;
        tag_[X5]    = in_service_;
        tag_[VF]    = in_service_;
        tag_[IQCMD] = in_service_;
        tag_[SC]    = in_service_;
        tag_[SL]    = in_service_;
        tag_[SP]    = in_service_;
        tag_[XP]    = in_service_;
        tag_[SD]    = in_service_;
        tag_[XD]    = in_service_;
        tag_[XOV]   = in_service_;
        tag_[S]     = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Svsmo4<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        this->setPublishedCurrentIndices(bus, IR, ports_.out[Svsmo4SignalOutputs::ir], ports_.out[Svsmo4SignalOutputs::ii]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo4<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo4<scalar_type, index_type>::scatter()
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
      int Svsmo4<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svsmo4<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo4<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT x3    = y[X3];
        const ScalarT x4    = y[X4];
        const ScalarT x5    = y[X5];
        const ScalarT vf    = y[VF];
        const ScalarT iqcmd = y[IQCMD];
        const ScalarT sc    = y[SC];
        const ScalarT sl    = y[SL];
        const ScalarT sp    = y[SP];
        const ScalarT xp    = y[XP];
        const ScalarT sd    = y[SD];
        const ScalarT xd    = y[XD];
        const ScalarT xov   = y[XOV];
        const ScalarT s     = y[S];
        const ScalarT it    = y[IT];

        const ScalarT x1_dot    = yp[X1];
        const ScalarT x2_dot    = yp[X2];
        const ScalarT x3_dot    = yp[X3];
        const ScalarT x4_dot    = yp[X4];
        const ScalarT x5_dot    = yp[X5];
        const ScalarT vf_dot    = yp[VF];
        const ScalarT iqcmd_dot = yp[IQCMD];
        const ScalarT sc_dot    = yp[SC];
        const ScalarT sl_dot    = yp[SL];
        const ScalarT sp_dot    = yp[SP];
        const ScalarT xp_dot    = yp[XP];
        const ScalarT sd_dot    = yp[SD];
        const ScalarT xd_dot    = yp[XD];
        const ScalarT xov_dot   = yp[XOV];
        const ScalarT s_dot     = yp[S];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT iaux = this->toComponentBase(w[IAUX]);
        const ScalarT vr   = w[VR];
        const ScalarT vi   = w[VI];

        const ScalarT ec    = terminalVoltage(vr, vi);
        const ScalarT vm    = x1 + Tc1_ * x1_dot;
        const ScalarT puv   = beyond(vf, UV_, m_uv_);
        const ScalarT pov   = beyond(vf, OV_, m_ov_);
        const ScalarT pn    = (ONE<RealT> - puv) * (ONE<RealT> - pov);
        const ScalarT pp    = pn * Math::sigmoid(sp - QUARTER<RealT>);
        const ScalarT rated = Imaxc_ * pn * (ONE<RealT> - Math::sigmoid(sp - HALF<RealT>));

        const ScalarT ed  = vref - vm;
        const ScalarT ed2 = ed * ed;
        const ScalarT pd  = Math::sigmoid(ONE<RealT> - h2_ * ed2) * Math::sigmoid(sd - QUARTER<RealT>);

        const ScalarT ev    = voltageError(vm, vref, vs, it, x4, sd);
        const ScalarT y5    = x5 + Tc2_ * x5_dot;
        const ScalarT itmax = iaux + rated + (ONE<RealT> - puv) * bc_ * ec;
        const ScalarT itmin = iaux - rated + bl_ * ec;
        const ScalarT rmax  = (itmax - x2) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rmin  = (itmin - x2) / TIME_CONSTANT_MINIMUM<RealT>;

        const ScalarT branches = capacitorCurrent(ec, vf, sc) + reactorCurrent(ec, sl);
        const ScalarT zc       = (x3 - ic_mid_) / ic_half_;
        const ScalarT zl       = (il_mid_ - x3) / il_half_;
        const ScalarT ac       = Math::sigmoid(zc + TWO<RealT> * Math::sigmoid(sc - HALF<RealT>) - ONE<RealT>);
        const ScalarT al       = Math::sigmoid(zl + TWO<RealT> * Math::sigmoid(sl - HALF<RealT>) - ONE<RealT>);

        f[X1]    = -x1_dot + (ec - x1) / Tb1_;
        f[X2]    = -x2_dot + Math::clamp(Ki_ * y5, rmin, rmax);
        f[X3]    = -x3_dot + (it - iaux - branches - x3) / To_;
        f[X4]    = -x4_dot + slow_on_ * Math::antiwindup(x4, Kir_ * bandError(it), Vrmin_, Vrmax_);
        f[X5]    = -x5_dot + (ev - x5) / Tb2_;
        f[VF]    = -vf_dot + (ec - vf) / Tfltr_;
        f[IQCMD] = -iqcmd_dot + (this->toSystemBase(it) - iqcmd) / Tcom_;
        f[SC]    = -sc_dot + (ac - sc) / LATCH_TIME<RealT>;
        f[SL]    = -sl_dot + (ONE<RealT> - (ONE<RealT> - pov) * (ONE<RealT> - al) - sl) / LATCH_TIME<RealT>;
        f[SP]    = -sp_dot + Math::latch(sp, ONE<RealT> - pn, Math::sigmoid(xp - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[XP]    = -xp_dot + timer(xp, pp, Tplld_);
        f[SD]    = -sd_dot + Math::latch(sd, Math::sigmoid(h1_ * ed2 - ONE<RealT>), Math::sigmoid(xd - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[XD]    = -xd_dot + timer(xd, pd, Tdbd_);
        f[XOV]   = -xov_dot + timer(xov, pov, Ttrip_);
        f[S]     = -s_dot + Math::latch(s, Math::sigmoid(xov - ONE<RealT>), ScalarT{0}) / LATCH_TIME<RealT>;
        f[IT]    = -it + Math::clamp(Kp_ * y5 + x2, itmin, itmax);

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo4<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT vr    = w[VR];
        const ScalarT vi    = w[VI];
        const ScalarT vf    = y[VF];
        const ScalarT ec    = terminalVoltage(vr, vi);
        const ScalarT pn    = (ONE<RealT> - beyond(vf, UV_, m_uv_)) * (ONE<RealT> - beyond(vf, OV_, m_ov_));
        const ScalarT iconv = pn * (ONE<RealT> - Math::sigmoid(y[SP] - HALF<RealT>)) * Math::clamp(y[X3], -Imaxc_, Imaxc_);
        const ScalarT iq    = (ONE<RealT> - Math::sigmoid(y[S] - HALF<RealT>)) * (iconv + capacitorCurrent(ec, vf, y[SC]) + reactorCurrent(ec, y[SL]));
        const ScalarT ratio = this->toSystemBase(iq * (ONE<RealT> / ec));

        h[IR]      = vi * ratio;
        h[II]      = -vr * ratio;
        h[QBRANCH] = this->toSystemBase(ec * iq);

        return 0;
      }

      //
      //  Private methods
      //

      /// Component power base in VA
      template <typename scalar_type, typename index_type>
      typename Svsmo4<scalar_type, index_type>::RealT Svsmo4<scalar_type, index_type>::powerBase() const
      {
        if (MVASTAT_ > ZERO<RealT>)
        {
          return MVASTAT_ * static_cast<RealT>(1.0e6);
        }
        return va_system_base_;
      }

      /// Terminal voltage magnitude
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::terminalVoltage(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// 1 when the voltage is beyond a setpoint
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::beyond(ScalarT v, RealT limit, RealT mask) const
      {
        const RealT square = limit * limit;

        return mask * Math::sigmoid((square - v * v) / (ONE<RealT> - square));
      }

      /// Rate of a normalized timer that counts while `p` is 1
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::timer(ScalarT x, ScalarT p, RealT time) const
      {
        return Math::antiwindup(x, p / time - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, ONE<RealT>);
      }

      /// Distance of the current from the slow reset band
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::bandError(ScalarT it) const
      {
        return -Math::deadband2(it, -Idbd_, Idbd_);
      }

      /// Limited voltage error of the regulator
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::voltageError(ScalarT vm, ScalarT vref, ScalarT vs, ScalarT it, ScalarT x4, ScalarT sd) const
      {
        const ScalarT slow  = Math::clamp(Kpr_ * bandError(it) + x4, Vrmin_, Vrmax_);
        const ScalarT vrefc = vref + slow_on_ * (Math::clamp(vref + slow, Vrefmin_, Vrefmax_) - vref);
        const ScalarT slope = Xc1_ + sign_on_ * (Xc2_ - Xc1_) * Math::below(it, ZERO<RealT>)
                              + nl_on_ * ((Xc2_ - Xc1_) * Math::below(vm, Vc1_) + (Xc3_ - Xc2_) * Math::below(vm, Vc2_));

        return (ONE<RealT> - m_dbd_ + m_dbd_ * Math::sigmoid(sd - HALF<RealT>)) * Math::clamp(vrefc + vs - vm - it * slope, vemin_, vemax_);
      }

      /// Current of the thyristor switched capacitor
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::capacitorCurrent(ScalarT ec, ScalarT vf, ScalarT sc) const
      {
        return bc_ * ec * (ONE<RealT> - beyond(vf, UV_, m_uv_)) * Math::sigmoid(sc - HALF<RealT>);
      }

      /// Current of the thyristor switched reactor
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo4<scalar_type, index_type>::reactorCurrent(ScalarT ec, ScalarT sl) const
      {
        return bl_ * ec * Math::sigmoid(sl - HALF<RealT>);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo4<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo4");
        const Model::ParameterReader    reader(data, "Svsmo4");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir_ = initial_values.requireReal(InitialValue::ir);
          ii_ = initial_values.requireReal(InitialValue::ii);
        }
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        iqcmd_   = initial_values.requireReal(InitialValue::iqcmd);
        iaux_    = initial_values.readReal(InitialValue::iaux).value_or(iaux_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        tsc_     = initial_values.requireReal(InitialValue::tsc);
        tsr_     = initial_values.requireReal(InitialValue::tsr);

        MVASTAT_ = reader.readReal(Params::MVASTAT).value_or(MVASTAT_);
        Flag1_   = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_   = reader.readInteger(Params::Flag2).value_or(Flag2_);
        Tc1_     = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_     = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readReal(Params::Ki).value_or(Ki_);
        vemax_   = reader.readReal(Params::vemax).value_or(vemax_);
        vemin_   = reader.readReal(Params::vemin).value_or(vemin_);
        Imaxc_   = reader.readReal(Params::Imaxc).value_or(Imaxc_);
        dbd_     = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Kdbd_    = reader.readReal(Params::Kdbd).value_or(Kdbd_);
        Tdbd_    = reader.readNonNegative(Params::Tdbd).value_or(Tdbd_);
        Kpr_     = reader.readNonNegative(Params::Kpr).value_or(Kpr_);
        Kir_     = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Idbd_    = reader.readReal(Params::Idbd).value_or(Idbd_);
        Vrmax_   = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_   = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        UV_      = reader.readReal(Params::UV).value_or(UV_);
        OV_      = reader.readReal(Params::OV).value_or(OV_);
        Ttrip_   = reader.readNonNegative(Params::Ttrip).value_or(Ttrip_);
        Tplld_   = reader.readNonNegative(Params::Tplld).value_or(Tplld_);
        Icin_    = reader.readReal(Params::Icin).value_or(Icin_);
        Icout_   = reader.readReal(Params::Icout).value_or(Icout_);
        Ilin_    = reader.readReal(Params::Ilin).value_or(Ilin_);
        Ilout_   = reader.readReal(Params::Ilout).value_or(Ilout_);
        Xc1_     = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_     = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_     = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        Vc1_     = reader.readReal(Params::Vc1).value_or(Vc1_);
        Vc2_     = reader.readReal(Params::Vc2).value_or(Vc2_);
        Tc2_     = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_     = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        To_      = reader.readNonNegative(Params::To).value_or(To_);
        Tfltr_   = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Tcom_    = reader.readNonNegative(Params::Tcom).value_or(Tcom_);
        Qtsc_    = reader.readNonNegative(Params::Qtsc).value_or(Qtsc_);
        Qtsr_    = reader.readReal(Params::Qtsr).value_or(Qtsr_);
        Vrefmin_ = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_ = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo4<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::it, [this]
                      { return y_.getData()[IT]; });
        monitor_->set(Variable::iconv, [this]
                      { return y_.getData()[X3]; });
        monitor_->set(Variable::icap, [this]
                      { return capacitorCurrent(terminalVoltage(w_.getData()[VR], w_.getData()[VI]), y_.getData()[VF], y_.getData()[SC]); });
        monitor_->set(Variable::iind, [this]
                      { return reactorCurrent(terminalVoltage(w_.getData()[VR], w_.getData()[VI]), y_.getData()[SL]); });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo4<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SVSMO4_MANIFEST>({&Tb1_, &Tdbd_, &Ttrip_, &Tplld_, &Tb2_, &To_, &Tfltr_, &Tcom_});

        this->setComponentBase(powerBase());

        ic_mid_  = HALF<RealT> * (Icin_ + Icout_);
        il_mid_  = HALF<RealT> * (Ilin_ + Ilout_);
        ic_half_ = HALF<RealT> * (Icin_ - Icout_);
        il_half_ = HALF<RealT> * (Ilout_ - Ilin_);
        sign_on_ = static_cast<RealT>(Flag2_ == 1);
        nl_on_   = static_cast<RealT>(Flag2_ == 2);
        slow_on_ = static_cast<RealT>(Flag1_);
        m_uv_    = static_cast<RealT>(UV_ > ZERO<RealT>);
        m_ov_    = static_cast<RealT>(OV_ > ZERO<RealT>);
        m_dbd_   = static_cast<RealT>(dbd_ > ZERO<RealT>);
        if (dbd_ > ZERO<RealT>)
        {
          h1_ = ONE<RealT> / (dbd_ * dbd_);
          h2_ = Kdbd_ * Kdbd_ * h1_;
        }
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
