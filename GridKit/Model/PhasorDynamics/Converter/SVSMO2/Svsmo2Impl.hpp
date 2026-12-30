/**
 * @file Svsmo2Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVSMO2 converter model.
 */

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO2/Svsmo2.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVSMO2/Svsmo2Data.hpp>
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
       * @brief Construct a SVSMO2 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svsmo2<scalar_type, index_type>::Svsmo2(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Svsmo2InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo2ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Svsmo2CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Svsmo2<scalar_type, index_type>::~Svsmo2() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svsmo2<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<Svsmo2SignalOutputs::ir>())
        {
          port.link(&h[IR], &h_indices[IR]);
        }
        if (auto port = ports_.out.template get<Svsmo2SignalOutputs::ii>())
        {
          port.link(&h[II], &h_indices[II]);
        }
        if (auto port = ports_.out.template get<Svsmo2SignalOutputs::qbranch>())
        {
          port.link(&h[QBRANCH], &h_indices[QBRANCH]);
        }
        return 0;
      }

      /**
       * @brief Validate the SVSMO2 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svsmo2<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svsmo2");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(!Flag1_, "Flag1 must be 0; mechanically switched shunts are not modeled");
        checks.check(Tshrt_ == ZERO<RealT>, "Tshrt must be zero; the short-term rating is not modeled");
        checks.check(ZERO<RealT> <= UV1_ && UV1_ < ONE<RealT>, "UV1 must be non-negative and less than 1");
        checks.check(ZERO<RealT> <= UV2_ && UV2_ < ONE<RealT>, "UV2 must be non-negative and less than 1");
        checks.check(ZERO<RealT> <= UVT_ && UVT_ < ONE<RealT>, "UVT must be non-negative and less than 1");
        checks.check(OV1_ == ZERO<RealT> || OV1_ > ONE<RealT>, "OV1 must be 0 or greater than 1");
        checks.check(OV2_ == ZERO<RealT> || OV2_ > ONE<RealT>, "OV2 must be 0 or greater than 1");
        checks.check(Vdbd1_ == ZERO<RealT> || (!Flag2_ && slow_on_ == ZERO<RealT>), "Vdbd1 must be 0 with a piecewise linear slope or the slow regulator");
        checks.check(Vdbd1_ == ZERO<RealT> || (ZERO<RealT> < Vdbd2_ && Vdbd2_ <= Vdbd1_), "Vdbd2 must be positive and not above Vdbd1");
        checks.check(Kiv_ > ZERO<RealT>, "Kiv must be positive");
        checks.check(dbe_ > ZERO<RealT> && dbb_ > ZERO<RealT>, "dbe and dbb must be positive");
        checks.check(Vlow_ < Vup_, "Vlow must be less than Vup");
        checks.check(Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT>, "Vemin must be negative and Vemax positive");
        checks.check(Vrmin_ < ZERO<RealT> && Vrmax_ > ZERO<RealT>, "Vrmin must be negative and Vrmax positive");
        checks.check(Bsis_ < Bscs_, "Bsis must be less than Bscs");
        checks.check(Vrefmin_ < Vrefmax_, "Vrefmin must be less than Vrefmax");
        checks.check(bmin_ <= UVSBmax_ && UVSBmax_ <= bmax_, "UVSBmax must be between the lowest and the highest level");
        for (size_t j = 0; j < LEVELS; ++j)
        {
          checks.check(step_[j] == ZERO<RealT> || step_[j] > TWO<RealT> * dbb_, "Levels must differ by more than twice dbb");
        }

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svsmo2<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Svsmo2: cannot initialize with invalid configuration\n";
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
        w_.setDataUpdated();

        const ScalarT ec   = terminalVoltage(w[VR], w[VI]);
        const ScalarT bsvc = this->toComponentBase(ScalarT{qbranch_}) / (ec * ec);

        ScalarT table{bmin_};
        for (size_t j = 0; j < LEVELS; ++j)
        {
          y[S1 + j]  = static_cast<RealT>(bsvc > mid_[j]);
          table     += step_[j] * y[S1 + j];
        }
        if (!(std::abs(bsvc - table) < dbb_))
        {
          Log::error() << "Svsmo2: qbranch must correspond to a level of the look-up table\n";
          return 1;
        }

        y[X1]   = ec;
        y[X2]   = bcmd_;
        y[BSVC] = bsvc;
        y[X4]   = ZERO<RealT>;
        y[X5]   = voltageError(ec, reference(w[VREF], bsvc, y[X4]) + w[VS], bsvc, ScalarT{0});
        y[XUV1] = ZERO<RealT>;
        y[XUVT] = ZERO<RealT>;
        y[XOV1] = ZERO<RealT>;
        y[XOV2] = ZERO<RealT>;
        y[SP]   = ZERO<RealT>;
        y[XP]   = ZERO<RealT>;
        y[SD]   = ZERO<RealT>;
        y[XD]   = ZERO<RealT>;
        y[S]    = ZERO<RealT>;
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
      int Svsmo2<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = in_service_;
        tag_[X2]   = in_service_;
        tag_[BSVC] = in_service_;
        tag_[X4]   = in_service_;
        tag_[X5]   = in_service_;
        for (size_t j = 0; j < LEVELS; ++j)
        {
          tag_[S1 + j] = in_service_;
        }
        tag_[XUV1] = in_service_;
        tag_[XUVT] = in_service_;
        tag_[XOV1] = in_service_;
        tag_[XOV2] = in_service_;
        tag_[SP]   = in_service_;
        tag_[XP]   = in_service_;
        tag_[SD]   = in_service_;
        tag_[XD]   = in_service_;
        tag_[S]    = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Svsmo2<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        this->setPublishedCurrentIndices(bus, IR, ports_.out[Svsmo2SignalOutputs::ir], ports_.out[Svsmo2SignalOutputs::ii]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::scatter()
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
      int Svsmo2<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Svsmo2<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo2<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT bsvc = y[BSVC];
        const ScalarT x4   = y[X4];
        const ScalarT x5   = y[X5];
        const ScalarT xuv1 = y[XUV1];
        const ScalarT xuvt = y[XUVT];
        const ScalarT xov1 = y[XOV1];
        const ScalarT xov2 = y[XOV2];
        const ScalarT sp   = y[SP];
        const ScalarT xp   = y[XP];
        const ScalarT sd   = y[SD];
        const ScalarT xd   = y[XD];
        const ScalarT s    = y[S];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT bsvc_dot = yp[BSVC];
        const ScalarT x4_dot   = yp[X4];
        const ScalarT x5_dot   = yp[X5];
        const ScalarT xuv1_dot = yp[XUV1];
        const ScalarT xuvt_dot = yp[XUVT];
        const ScalarT xov1_dot = yp[XOV1];
        const ScalarT xov2_dot = yp[XOV2];
        const ScalarT sp_dot   = yp[SP];
        const ScalarT xp_dot   = yp[XP];
        const ScalarT sd_dot   = yp[SD];
        const ScalarT xd_dot   = yp[XD];
        const ScalarT s_dot    = yp[S];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vr   = w[VR];
        const ScalarT vi   = w[VI];

        const ScalarT ec   = terminalVoltage(vr, vi);
        const ScalarT vm   = x1 + Tc1_ * x1_dot;
        const ScalarT puv1 = beyond(vm, UV1_, m_uv1_);
        const ScalarT pov1 = beyond(vm, OV1_, m_ov1_);
        const ScalarT blim = capacitiveLimit(puv1, beyond(vm, UV2_, m_uv2_), pov1, sp);
        const ScalarT pp   = (ONE<RealT> - puv1) * Math::sigmoid(sp - QUARTER<RealT>);

        const ScalarT vrefc = reference(vref, bsvc, x4);
        const ScalarT ed    = vref - vm;
        const ScalarT ed2   = ed * ed;
        const ScalarT pd    = Math::sigmoid(ONE<RealT> - h2_ * ed2) * Math::sigmoid(sd - QUARTER<RealT>);

        const ScalarT ev   = voltageError(vm, vrefc + vs, bsvc, sd);
        const ScalarT y5   = x5 + Tc2_ * x5_dot;
        const ScalarT bord = susceptanceOrder(y5, x2, blim);
        const ScalarT rmax = (blim - x2) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rmin = (bmin_ - x2) / TIME_CONSTANT_MINIMUM<RealT>;

        const ScalarT end1 = Math::sigmoid(xov1 - ONE<RealT>);
        const ScalarT end2 = Math::sigmoid(xov2 - ONE<RealT>);
        const ScalarT trip = ONE<RealT> - (ONE<RealT> - Math::sigmoid(xuvt - ONE<RealT>)) * (ONE<RealT> - end1) * (ONE<RealT> - end2);

        ScalarT table{bmin_};
#pragma GCC unroll 15
        for (size_t j = 0; j < LEVELS; ++j)
        {
          const ScalarT level = y[S1 + j];
          const ScalarT on    = Math::sigmoid(level - HALF<RealT>);
          const ScalarT order = Math::sigmoid((bord - mid_[j]) / dbb_ + TWO<RealT> * on - ONE<RealT>);

          f[S1 + j]  = -yp[S1 + j] + (order - level) / LATCH_TIME<RealT>;
          table     += step_[j] * on;
        }

        f[X1]   = -x1_dot + (ec - x1) / Tb1_;
        f[X2]   = -x2_dot + Math::clamp(Kiv_ * y5, rmin, rmax);
        f[BSVC] = -bsvc_dot + (table - bsvc) / T2_;
        f[X4]   = -x4_dot + slow_on_ * Math::antiwindup(x4, Kis_ * bandError(bsvc), Vrmin_, Vrmax_);
        f[X5]   = -x5_dot + (ev - x5) / Tb2_;
        f[XUV1] = -xuv1_dot + timer(xuv1, puv1, UVtm1_);
        f[XUVT] = -xuvt_dot + timer(xuvt, beyond(vm, UVT_, m_uvt_), UVtm2_);
        f[XOV1] = -xov1_dot + timer(xov1, pov1, OVtm1_);
        f[XOV2] = -xov2_dot + timer(xov2, beyond(vm, OV2_, m_ov2_), OVtm2_);
        f[SP]   = -sp_dot + Math::latch(sp, Math::sigmoid(xuv1 - ONE<RealT>), Math::sigmoid(xp - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[XP]   = -xp_dot + timer(xp, pp, PLLdelay_);
        f[SD]   = -sd_dot + Math::latch(sd, Math::sigmoid(h1_ * ed2 - ONE<RealT>), Math::sigmoid(xd - ONE<RealT>)) / LATCH_TIME<RealT>;
        f[XD]   = -xd_dot + timer(xd, pd, Tdbd_);
        f[S]    = -s_dot + Math::latch(s, trip, ScalarT{0}) / LATCH_TIME<RealT>;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Svsmo2<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        const ScalarT vr  = w[VR];
        const ScalarT vi  = w[VI];
        const ScalarT bon = this->toSystemBase(y[BSVC] * (ONE<RealT> - Math::sigmoid(y[S] - HALF<RealT>)));

        h[IR]      = vi * bon;
        h[II]      = -vr * bon;
        h[QBRANCH] = (vr * vr + vi * vi) * bon;

        return 0;
      }

      //
      //  Private methods
      //

      /// Terminal voltage magnitude
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::terminalVoltage(ScalarT vr, ScalarT vi) const
      {
        return std::sqrt(vr * vr + vi * vi + std::numeric_limits<RealT>::min());
      }

      /// 1 when the voltage is beyond a setpoint
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::beyond(ScalarT v, RealT limit, RealT mask) const
      {
        const RealT square = limit * limit;

        return mask * Math::sigmoid((square - v * v) / (ONE<RealT> - square));
      }

      /// Rate of a normalized timer that counts while `p` is 1
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::timer(ScalarT x, ScalarT p, RealT time) const
      {
        return Math::antiwindup(x, p / time - (ONE<RealT> - p) * x / TIMER_RESET_TIME<RealT>, ZERO<RealT>, ONE<RealT>);
      }

      /// Capacitive limit of the voltage strategies
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::capacitiveLimit(ScalarT puv1, ScalarT puv2, ScalarT pov1, ScalarT sp) const
      {
        const ScalarT normal = (ONE<RealT> - puv1) * (ONE<RealT> - Math::sigmoid(sp - HALF<RealT>));

        return bmin_ + (ONE<RealT> - pov1) * (ONE<RealT> - puv2) * (UVSBmax_ - bmin_ + normal * (bmax_ - UVSBmax_));
      }

      /// Distance of the susceptance from the slow regulator band
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::bandError(ScalarT bsvc) const
      {
        return -Math::deadband2(bsvc, blo_, bhi_);
      }

      /// Reference with the slow regulator
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::reference(ScalarT vref, ScalarT bsvc, ScalarT x4) const
      {
        const ScalarT slow = Math::clamp(Kps_ * bandError(bsvc) + x4, Vrmin_, Vrmax_);

        return vref + slow_on_ * (Math::clamp(vref + slow, Vrefmin_, Vrefmax_) - vref);
      }

      /// Limited voltage error of the regulator
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::voltageError(ScalarT vm, ScalarT vrefs, ScalarT bsvc, ScalarT sd) const
      {
        const ScalarT slope   = Xc1_ + nl_on_ * ((Xc3_ - Xc2_) * Math::below(vm, Vlow_) + (Xc2_ - Xc1_) * Math::below(vm, Vup_));
        const ScalarT error   = (vrefs - vm - vm * bsvc * slope) / dbe_;
        const ScalarT limited = Math::linseg(error, ONE<RealT>, ONE<RealT> + Vemax_ / dbe_, Vemax_)
                                + Math::linseg(-error, ONE<RealT>, ONE<RealT> - Vemin_ / dbe_, Vemin_);

        return (ONE<RealT> - m_dbd_ + m_dbd_ * Math::sigmoid(sd - HALF<RealT>)) * limited;
      }

      /// Susceptance order of the voltage regulator
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Svsmo2<scalar_type, index_type>::susceptanceOrder(ScalarT y5, ScalarT x2, ScalarT blim) const
      {
        return Math::clamp(Kpv_ * y5 + x2, bmin_, blim);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svsmo2");
        const Model::ParameterReader    reader(data, "Svsmo2");

        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        if (in_service_)
        {
          ir_ = initial_values.requireReal(InitialValue::ir);
          ii_ = initial_values.requireReal(InitialValue::ii);
        }
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        bcmd_    = initial_values.requireReal(InitialValue::bcmd);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        UVSBmax_  = reader.readReal(Params::UVSBmax).value_or(UVSBmax_);
        UV1_      = reader.readReal(Params::UV1).value_or(UV1_);
        UV2_      = reader.readReal(Params::UV2).value_or(UV2_);
        UVT_      = reader.readReal(Params::UVT).value_or(UVT_);
        OV1_      = reader.readReal(Params::OV1).value_or(OV1_);
        OV2_      = reader.readReal(Params::OV2).value_or(OV2_);
        UVtm1_    = reader.readNonNegative(Params::UVtm1).value_or(UVtm1_);
        UVtm2_    = reader.readNonNegative(Params::UVtm2).value_or(UVtm2_);
        OVtm1_    = reader.readNonNegative(Params::OVtm1).value_or(OVtm1_);
        OVtm2_    = reader.readNonNegative(Params::OVtm2).value_or(OVtm2_);
        Flag1_    = reader.readBool(Params::Flag1).value_or(Flag1_);
        Flag2_    = reader.readBool(Params::Flag2).value_or(Flag2_);
        Xc1_      = reader.readNonNegative(Params::Xc1).value_or(Xc1_);
        Xc2_      = reader.readNonNegative(Params::Xc2).value_or(Xc2_);
        Xc3_      = reader.readNonNegative(Params::Xc3).value_or(Xc3_);
        Vup_      = reader.readReal(Params::Vup).value_or(Vup_);
        Vlow_     = reader.readReal(Params::Vlow).value_or(Vlow_);
        Tc1_      = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_      = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_      = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_      = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Kpv_      = reader.readNonNegative(Params::Kpv).value_or(Kpv_);
        Kiv_      = reader.readReal(Params::Kiv).value_or(Kiv_);
        Vemax_    = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_    = reader.readReal(Params::Vemin).value_or(Vemin_);
        T2_       = reader.readNonNegative(Params::T2).value_or(T2_);
        Tshrt_    = reader.readNonNegative(Params::Tshrt).value_or(Tshrt_);
        Kps_      = reader.readNonNegative(Params::Kps).value_or(Kps_);
        Kis_      = reader.readNonNegative(Params::Kis).value_or(Kis_);
        Vrmax_    = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_    = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vdbd1_    = reader.readNonNegative(Params::Vdbd1).value_or(Vdbd1_);
        Vdbd2_    = reader.readReal(Params::Vdbd2).value_or(Vdbd2_);
        Tdbd_     = reader.readNonNegative(Params::Tdbd).value_or(Tdbd_);
        PLLdelay_ = reader.readNonNegative(Params::PLLdelay).value_or(PLLdelay_);
        Eps_      = reader.readNonNegative(Params::Eps).value_or(Eps_);
        Bscs_     = reader.readReal(Params::Bscs).value_or(Bscs_);
        Bsis_     = reader.readReal(Params::Bsis).value_or(Bsis_);
        dbe_      = reader.readReal(Params::dbe).value_or(dbe_);
        dbb_      = reader.readReal(Params::dbb).value_or(dbb_);
        Qbr1_     = reader.readReal(Params::Qbr1).value_or(Qbr1_);
        Qbr2_     = reader.readReal(Params::Qbr2).value_or(Qbr2_);
        Qbr3_     = reader.readReal(Params::Qbr3).value_or(Qbr3_);
        Qbr4_     = reader.readReal(Params::Qbr4).value_or(Qbr4_);
        Vrefmin_  = reader.readReal(Params::Vrefmin).value_or(Vrefmin_);
        Vrefmax_  = reader.readReal(Params::Vrefmax).value_or(Vrefmax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[BSVC]; });
        monitor_->set(
            Variable::bord,
            [this]
            {
              const auto*   y    = y_.getData();
              const auto*   yp   = yp_.getData();
              const ScalarT vm   = y[X1] + Tc1_ * yp[X1];
              const ScalarT y5   = y[X5] + Tc2_ * yp[X5];
              const ScalarT blim = capacitiveLimit(beyond(vm, UV1_, m_uv1_), beyond(vm, UV2_, m_uv2_), beyond(vm, OV1_, m_ov1_), y[SP]);
              return susceptanceOrder(y5, y[X2], blim);
            });
        monitor_->set(Variable::trip, [this]
                      { return y_.getData()[S]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SVSMO2_MANIFEST>({&UVtm1_, &UVtm2_, &OVtm1_, &OVtm2_, &Tb1_, &Tb2_, &T2_, &Tdbd_, &PLLdelay_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        nl_on_   = static_cast<RealT>(Flag2_);
        slow_on_ = static_cast<RealT>(Kps_ > ZERO<RealT> || Kis_ > ZERO<RealT>);
        bhi_     = (Bscs_ + Eps_) / mva_;
        blo_     = (Bsis_ - Eps_) / mva_;
        m_uv1_   = static_cast<RealT>(UV1_ > ZERO<RealT>);
        m_uv2_   = static_cast<RealT>(UV2_ > ZERO<RealT>);
        m_uvt_   = static_cast<RealT>(UVT_ > ZERO<RealT>);
        m_ov1_   = static_cast<RealT>(OV1_ > ZERO<RealT>);
        m_ov2_   = static_cast<RealT>(OV2_ > ZERO<RealT>);
        m_dbd_   = static_cast<RealT>(Vdbd1_ > ZERO<RealT>);
        if (Vdbd1_ > ZERO<RealT> && Vdbd2_ > ZERO<RealT>)
        {
          h1_ = ONE<RealT> / (Vdbd1_ * Vdbd1_);
          h2_ = ONE<RealT> / (Vdbd2_ * Vdbd2_);
        }
        setLevels();
      }

      /// Tabulate the distinct sums of the branches in ascending order
      template <typename scalar_type, typename index_type>
      void Svsmo2<scalar_type, index_type>::setLevels()
      {
        const RealT                   same = static_cast<RealT>(1.0e-6);
        const std::array<RealT, 4>    branches{Qbr1_, Qbr2_, Qbr3_, Qbr4_};
        std::array<RealT, LEVELS + 1> levels{};
        for (size_t j = 0; j <= LEVELS; ++j)
        {
          for (size_t n = 0; n < branches.size(); ++n)
          {
            levels[j] += static_cast<RealT>((j >> n) & 1U) * branches[n];
          }
        }
        std::sort(levels.begin(), levels.end());
        const auto last = std::unique(levels.begin(), levels.end(), [same](RealT a, RealT b)
                                      { return b - a < same; });
        std::fill(last, levels.end(), *std::prev(last));

        bmin_ = levels.front() / mva_;
        bmax_ = levels.back() / mva_;
        for (size_t j = 0; j < LEVELS; ++j)
        {
          step_[j] = (levels[j + 1] - levels[j]) / mva_;
          mid_[j]  = HALF<RealT> * (levels[j] + levels[j + 1]) / mva_;
        }
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
