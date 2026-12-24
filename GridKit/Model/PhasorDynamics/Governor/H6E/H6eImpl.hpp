/**
 * @file H6eImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the H6E governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6E/H6e.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/H6E/H6eData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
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
       * @brief Construct a H6E governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      H6e<scalar_type, index_type>::H6e(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<H6eInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<H6eExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<H6eCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      H6e<scalar_type, index_type>::~H6e() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<H6eSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the H6E configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks H6e<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("H6e");

        checks.check(va_component_base_ > ZERO<RealT>, "trate must be positive");
        checks.check(freq_on_ == ZERO<RealT> || ports_.in.template get<H6eSignalInputs::freq>().connected(), "freq signal is required when tsp is negative");
        checks.check(load_on_ * re_ == ZERO<RealT> || ports_.in.template get<H6eSignalInputs::pelec>().connected(), "pelec signal is required when fd and re are nonzero");
        checks.check(blg_ == ZERO<RealT> && blb_ == ZERO<RealT>, "backlash is not modeled; blg and blb must be zero");
        checks.check(kg_ > ZERO<RealT>, "kg must be positive");
        checks.check(ONE<RealT> + (ONE<RealT> - load_on_) * rg_ * kp_ > ZERO<RealT>, "the gate command loop must have positive net gain when fd is zero");
        checks.check(gmin_ < gmax_, "gmin must be less than gmax");
        checks.check(velm_ > ZERO<RealT>, "velm must be nonzero");
        checks.check(hdam_ > ZERO<RealT>, "hdam must be positive");
        checks.check(pgc_ >= ZERO<RealT>, "pgc must be non-negative");
        checks.check(bgvmin_ < ONE<RealT>, "bgvmin must be below one");
        checks.check(ZERO<RealT> <= gv0_ && gv0_ < gv1_ && gv1_ < gv2_ && gv2_ < gv3_ && gv3_ < gv4_ && gv4_ < gv5_ && gv5_ < gv6_ && gv6_ < gv7_ && gv7_ < gv8_ && gv8_ < gv9_, "gv points must be non-negative and strictly increasing");
        checks.check(pgv0_ <= pgv1_ && pgv1_ <= pgv2_ && pgv2_ <= pgv3_ && pgv3_ <= pgv4_ && pgv4_ <= pgv5_ && pgv5_ <= pgv6_ && pgv6_ <= pgv7_ && pgv7_ <= pgv8_ && pgv8_ <= pgv9_, "pgv points must be non-decreasing");
        checks.check(ZERO<RealT> <= bgv0_ && bgv0_ <= bgv1_ && bgv1_ <= bgv2_ && bgv2_ <= bgv3_ && bgv3_ <= bgv4_ && bgv4_ <= bgv5_ && bgv5_ <= bgv6_ && bgv6_ <= bgv7_ && bgv7_ <= bgv8_ && bgv8_ <= bgv9_, "bgv points must be non-negative and non-decreasing");
        checks.check(ports_.out.template get<H6eSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "H6e: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT g{gate_};
        const ScalarT omega{speed_};
        const ScalarT freq{freq_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT bc = bladeStroke(g);
        const ScalarT af = Math::max(g * (bgvmin_ + (ONE<RealT> - bgvmin_) * bc), area_min_);
        const ScalarT xw = omega + freq_on_ * (freq - ONE<RealT> - omega);
        const ScalarT ew = pref + paux - xw;
        const ScalarT ep = ew - (ONE<RealT> - load_on_) * rg_ * g;
        const ScalarT q  = std::sqrt(hdam_) * af;

        y[XE]    = pelec;
        y[XW]    = xw;
        y[XI]    = g - kp_ * ep;
        y[XD]    = xw;
        y[V]     = ZERO<RealT>;
        y[G]     = gate_;
        y[BH]    = bc;
        y[BB]    = bc;
        y[Q]     = q;
        y[XR]    = pref;
        y[GC]    = g;
        y[BC]    = bc;
        y[AF]    = af;
        y[HEAD]  = hdam_;
        y[PT]    = turbinePower(q);
        y[PMECH] = pmech_;

        w[OMEGA] = ScalarT{speed_};
        w[FREQ]  = ScalarT{freq_};
        w[PELEC] = ScalarT{pelec_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};

        w_.setDataUpdated();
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
      int H6e<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE] = true;
        tag_[XW] = true;
        tag_[XI] = true;
        tag_[XD] = true;
        tag_[V]  = true;
        tag_[G]  = true;
        tag_[BH] = true;
        tag_[BB] = true;
        tag_[Q]  = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void H6e<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int H6e<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* H6e<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int H6e<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xe    = y[XE];
        const ScalarT xw    = y[XW];
        const ScalarT xi    = y[XI];
        const ScalarT xd    = y[XD];
        const ScalarT v     = y[V];
        const ScalarT g     = y[G];
        const ScalarT bh    = y[BH];
        const ScalarT bb    = y[BB];
        const ScalarT q     = y[Q];
        const ScalarT xr    = y[XR];
        const ScalarT gc    = y[GC];
        const ScalarT bc    = y[BC];
        const ScalarT af    = y[AF];
        const ScalarT head  = y[HEAD];
        const ScalarT pt    = y[PT];
        const ScalarT pmech = y[PMECH];

        const ScalarT xe_dot = yp[XE];
        const ScalarT xw_dot = yp[XW];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xd_dot = yp[XD];
        const ScalarT v_dot  = yp[V];
        const ScalarT g_dot  = yp[G];
        const ScalarT bh_dot = yp[BH];
        const ScalarT bb_dot = yp[BB];
        const ScalarT q_dot  = yp[Q];
        const ScalarT xr_dot = yp[XR];

        const ScalarT omega = w[OMEGA];
        const ScalarT freq  = w[FREQ];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT ew      = xr + (ONE<RealT> - ramp_on_) * (pref - xr) + paux - xw;
        const ScalarT ep      = ew - (ONE<RealT> - load_on_) * rg_ * gc;
        const ScalarT ei      = ep - load_on_ * re_ * xe;
        const ScalarT ui      = kp_ * ep + xi;
        const ScalarT closing = -velm_ + buffer_on_ * (velm_ - buv_) * Math::below(g, buf_);

        f[XE]    = -xe_dot + (pelec - xe) / tpe_;
        f[XW]    = -xw_dot + (omega + freq_on_ * (freq - ONE<RealT> - omega) - xw) / tsp_;
        f[XI]    = -xi_dot + Math::antiwindup(ui, ki_ * ei, gmin_, gmax_);
        f[XD]    = -xd_dot + (xw - xd) / td_;
        f[V]     = -v_dot + Math::antiwindup(v, (kg_ * (gc - g) - v) / tg_, -velm_, velm_);
        f[G]     = -g_dot + Math::antiwindup(g, Math::clamp(v, closing, velm_), gmin_, gmax_);
        f[BH]    = -bh_dot + strokeDeadband(bc - bh, dbbd_) / tbd_;
        f[BB]    = -bb_dot + Math::clamp(strokeDeadband(bh - bb, dbbs_) / tbs_, -blv_, blv_);
        f[Q]     = -q_dot + (hdam_ - head) / tw_;
        f[XR]    = -xr_dot + Math::clamp((pref - xr) / TIME_CONSTANT_MINIMUM<RealT>, -sprate_, sprate_);
        f[GC]    = -gc + Math::clamp(ui - kd_ / td_ * (xw - xd), gmin_, gmax_);
        f[BC]    = -bc + bladeStroke(gc);
        f[AF]    = -af + Math::max(g * (bgvmin_ + (ONE<RealT> - bgvmin_) * bb), area_min_);
        f[HEAD]  = -q * q + head * af * af;
        f[PT]    = -pt + turbinePower(q);
        f[PMECH] = -this->toComponentBase(pmech) + head * (pt - deff_ * (bh - bb) * (bh - bb)) - dturb_ * omega * g;

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Apply the blade servo deadband in percent of stroke
       *
       * @param[in] error Stroke error.
       * @param[in] width Deadband half-width.
       * @return Offset deadband output.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6e<scalar_type, index_type>::strokeDeadband(ScalarT error, RealT width)
      {
        const RealT percent = static_cast<RealT>(100.0);
        return Math::deadband2(percent * error, -percent * width, percent * width) / percent;
      }

      /**
       * @brief Evaluate the blade cam curve
       *
       * Sums one smooth linear segment per pair of curve points.
       *
       * @param[in] gate Gate command.
       * @return Blade stroke demand.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6e<scalar_type, index_type>::bladeStroke(ScalarT gate) const
      {
        return bgv0_
               + Math::linseg(gate, gv0_, gv1_, bgv1_ - bgv0_)
               + Math::linseg(gate, gv1_, gv2_, bgv2_ - bgv1_)
               + Math::linseg(gate, gv2_, gv3_, bgv3_ - bgv2_)
               + Math::linseg(gate, gv3_, gv4_, bgv4_ - bgv3_)
               + Math::linseg(gate, gv4_, gv5_, bgv5_ - bgv4_)
               + Math::linseg(gate, gv5_, gv6_, bgv6_ - bgv5_)
               + Math::linseg(gate, gv6_, gv7_, bgv7_ - bgv6_)
               + Math::linseg(gate, gv7_, gv8_, bgv8_ - bgv7_)
               + Math::linseg(gate, gv8_, gv9_, bgv9_ - bgv8_);
      }

      /**
       * @brief Evaluate the turbine power curve
       *
       * Sums the motoring segment and one smooth linear segment per pair of curve points.
       *
       * @param[in] flow Turbine flow.
       * @return Turbine power at rated head.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type H6e<scalar_type, index_type>::turbinePower(ScalarT flow) const
      {
        return pgv0_ - pgc_ + Math::linseg(flow, flow_closed_, flow0_, pgc_)
               + Math::linseg(flow, flow0_, flow1_, pgv1_ - pgv0_)
               + Math::linseg(flow, flow1_, flow2_, pgv2_ - pgv1_)
               + Math::linseg(flow, flow2_, flow3_, pgv3_ - pgv2_)
               + Math::linseg(flow, flow3_, flow4_, pgv4_ - pgv3_)
               + Math::linseg(flow, flow4_, flow5_, pgv5_ - pgv4_)
               + Math::linseg(flow, flow5_, flow6_, pgv6_ - pgv5_)
               + Math::linseg(flow, flow6_, flow7_, pgv7_ - pgv6_)
               + Math::linseg(flow, flow7_, flow8_, pgv8_ - pgv7_)
               + Math::linseg(flow, flow8_, flow9_, pgv9_ - pgv8_);
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void H6e<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "H6e");
        const Model::ParameterReader    reader(data, "H6e");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        gate_  = initial_values.requireReal(InitialValue::gate);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        freq_  = initial_values.readReal(InitialValue::freq).value_or(freq_);
        pelec_ = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_  = initial_values.readReal(InitialValue::paux).value_or(paux_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        fd_     = reader.readInteger(Params::fd).value_or(fd_);
        re_     = reader.readReal(Params::re).value_or(re_);
        rg_     = reader.readReal(Params::rg).value_or(rg_);
        tpe_    = reader.readNonNegative(Params::tpe).value_or(tpe_);
        tsp_    = reader.readReal(Params::tsp).value_or(tsp_);
        kp_     = reader.readReal(Params::kp).value_or(kp_);
        ki_     = reader.readReal(Params::ki).value_or(ki_);
        kd_     = reader.readReal(Params::kd).value_or(kd_);
        td_     = reader.readNonNegative(Params::td).value_or(td_);
        velm_   = reader.readReal(Params::velm).value_or(velm_);
        gmax_   = reader.readReal(Params::gmax).value_or(gmax_);
        gmin_   = reader.readReal(Params::gmin).value_or(gmin_);
        buf_    = reader.readReal(Params::buf).value_or(buf_);
        buv_    = reader.readReal(Params::buv).value_or(buv_);
        kg_     = reader.readReal(Params::kg).value_or(kg_);
        tg_     = reader.readNonNegative(Params::tg).value_or(tg_);
        blg_    = reader.readReal(Params::blg).value_or(blg_);
        dbbd_   = reader.readReal(Params::dbbd).value_or(dbbd_);
        tbd_    = reader.readNonNegative(Params::tbd).value_or(tbd_);
        blb_    = reader.readReal(Params::blb).value_or(blb_);
        dbbs_   = reader.readReal(Params::dbbs).value_or(dbbs_);
        tbs_    = reader.readNonNegative(Params::tbs).value_or(tbs_);
        bgvmin_ = reader.readNonNegative(Params::bgvmin).value_or(bgvmin_);
        blv_    = reader.readReal(Params::blv).value_or(blv_);
        dturb_  = reader.readReal(Params::dturb).value_or(dturb_);
        pgc_    = reader.readReal(Params::pgc).value_or(pgc_);
        deff_   = reader.readReal(Params::deff).value_or(deff_);
        hdam_   = reader.readReal(Params::hdam).value_or(hdam_);
        tw_     = reader.readNonNegative(Params::tw).value_or(tw_);
        sprate_ = reader.readReal(Params::sprate).value_or(sprate_);
        gv0_    = reader.readReal(Params::gv0).value_or(gv0_);
        gv1_    = reader.readReal(Params::gv1).value_or(gv1_);
        gv2_    = reader.readReal(Params::gv2).value_or(gv2_);
        gv3_    = reader.readReal(Params::gv3).value_or(gv3_);
        gv4_    = reader.readReal(Params::gv4).value_or(gv4_);
        gv5_    = reader.readReal(Params::gv5).value_or(gv5_);
        gv6_    = reader.readReal(Params::gv6).value_or(gv6_);
        gv7_    = reader.readReal(Params::gv7).value_or(gv7_);
        gv8_    = reader.readReal(Params::gv8).value_or(gv8_);
        gv9_    = reader.readReal(Params::gv9).value_or(gv9_);
        pgv0_   = reader.readReal(Params::pgv0).value_or(pgv0_);
        pgv1_   = reader.readReal(Params::pgv1).value_or(pgv1_);
        pgv2_   = reader.readReal(Params::pgv2).value_or(pgv2_);
        pgv3_   = reader.readReal(Params::pgv3).value_or(pgv3_);
        pgv4_   = reader.readReal(Params::pgv4).value_or(pgv4_);
        pgv5_   = reader.readReal(Params::pgv5).value_or(pgv5_);
        pgv6_   = reader.readReal(Params::pgv6).value_or(pgv6_);
        pgv7_   = reader.readReal(Params::pgv7).value_or(pgv7_);
        pgv8_   = reader.readReal(Params::pgv8).value_or(pgv8_);
        pgv9_   = reader.readReal(Params::pgv9).value_or(pgv9_);
        bgv0_   = reader.readReal(Params::bgv0).value_or(bgv0_);
        bgv1_   = reader.readReal(Params::bgv1).value_or(bgv1_);
        bgv2_   = reader.readReal(Params::bgv2).value_or(bgv2_);
        bgv3_   = reader.readReal(Params::bgv3).value_or(bgv3_);
        bgv4_   = reader.readReal(Params::bgv4).value_or(bgv4_);
        bgv5_   = reader.readReal(Params::bgv5).value_or(bgv5_);
        bgv6_   = reader.readReal(Params::bgv6).value_or(bgv6_);
        bgv7_   = reader.readReal(Params::bgv7).value_or(bgv7_);
        bgv8_   = reader.readReal(Params::bgv8).value_or(bgv8_);
        bgv9_   = reader.readReal(Params::bgv9).value_or(bgv9_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void H6e<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::gatecommand, [this]
                      { return y_.getData()[GC]; });
        monitor_->set(Variable::gate, [this]
                      { return y_.getData()[G]; });
        monitor_->set(Variable::blade, [this]
                      { return y_.getData()[BB]; });
        monitor_->set(Variable::flow, [this]
                      { return y_.getData()[Q]; });
        monitor_->set(Variable::head, [this]
                      { return y_.getData()[HEAD]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void H6e<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<H6E_MANIFEST>({&tpe_, &td_, &tg_, &tbd_, &tbs_, &tw_});

        if (tsp_ < ZERO<RealT>)
        {
          freq_on_ = ONE<RealT>;
        }
        tsp_ = std::max(std::abs(tsp_), TIME_CONSTANT_MINIMUM<RealT>);
        if (fd_ != 0)
        {
          load_on_ = ONE<RealT>;
        }
        if (sprate_ > ZERO<RealT>)
        {
          ramp_on_ = ONE<RealT>;
        }
        sprate_ = std::max(sprate_, ZERO<RealT>);
        if (buf_ > ZERO<RealT>)
        {
          buffer_on_ = ONE<RealT>;
        }
        area_min_ = static_cast<RealT>(5.0e-3);
        velm_     = std::abs(velm_);
        buv_      = std::min(std::abs(buv_), velm_);
        dbbd_     = std::abs(dbbd_);
        dbbs_     = std::abs(dbbs_);
        blv_      = std::abs(blv_);
        dturb_    = std::max(dturb_, ZERO<RealT>);
        deff_     = std::max(deff_, ZERO<RealT>);
        ki_       = std::max(ki_, static_cast<RealT>(1.0e-6));
        if (td_ <= TIME_CONSTANT_MINIMUM<RealT>)
        {
          kd_ = ZERO<RealT>;
        }
        if (gv1_ <= ZERO<RealT>)
        {
          gv1_  = gv0_ + ONE<RealT>;
          pgv1_ = pgv0_;
          bgv1_ = bgv0_;
        }
        if (gv2_ <= ZERO<RealT>)
        {
          gv2_  = gv1_ + ONE<RealT>;
          pgv2_ = pgv1_;
          bgv2_ = bgv1_;
        }
        if (gv3_ <= ZERO<RealT>)
        {
          gv3_  = gv2_ + ONE<RealT>;
          pgv3_ = pgv2_;
          bgv3_ = bgv2_;
        }
        if (gv4_ <= ZERO<RealT>)
        {
          gv4_  = gv3_ + ONE<RealT>;
          pgv4_ = pgv3_;
          bgv4_ = bgv3_;
        }
        if (gv5_ <= ZERO<RealT>)
        {
          gv5_  = gv4_ + ONE<RealT>;
          pgv5_ = pgv4_;
          bgv5_ = bgv4_;
        }
        if (gv6_ <= ZERO<RealT>)
        {
          gv6_  = gv5_ + ONE<RealT>;
          pgv6_ = pgv5_;
          bgv6_ = bgv5_;
        }
        if (gv7_ <= ZERO<RealT>)
        {
          gv7_  = gv6_ + ONE<RealT>;
          pgv7_ = pgv6_;
          bgv7_ = bgv6_;
        }
        if (gv8_ <= ZERO<RealT>)
        {
          gv8_  = gv7_ + ONE<RealT>;
          pgv8_ = pgv7_;
          bgv8_ = bgv7_;
        }
        if (gv9_ <= ZERO<RealT>)
        {
          gv9_  = gv8_ + ONE<RealT>;
          pgv9_ = pgv8_;
          bgv9_ = bgv8_;
        }
        const RealT blade_min = std::max(bgvmin_, static_cast<RealT>(1.0e-5));
        flow0_                = gv0_ * (blade_min + (ONE<RealT> - blade_min) * bgv0_);
        flow1_                = gv1_ * (blade_min + (ONE<RealT> - blade_min) * bgv1_);
        flow2_                = gv2_ * (blade_min + (ONE<RealT> - blade_min) * bgv2_);
        flow3_                = gv3_ * (blade_min + (ONE<RealT> - blade_min) * bgv3_);
        flow4_                = gv4_ * (blade_min + (ONE<RealT> - blade_min) * bgv4_);
        flow5_                = gv5_ * (blade_min + (ONE<RealT> - blade_min) * bgv5_);
        flow6_                = gv6_ * (blade_min + (ONE<RealT> - blade_min) * bgv6_);
        flow7_                = gv7_ * (blade_min + (ONE<RealT> - blade_min) * bgv7_);
        flow8_                = gv8_ * (blade_min + (ONE<RealT> - blade_min) * bgv8_);
        flow9_                = gv9_ * (blade_min + (ONE<RealT> - blade_min) * bgv9_);
        bgvmin_               = blade_min;
        if (flow0_ <= ZERO<RealT>)
        {
          flow_closed_ = flow0_ - ONE<RealT>;
          pgc_         = ZERO<RealT>;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
