/**
 * @file TpshImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TPSH governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TPSH/Tpsh.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TPSH/TpshData.hpp>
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
       * @brief Construct a TPSH governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tpsh<scalar_type, index_type>::Tpsh(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<TpshInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<TpshExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<TpshCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tpsh<scalar_type, index_type>::~Tpsh() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tpsh<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* h         = h_.getData();
        auto* h_indices = h_indices_.getData();

        if (auto port = ports_.out.template get<TpshSignalOutputs::pmech>())
        {
          port.link(&h[PMECH], &h_indices[PMECH]);
        }
        return 0;
      }

      /**
       * @brief Validate the TPSH configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tpsh<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tpsh");

        checks.check(va_component_base_ > ZERO<RealT>, "Trate must be positive");
        checks.check(Tw11_ > ZERO<RealT> && Tw22_ < ZERO<RealT>, "Tw11 must be positive and Tw22 negative");
        checks.check(Tw12_ <= ZERO<RealT> && Tw21_ >= ZERO<RealT>, "Tw12 must not be positive and Tw21 not negative");
        checks.check(det_ < ZERO<RealT>, "Tw11 Tw22 must be less than Tw12 Tw21");
        checks.check(At_ > ZERO<RealT> && H0_ > ZERO<RealT>, "At and H0 must be positive");
        checks.check(R_ > ZERO<RealT> && r_ > ZERO<RealT>, "R and r must be positive");
        checks.check(Dturb_ >= ZERO<RealT> && qNL_ >= ZERO<RealT> && db1_ >= ZERO<RealT>, "Dturb, qNL, and db1 must be non-negative");
        checks.check(ZERO<RealT> <= Gmin_ && Gmin_ < Gmax_, "Gmin must be non-negative and less than Gmax");
        checks.check(ports_.out.template get<TpshSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tpsh<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tpsh: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();
        auto* h = h_.getData();

        w[OMEGA] = ScalarT{speed_};
        w[PREF]  = ScalarT{pref_};
        w[KD]    = ScalarT{kd_};
        w[VELM]  = ScalarT{velm_};
        w_.setDataUpdated();

        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT omegadb = speedError(ScalarT{speed_});
        const ScalarT gtref   = gateOrder((ONE<RealT> - kd_) * pref);
        const ScalarT gpref   = gateOrder(-kd_ * pref);
        const ScalarT gt{std::clamp(static_cast<RealT>(gtref - omegadb / R_), Gmin_, Gmax_)};
        const ScalarT gp{std::clamp(static_cast<RealT>(gpref), Gmin_, Gmax_)};

        y[XF] = R_ * (gtref - gt) - omegadb;
        y[C]  = gt;
        y[GT] = gt;
        y[GP] = gp;
        y[QT] = std::sqrt(H0_) * Math::ramp(gt);
        y[QP] = -std::sqrt(H0_) * Math::ramp(gp);
        y_.setDataUpdated();
        yp_.setToConst(static_cast<ScalarT>(ZERO<RealT>));

        h[PMECH] = ScalarT{pmech_};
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
      int Tpsh<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XF] = true;
        tag_[C]  = true;
        tag_[GT] = true;
        tag_[GP] = true;
        tag_[QT] = true;
        tag_[QP] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tpsh<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tpsh<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tpsh<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tpsh<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tpsh<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xf = y[XF];
        const ScalarT c  = y[C];
        const ScalarT gt = y[GT];
        const ScalarT gp = y[GP];
        const ScalarT qt = y[QT];
        const ScalarT qp = y[QP];

        const ScalarT xf_dot = yp[XF];
        const ScalarT c_dot  = yp[C];
        const ScalarT gt_dot = yp[GT];
        const ScalarT gp_dot = yp[GP];
        const ScalarT qt_dot = yp[QT];
        const ScalarT qp_dot = yp[QP];

        const ScalarT omega = w[OMEGA];
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT kd    = w[KD];
        const ScalarT velm  = w[VELM];

        const ScalarT gtref = gateOrder((ONE<RealT> - kd) * pref);
        const ScalarT gpref = gateOrder(-kd * pref);
        const ScalarT dxf   = (R_ * (gtref - c) - speedError(omega) - xf) / Tf_;
        const ScalarT fc    = (xf / Tr_ + dxf) / r_;
        const ScalarT dht   = H0_ - head(qt, gt);
        const ScalarT dhp   = H0_ - head(qp, gp);

        f[XF] = -xf_dot + dxf;
        f[C]  = -c_dot + Math::antiwindup(c, Math::clamp(fc, -velm, velm), Gmin_, Gmax_);
        f[GT] = -gt_dot + (c - gt) / Tg_;
        f[GP] = -gp_dot + Math::antiwindup(gp, Math::clamp((gpref - gp) / Tg_, -velm, velm), Gmin_, Gmax_);
        f[QT] = -qt_dot + (Tw22_ * dht - Tw12_ * dhp) / det_;
        f[QP] = -qp_dot + (Tw11_ * dhp - Tw21_ * dht) / det_;

        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tpsh<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          const ScalarT*                  w,
          ScalarT*                        h)
      {
        h[PMECH] = this->toSystemBase(turbinePower(y[QT], y[GT], w[OMEGA]) + pumpPower(y[QP], y[GP], w[OMEGA]));

        return 0;
      }

      //
      //  Private methods
      //

      /// Speed deviation after the deadband
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tpsh<scalar_type, index_type>::speedError(ScalarT omega) const
      {
        return Math::deadband1(freq_system_base_ * omega, -freq_system_base_ * db1_, freq_system_base_ * db1_) / freq_system_base_;
      }

      /// Gate position that produces a power order at the dam head
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tpsh<scalar_type, index_type>::gateOrder(ScalarT order) const
      {
        return gain_ * order + qNL_ / std::sqrt(H0_);
      }

      /// Head of a penstock with flow `q` and gate `g`
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tpsh<scalar_type, index_type>::head(ScalarT q, ScalarT g) const
      {
        const ScalarT ratio = q * (ONE<RealT> / Math::ramp(g));
        return ratio * ratio;
      }

      /// Turbine mechanical power on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tpsh<scalar_type, index_type>::turbinePower(ScalarT q, ScalarT g, ScalarT omega) const
      {
        return At_ * head(q, g) * (q - qNL_) - Dturb_ * omega * g;
      }

      /// Pump mechanical power on component base
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type Tpsh<scalar_type, index_type>::pumpPower(ScalarT q, ScalarT g, ScalarT omega) const
      {
        return At_ * head(q, g) * (q + qNL_) - Dturb_ * omega * g;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Tpsh<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tpsh");
        const Model::ParameterReader    reader(data, "Tpsh");

        pmech_ = initial_values.requireReal(InitialValue::pmech);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        pref_  = initial_values.readReal(InitialValue::pref).value_or(pref_);
        kd_    = initial_values.readReal(InitialValue::kd).value_or(kd_);
        velm_  = initial_values.readReal(InitialValue::velm).value_or(velm_);

        // A missing rating leaves the zero component base that verify() rejects
        if (const auto rating = reader.readReal(Params::Trate))
        {
          this->setComponentBase(*rating * static_cast<RealT>(1.0e6));
        }
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tw11_  = reader.readReal(Params::Tw11).value_or(Tw11_);
        Tw12_  = reader.readReal(Params::Tw12).value_or(Tw12_);
        Tw22_  = reader.readReal(Params::Tw22).value_or(Tw22_);
        Tw21_  = reader.readReal(Params::Tw21).value_or(Tw21_);
        At_    = reader.readReal(Params::At).value_or(At_);
        Dturb_ = reader.readReal(Params::Dturb).value_or(Dturb_);
        qNL_   = reader.readReal(Params::qNL).value_or(qNL_);
        H0_    = reader.readReal(Params::H0).value_or(H0_);
        R_     = reader.readReal(Params::R).value_or(R_);
        r_     = reader.readReal(Params::r).value_or(r_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Gmax_  = reader.readReal(Params::Gmax).value_or(Gmax_);
        Gmin_  = reader.readReal(Params::Gmin).value_or(Gmin_);
        db1_   = reader.readReal(Params::db1).value_or(db1_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tpsh<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return h_.getData()[PMECH]; });
        monitor_->set(Variable::pmech_t, [this]
                      { return turbinePower(y_.getData()[QT], y_.getData()[GT], w_.getData()[OMEGA]); });
        monitor_->set(Variable::pmech_p, [this]
                      { return pumpPower(y_.getData()[QP], y_.getData()[GP], w_.getData()[OMEGA]); });
        monitor_->set(Variable::desiredgate, [this]
                      { return y_.getData()[C]; });
        monitor_->set(Variable::gate_t, [this]
                      { return y_.getData()[GT]; });
        monitor_->set(Variable::gate_p, [this]
                      { return y_.getData()[GP]; });
        monitor_->set(Variable::flow_t, [this]
                      { return y_.getData()[QT]; });
        monitor_->set(Variable::flow_p, [this]
                      { return y_.getData()[QP]; });
        monitor_->set(Variable::head_t, [this]
                      { return head(y_.getData()[QT], y_.getData()[GT]); });
        monitor_->set(Variable::head_p, [this]
                      { return head(y_.getData()[QP], y_.getData()[GP]); });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tpsh<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TPSH_MANIFEST>({&Tg_, &Tf_, &Tr_});

        gain_ = ONE<RealT> / (std::sqrt(H0_) * At_ * H0_);
        det_  = Tw11_ * Tw22_ - Tw12_ * Tw21_;
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
