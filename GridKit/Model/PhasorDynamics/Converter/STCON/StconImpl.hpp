/**
 * @file StconImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the STCON converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/Stcon.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/STCON/StconData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a STCON converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Stcon<scalar_type, index_type>::Stcon(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<StconInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<StconExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<StconCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Stcon<scalar_type, index_type>::~Stcon() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<StconSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<StconSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<StconSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the STCON configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Stcon<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Stcon");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
        checks.check(Kil_ > ZERO<RealT>, "Kil must be positive");
        checks.check(Xt_ > ZERO<RealT>, "Xt must be positive");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(Imax_ > Imxeps_, "Imax must be greater than Imxeps");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Stcon: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT qbr{qbranch_};

        const ScalarT iq   = this->toComponentBase(qbr / ec);
        const ScalarT vint = ec + Xt_ * iq;

        y[X1]    = ec + R_ * iq;
        y[X2]    = vint;
        y[UMAX]  = Vmax_;
        y[UMIN]  = Vmin_;
        y[ISENS] = Math::ramp(iq) + Math::ramp(-iq);
        y[X6]    = ZERO<RealT>;
        y[VINT]  = vint;
        y[IQ]    = iq;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[QBR]   = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[QREF] = ScalarT{qref_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Stcon<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]    = in_service_;
        tag_[X2]    = in_service_;
        tag_[UMAX]  = in_service_;
        tag_[UMIN]  = in_service_;
        tag_[ISENS] = in_service_;
        tag_[X6]    = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Stcon<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Stcon<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stcon<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT umax  = y[UMAX];
        const ScalarT umin  = y[UMIN];
        const ScalarT isens = y[ISENS];
        const ScalarT x6    = y[X6];
        const ScalarT vint  = y[VINT];
        const ScalarT iq    = y[IQ];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot    = yp[X1];
        const ScalarT x2_dot    = yp[X2];
        const ScalarT umax_dot  = yp[UMAX];
        const ScalarT umin_dot  = yp[UMIN];
        const ScalarT isens_dot = yp[ISENS];
        const ScalarT x6_dot    = yp[X6];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT qref = this->toComponentBase(w[QREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT verr = vref + vs + x6 - x1;
        const ScalarT cap  = Math::above(iq, ZERO<RealT>);
        const ScalarT over = Kil_ * Math::above(isens, Imax_) * (isens - Imax_);
        const ScalarT rel  = Kil_ * Math::below(isens, Imax_ - Imxeps_) * Math::above(ec, vthresh_);

        f[X1]    = -x1_dot + (ec + R_ * iq - x1) / Tf_;
        f[X2]    = -x2_dot + Math::antiwindup(x2, Ki_ * verr, Vmin_, Vmax_);
        f[UMAX]  = -umax_dot + cap * (rel * (Vmax_ - umax) - over) + (ONE<RealT> - cap) * Kil_ * (Vmax_ - umax);
        f[UMIN]  = -umin_dot + (ONE<RealT> - cap) * (rel * (Vmin_ - umin) + over) + cap * Kil_ * (Vmin_ - umin);
        f[ISENS] = -isens_dot + (Math::ramp(iq) + Math::ramp(-iq) - isens) / Tf_;
        f[X6]    = -x6_dot + Kqi_ * (qref - this->toComponentBase(qbr));
        f[VINT]  = -vint + Math::clamp(Kp_ * verr + x2, umin, umax);
        f[IQ]    = -iq + (vint - ec) / Xt_;
        f[Y_IR]  = -this->toComponentBase(ec * ir) + vi * iq;
        f[Y_II]  = -this->toComponentBase(ec * ii) - vr * iq;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Stcon<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. The operating point supplies the required values.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Stcon");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Stcon");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        R_       = reader.readNonNegative(Params::R).value_or(R_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Kp_      = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_      = reader.readReal(Params::Ki).value_or(Ki_);
        Xt_      = reader.readReal(Params::Xt).value_or(Xt_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Kil_     = reader.readReal(Params::Kil).value_or(Kil_);
        Imax_    = reader.readReal(Params::Imax).value_or(Imax_);
        Kqi_     = reader.readNonNegative(Params::Kqi).value_or(Kqi_);
        Imxeps_  = reader.readNonNegative(Params::Imxeps).value_or(Imxeps_);
        vthresh_ = reader.readReal(Params::vthresh).value_or(vthresh_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return w_.getData()[VR] * y_.getData()[Y_IR] + w_.getData()[VI] * y_.getData()[Y_II]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
        monitor_->set(Variable::vint, [this]
                      { return y_.getData()[VINT]; });
        monitor_->set(Variable::iq, [this]
                      { return y_.getData()[IQ]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Stcon<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<STCON_MANIFEST>({&Tf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
