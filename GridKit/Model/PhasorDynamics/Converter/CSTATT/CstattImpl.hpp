/**
 * @file CstattImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CSTATT converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/Cstatt.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CSTATT/CstattData.hpp>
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
       * @brief Construct a CSTATT converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cstatt<scalar_type, index_type>::Cstatt(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<CstattInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<CstattExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<CstattCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Cstatt<scalar_type, index_type>::~Cstatt() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<CstattSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<CstattSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<CstattSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the CSTATT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cstatt<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cstatt");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Vmin_ < ZERO<RealT> && Vmax_ > ZERO<RealT>, "Vmin must be negative and Vmax positive");
        checks.check(ICMAX_ > ZERO<RealT> && ILMAX_ > ZERO<RealT>, "ICMAX and ILMAX must be positive");
        checks.check(VCutOff_ > ZERO<RealT>, "VCutOff must be positive");
        checks.check(Xt_ > ZERO<RealT>, "Xt must be positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Cstatt: cannot initialize with invalid configuration\n";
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
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT iq   = this->toComponentBase(qbr / ec);
        const ScalarT verr = vref - ec - vs - DROOP_ * iq;

        y[X1]   = verr;
        y[X2]   = verr;
        y[E]    = ec + Xt_ * iq;
        y[IQ]   = iq;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[QBR]  = qbranch_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};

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
      int Cstatt<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = in_service_;
        tag_[X2] = in_service_;
        tag_[E]  = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Cstatt<scalar_type, index_type>::setIndices()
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
      void Cstatt<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::scatter()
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
      int Cstatt<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Cstatt<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cstatt<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT e   = y[E];
        const ScalarT iq  = y[IQ];
        const ScalarT ir  = y[Y_IR];
        const ScalarT ii  = y[Y_II];
        const ScalarT qbr = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT e_dot  = yp[E];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT kv       = Math::min(ec / VCutOff_, ONE<RealT>);
        const ScalarT imax     = Math::min(ICMAX_ * kv, (Elimit_ - ec) / Xt_);
        const ScalarT imin     = -ILMAX_ * kv;
        const ScalarT verr     = vref - ec - vs - DROOP_ * iq;
        const ScalarT y1       = Math::leadlag(verr, x1, T1_, T3_);
        const ScalarT y2       = Math::clamp(Math::leadlag(y1, x2, T2_, T4_), Vmin_, Vmax_);
        const ScalarT rate_max = (ec + Xt_ * imax - e) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT rate_min = (ec + Xt_ * imin - e) / TIME_CONSTANT_MINIMUM<RealT>;

        f[X1]   = -x1_dot + (verr - x1) / T3_;
        f[X2]   = -x2_dot + (y1 - x2) / T4_;
        f[E]    = -e_dot + Math::min(Math::max(K_ * y2, rate_min), rate_max);
        f[IQ]   = -iq + Math::min(Math::max((e - ec) / Xt_, imin), imax);
        f[Y_IR] = -this->toComponentBase(ec * ir) + vi * iq;
        f[Y_II] = -this->toComponentBase(ec * ii) - vr * iq;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cstatt<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Cstatt<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cstatt");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Cstatt");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        K_       = reader.readReal(Params::K).value_or(K_);
        DROOP_   = reader.readNonNegative(Params::DROOP).value_or(DROOP_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        ICMAX_   = reader.readReal(Params::ICMAX).value_or(ICMAX_);
        ILMAX_   = reader.readReal(Params::ILMAX).value_or(ILMAX_);
        VCutOff_ = reader.readReal(Params::VCutOff).value_or(VCutOff_);
        Elimit_  = reader.readReal(Params::Elimit).value_or(Elimit_);
        Xt_      = reader.readReal(Params::Xt).value_or(Xt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[E]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Cstatt<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CSTATT_MANIFEST>({&T3_, &T4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
