/**
 * @file Uel1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the UEL1 limiter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/UEL1/Uel1Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a UEL1 limiter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Uel1<scalar_type, index_type>::Uel1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Uel1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Uel1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Uel1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Uel1<scalar_type, index_type>::~Uel1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Uel1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Uel1SignalOutputs::vuel>())
        {
          port.link(&y[VUEL], &indices[VUEL]);
        }
        return 0;
      }

      /**
       * @brief Validate the UEL1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Uel1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Uel1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kul_ > ZERO<RealT> || Kui_ > ZERO<RealT>, "Kul and Kui must not both be zero");
        checks.check(Vuimin_ < Vuimax_, "Vuimin must be less than Vuimax");
        checks.check(Vulmin_ < Vulmax_, "Vulmin must be less than Vulmax");
        checks.check(Kuf_ == ZERO<RealT> || ports_.in.template get<Uel1SignalInputs::vf>().connected(), "vf signal is required when Kuf is nonzero");
        checks.check(ports_.out.template get<Uel1SignalOutputs::vuel>().connected(), "vuel output signal must be assigned");
        checks.check(ports_.in.template get<Uel1SignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<Uel1SignalInputs::ii>().connected(), "ii input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Uel1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Uel1: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT vf{vf_};

        const ScalarT uci = Kuc_ * vti - ir;
        const ScalarT ucr = Kuc_ * vtr + ii;
        const ScalarT vuc = Math::min(std::sqrt(ucr * ucr + uci * uci), Vucmax_);
        const ScalarT vur = Math::min(Kur_ * ec, Vurmax_);
        const ScalarT eu  = vuc - vur - Kuf_ * vf;

        // Distance below a limit at which the smooth limiter is closed to rounding
        const ScalarT closed{static_cast<RealT>(36.0) / Math::MU<RealT>};
        ScalarT       integral{ZERO<RealT>};
        if (Kui_ > ZERO<RealT>)
        {
          integral = std::min(Vuimin_, static_cast<RealT>(Vuimin_ - closed - Kul_ * eu));
        }

        const ScalarT upi = Kul_ * eu + integral;
        const ScalarT vui = Math::clamp(upi, Vuimin_, Vuimax_);

        y[XUI]  = integral;
        y[X1]   = vui;
        y[X2]   = vui;
        y[EU]   = eu;
        y[VUI]  = vui;
        y[VUEL] = vuel_;

        w[IR] = ScalarT{ir_};
        w[II] = ScalarT{ii_};
        w[VF] = ScalarT{vf_};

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
      int Uel1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XUI] = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Uel1<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Uel1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Uel1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Uel1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Uel1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xui  = y[XUI];
        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT eu   = y[EU];
        const ScalarT vui  = y[VUI];
        const ScalarT vuel = y[VUEL];

        const ScalarT xui_dot = yp[XUI];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];

        const ScalarT ir = this->toComponentBase(w[IR]);
        const ScalarT ii = this->toComponentBase(w[II]);
        const ScalarT vf = w[VF];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT ucr = Kuc_ * vtr + ii;
        const ScalarT uci = Kuc_ * vti - ir;
        const ScalarT vuc = Math::min(std::sqrt(ucr * ucr + uci * uci), Vucmax_);
        const ScalarT vur = Math::min(Kur_ * ec, Vurmax_);
        const ScalarT upi = Kul_ * eu + xui;
        const ScalarT vl1 = Math::leadlag(vui, x1, Tu1_, Tu2_);

        f[XUI]  = -xui_dot + Kui_ * Math::antiwindup(upi, eu, Vuimin_, Vuimax_);
        f[X1]   = -x1_dot + (vui - x1) / Tu2_;
        f[X2]   = -x2_dot + (vl1 - x2) / Tu4_;
        f[EU]   = -eu + vuc - vur - Kuf_ * vf;
        f[VUI]  = -vui + Math::clamp(upi, Vuimin_, Vuimax_);
        f[VUEL] = -vuel + Math::clamp(Math::leadlag(vl1, x2, Tu3_, Tu4_), Vulmin_, Vulmax_);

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
      void Uel1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Uel1");
        const Model::ParameterReader    reader(data, "Uel1");

        vuel_ = initial_values.requireReal(InitialValue::vuel);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vf_   = initial_values.readReal(InitialValue::vf).value_or(vf_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Kur_    = reader.readNonNegative(Params::Kur).value_or(Kur_);
        Kuc_    = reader.readReal(Params::Kuc).value_or(Kuc_);
        Kuf_    = reader.readReal(Params::Kuf).value_or(Kuf_);
        Vurmax_ = reader.readReal(Params::Vurmax).value_or(Vurmax_);
        Vucmax_ = reader.readReal(Params::Vucmax).value_or(Vucmax_);
        Kui_    = reader.readNonNegative(Params::Kui).value_or(Kui_);
        Kul_    = reader.readNonNegative(Params::Kul).value_or(Kul_);
        Vuimax_ = reader.readReal(Params::Vuimax).value_or(Vuimax_);
        Vuimin_ = reader.readReal(Params::Vuimin).value_or(Vuimin_);
        Tu1_    = reader.readNonNegative(Params::Tu1).value_or(Tu1_);
        Tu2_    = reader.readNonNegative(Params::Tu2).value_or(Tu2_);
        Tu3_    = reader.readNonNegative(Params::Tu3).value_or(Tu3_);
        Tu4_    = reader.readNonNegative(Params::Tu4).value_or(Tu4_);
        Vulmax_ = reader.readReal(Params::Vulmax).value_or(Vulmax_);
        Vulmin_ = reader.readReal(Params::Vulmin).value_or(Vulmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Uel1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::vuel, [this]
                      { return y_.getData()[VUEL]; });
        monitor_->set(Variable::eu, [this]
                      { return y_.getData()[EU]; });
        monitor_->set(Variable::vui, [this]
                      { return y_.getData()[VUI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Uel1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<UEL1_MANIFEST>({&Tu2_, &Tu4_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
