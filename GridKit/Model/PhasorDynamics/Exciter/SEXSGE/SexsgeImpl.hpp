/**
 * @file SexsgeImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SEXSGE exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/Sexsge.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/SEXSGE/SexsgeData.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a SEXSGE exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Sexsge<scalar_type, index_type>::Sexsge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<SexsgeInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<SexsgeExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<SexsgeCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Sexsge<scalar_type, index_type>::~Sexsge() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<SexsgeSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the SEXSGE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Sexsge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Sexsge");

        bus_ports_.verify(checks, this->parent_);

        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Kc_ > ZERO<RealT>, "Kc must be positive");
        checks.check(Tc_ > ZERO<RealT>, "Tc must be positive");
        checks.check(Emin_ < Emax_, "Emin must be less than Emax");
        checks.check(Efdmin_ < Efdmax_, "Efdmin must be less than Efdmax");
        checks.check(ports_.out.template get<SexsgeSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Sexsge: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<SexsgeSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<SexsgeSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ev = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[EFDP] = efd;
        y[VC]   = ec;
        y[XLL]  = ev;
        y[XI]   = efd / K_;
        y[EV]   = ev;
        y[EFD]  = efd_;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};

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
      int Sexsge<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XI]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Sexsge<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Sexsge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Sexsge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xi   = y[XI];
        const ScalarT ev   = y[EV];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xi_dot   = yp[XI];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT vll = Math::leadlag(ev, xll, Ta_, Tb_);

        f[EFDP] = -efdp_dot + Math::antiwindup(efdp, (K_ * (Kc_ * vll + xi) - efdp) / Te_, Emin_, Emax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (ev - xll) / Tb_;
        f[XI]   = -xi_dot + Kc_ / Tc_ * vll;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        f[EFD]  = -efd + Math::clamp(efdp, Efdmin_, Efdmax_);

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
      void Sexsge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Sexsge");
        const Model::ParameterReader    reader(data, "Sexsge");

        efd_  = initial_values.requireReal(InitialValue::efd);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Emin_   = reader.readReal(Params::Emin).value_or(Emin_);
        Emax_   = reader.readReal(Params::Emax).value_or(Emax_);
        Kc_     = reader.readReal(Params::Kc).value_or(Kc_);
        Tc_     = reader.readReal(Params::Tc).value_or(Tc_);
        Efdmin_ = reader.readReal(Params::Efdmin).value_or(Efdmin_);
        Efdmax_ = reader.readReal(Params::Efdmax).value_or(Efdmax_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::efdp, [this]
                      { return y_.getData()[EFDP]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Sexsge<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<SEXSGE_MANIFEST>({&Tb_, &Te_, &Tr_});
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
