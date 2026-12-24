/**
 * @file Esdc3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC3A exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC3A/Esdc3aData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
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
       * @brief Construct a ESDC3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esdc3a<scalar_type, index_type>::Esdc3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esdc3aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc3aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc3aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esdc3a<scalar_type, index_type>::~Esdc3a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esdc3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESDC3A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc3a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Trh_ > ZERO<RealT>, "Trh must be positive");
        checks.check(Kv_ > ZERO<RealT>, "Kv must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(!Spdmlt_ || ports_.in.template get<Esdc3aSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esdc3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esdc3a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT omega{speed_};
        const ScalarT vref{vref_};

        const ScalarT ev    = vref - ec;
        const ScalarT ve    = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT vr    = Ke_ * ve + SB_ * Math::qramp(ve - SA_);
        const ScalarT lower = Math::below(ev, -Kv_);
        const ScalarT raise = Math::above(ev, Kv_);

        y[VE]  = ve;
        y[VC]  = ec;
        y[VRH] = (vr - raise * Vrmax_ - lower * Vrmin_) / (ONE<RealT> - raise - lower);
        y[EV]  = ev;
        y[VR]  = vr;
        y[EFD] = efd_;

        w[OMEGA] = ScalarT{speed_};
        w[VREF]  = ScalarT{vref_};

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
      int Esdc3a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VRH] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esdc3a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esdc3a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esdc3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT vrh = y[VRH];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vrh_dot = yp[VRH];

        const ScalarT omega = w[OMEGA];
        const ScalarT vref  = w[VREF];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT raise = Math::above(ev, Kv_);
        const ScalarT lower = Math::below(ev, -Kv_);
        const ScalarT fe    = (vr - Ke_ * ve - SB_ * Math::qramp(ve - SA_)) / Te_;

        f[VE]  = -ve_dot + fe + lim_on_ * (awmin<ScalarT>(ve, fe, ZERO<RealT>) - fe);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VRH] = -vrh_dot + Math::antiwindup(vrh, (Vrmax_ - Vrmin_) / (Kv_ * Trh_) * Math::clamp(ev, -Kv_, Kv_), Vrmin_, Vrmax_);
        f[EV]  = -ev + vref - vc;
        f[VR]  = -vr + vrh + raise * (Vrmax_ - vrh) + lower * (Vrmin_ - vrh);
        f[EFD] = -efd + (ONE<RealT> + spd_on_ * omega) * ve;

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
      void Esdc3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esdc3a");
        const Model::ParameterReader    reader(data, "Esdc3a");

        efd_   = initial_values.requireReal(InitialValue::efd);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Trh_    = reader.readReal(Params::Trh).value_or(Trh_);
        Kv_     = reader.readReal(Params::Kv).value_or(Kv_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);
        exclim_ = reader.readBool(Params::exclim).value_or(exclim_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vrh, [this]
                      { return y_.getData()[VRH]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esdc3a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESDC3A_MANIFEST>({&Tr_, &Te_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
        if (exclim_)
        {
          lim_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
