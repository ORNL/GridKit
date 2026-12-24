/**
 * @file Exst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST4B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST4B/Exst4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST4B/Exst4bData.hpp>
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
       * @brief Construct a EXST4B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst4b<scalar_type, index_type>::Exst4b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Exst4bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Exst4bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Exst4bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exst4b<scalar_type, index_type>::~Exst4b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Exst4bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXST4B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst4b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst4b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ + Kir_ > ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpm_ + Kim_ > ZERO<RealT>, "Kpm and Kim must not both be zero");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Exst4bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_src_ == ZERO<RealT> && Kii_src_ == ZERO<RealT>) || (ports_.in.template get<Exst4bSignalInputs::ir>().connected() && ports_.in.template get<Exst4bSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(ports_.out.template get<Exst4bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exst4b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT efd{efd_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst4bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst4bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei = Kpr_src_ * vti + Kpi_src_ * vtr + Kir_src_ * ir - Kii_src_ * ii;
        const ScalarT ver = Kpr_src_ * vtr - Kpi_src_ * vti - Kir_src_ * ii - Kii_src_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT vb  = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        const ScalarT vm  = efd / vb;

        ScalarT inner_error{ZERO<RealT>};
        if (Kim_ == ZERO<RealT>)
        {
          inner_error = vm / Kpm_;
        }

        const ScalarT va   = inner_error + Kg_ * efd;
        const ScalarT verr = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;

        y[XM]  = vm - Kpm_ * inner_error;
        y[VC]  = ec;
        y[VA]  = va;
        y[XR]  = va - Kpr_ * verr;
        y[VR]  = va;
        y[VM]  = vm;
        y[VB]  = vb;
        y[EFD] = efd_;

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[IFD]  = ScalarT{ifd_};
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
      int Exst4b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[VC] = true;
        tag_[VA] = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exst4b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exst4b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exst4b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xm  = y[XM];
        const ScalarT vc  = y[VC];
        const ScalarT va  = y[VA];
        const ScalarT xr  = y[XR];
        const ScalarT vr  = y[VR];
        const ScalarT vm  = y[VM];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT xm_dot = yp[XM];
        const ScalarT vc_dot = yp[VC];
        const ScalarT va_dot = yp[VA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT verr = vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc;
        const ScalarT ur   = Kpr_ * verr + xr;
        const ScalarT em   = va - Kg_ * efd;
        const ScalarT um   = Kpm_ * em + xm;
        const ScalarT ver  = Kpr_src_ * vtr - Kpi_src_ * vti - Kir_src_ * ii - Kii_src_ * ir;
        const ScalarT vei  = Kpr_src_ * vti + Kpi_src_ * vtr + Kir_src_ * ir - Kii_src_ * ii;
        const ScalarT ve   = std::sqrt(ver * ver + vei * vei);

        f[XM]  = -xm_dot + Math::antiwindup(um, Kim_ * em, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VA]  = -va_dot + (vr - va) / Ta_;
        f[XR]  = -xr_dot + Math::antiwindup(ur, Kir_ * verr, Vrmin_, Vrmax_);
        f[VR]  = -vr + Math::clamp(ur, Vrmin_, Vrmax_);
        f[VM]  = -vm + Math::clamp(um, VmMin_, VmMax_);
        f[VB]  = -vb + Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        f[EFD] = -efd + vm * vb;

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
      void Exst4b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst4b");
        const Model::ParameterReader    reader(data, "Exst4b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_       = reader.readNonNegative(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kpm_       = reader.readNonNegative(Params::Kpm).value_or(Kpm_);
        Kim_       = reader.readNonNegative(Params::Kim).value_or(Kim_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[VM]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst4b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXST4B_MANIFEST>({&Tr_, &Ta_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        Kpr_src_          = Kp_ * std::cos(theta);
        Kpi_src_          = Kp_ * std::sin(theta);
        Kir_src_          = Ki_ + Kpr_src_ * Xl_;
        Kii_src_          = Kpi_src_ * Xl_;
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
