/**
 * @file Esst3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST3A exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST3A/Esst3aData.hpp>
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
       * @brief Construct a ESST3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst3a<scalar_type, index_type>::Esst3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esst3aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esst3aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esst3aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esst3a<scalar_type, index_type>::~Esst3a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esst3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESST3A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst3a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Km_ > ZERO<RealT>, "Km must be positive");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst3aSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_ == ZERO<RealT> && Kii_ == ZERO<RealT>) || (ports_.in.template get<Esst3aSignalInputs::ir>().connected() && ports_.in.template get<Esst3aSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(ports_.out.template get<Esst3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esst3a: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Esst3aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT vg  = Math::min(Kg_ * efd, VgMax_);
        const ScalarT vi  = Math::clamp(vref + vs - ec, ViMin_, ViMax_);
        const ScalarT vhv = vi + vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vr{std::clamp(static_cast<RealT>(Ka_ * vhv), Vrmin_, Vrmax_)};

        y[VM]  = std::clamp(static_cast<RealT>(Km_ * (vr - vg)), VmMin_, VmMax_);
        y[VC]  = ec;
        y[VR]  = vr;
        y[XLL] = vhv;
        y[VI]  = vi;
        y[VB]  = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        y[EFD] = efd_;

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[IFD]  = ScalarT{ifd_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};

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
      int Esst3a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]  = true;
        tag_[VC]  = true;
        tag_[VR]  = true;
        tag_[XLL] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esst3a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esst3a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esst3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vm  = y[VM];
        const ScalarT vc  = y[VC];
        const ScalarT vr  = y[VR];
        const ScalarT xll = y[XLL];
        const ScalarT vi  = y[VI];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT vm_dot  = yp[VM];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vr_dot  = yp[VR];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT vhv = vi + vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vg  = Math::min(Kg_ * efd, VgMax_);
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);

        f[VM]  = -vm_dot + Math::antiwindup(vm, (Km_ * (vr - vg) - vm) / Tm_, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VR]  = -vr_dot + Math::antiwindup(vr, (Ka_ * Math::leadlag(vhv, xll, Tc_, Tb_) - vr) / Ta_, Vrmin_, Vrmax_);
        f[XLL] = -xll_dot + (vhv - xll) / Tb_;
        f[VI]  = -vi + Math::clamp(vref + vs - vc, ViMin_, ViMax_);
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
      void Esst3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst3a");
        const Model::ParameterReader    reader(data, "Esst3a");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_     = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_     = reader.readReal(Params::ViMin).value_or(ViMin_);
        Km_        = reader.readReal(Params::Km).value_or(Km_);
        Tc_        = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_        = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Ka_        = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        VgMax_     = reader.readReal(Params::VgMax).value_or(VgMax_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Tm_        = reader.readNonNegative(Params::Tm).value_or(Tm_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[VM]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst3a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESST3A_MANIFEST>({&Tr_, &Tb_, &Ta_, &Tm_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        Kpr_              = Kp_ * std::cos(theta);
        Kpi_              = Kp_ * std::sin(theta);
        Kir_              = Ki_ + Kpr_ * Xl_;
        Kii_              = Kpi_ * Xl_;
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
