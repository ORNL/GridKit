/**
 * @file Esst4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST4B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST4B/Esst4bData.hpp>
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
       * @brief Construct a ESST4B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst4b<scalar_type, index_type>::Esst4b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esst4bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esst4bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esst4bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esst4b<scalar_type, index_type>::~Esst4b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esst4bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESST4B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst4b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst4b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kpr_ != ZERO<RealT> || Kir_ != ZERO<RealT>, "Kpr and Kir must not both be zero");
        checks.check(Kpm_ != ZERO<RealT> || Kim_ != ZERO<RealT>, "Kpm and Kim must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(VgMax_ >= ZERO<RealT>, "VgMax must be nonnegative");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check((ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<Esst4bSignalInputs::ir>().connected() && ports_.in.template get<Esst4bSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Esst4bSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<Esst4bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esst4b: cannot initialize with invalid configuration\n";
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
        const ScalarT vref{vref_};
        const ScalarT vuel{vuel_};
        const ScalarT vs{vs_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};

        if (ports_.in.template get<Esst4bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esst4bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);
        const ScalarT in  = Kc_ * ifd / ve;
        const ScalarT fex = rectifier(in);
        const ScalarT vb  = Math::min(ve * fex, VbMax_);
        const ScalarT vg  = Math::min(Kg_ * efd, VgMax_);
        const ScalarT vlv = efd / vb;

        ScalarT rest_em{ZERO<RealT>};
        if (Kim_ == ZERO<RealT>)
        {
          rest_em = vlv / Kpm_;
        }

        const ScalarT va = rest_em + vg;
        const ScalarT ev = vref + vuel_on_ * vuel + vs - ec;

        y[XM]  = vlv - Kpm_ * rest_em;
        y[VC]  = ec;
        y[VA]  = va;
        y[XR]  = va - Kpr_ * ev;
        y[VR]  = va;
        y[VG]  = vg;
        y[VM]  = vlv;
        y[VLV] = vlv;
        y[VE]  = ve;
        y[IN]  = in;
        y[FEX] = fex;
        y[VB]  = vb;
        y[EFD] = efd_;

        w[VREF] = ScalarT{vref_};
        w[VUEL] = ScalarT{vuel_};
        w[VS]   = ScalarT{vs_};
        w[VOEL] = ScalarT{voel_};
        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[IFD]  = ScalarT{ifd_};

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
      int Esst4b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XM] = true;
        tag_[VC] = true;
        tag_[VA] = true;
        tag_[XR] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esst4b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esst4b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esst4b<scalar_type, index_type>::evaluateInternalResidual(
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
        const ScalarT vg  = y[VG];
        const ScalarT vm  = y[VM];
        const ScalarT vlv = y[VLV];
        const ScalarT ve  = y[VE];
        const ScalarT in  = y[IN];
        const ScalarT fex = y[FEX];
        const ScalarT vb  = y[VB];
        const ScalarT efd = y[EFD];

        const ScalarT xm_dot = yp[XM];
        const ScalarT vc_dot = yp[VC];
        const ScalarT va_dot = yp[VA];
        const ScalarT xr_dot = yp[XR];

        const ScalarT vref = w[VREF];
        const ScalarT vuel = w[VUEL];
        const ScalarT vs   = w[VS];
        const ScalarT voel = w[VOEL];
        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT ifd  = w[IFD];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT ev  = vref + vuel_on_ * vuel + vs - vc;
        const ScalarT ur  = Kpr_ * ev + xr;
        const ScalarT em  = va - vg;
        const ScalarT um  = Kpm_ * em + xm;
        const ScalarT ver = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;

        f[XM]  = -xm_dot + Math::antiwindup(um, Kim_ * em, VmMin_, VmMax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[VA]  = -va_dot + (vr - va) / Ta_;
        f[XR]  = -xr_dot + Math::antiwindup(ur, Kir_ * ev, Vrmin_, Vrmax_);
        f[VR]  = -vr + Math::clamp(ur, Vrmin_, Vrmax_);
        f[VG]  = -vg + Math::min(Kg_ * efd, VgMax_);
        f[VM]  = -vm + Math::clamp(um, VmMin_, VmMax_);
        f[VLV] = -vlv + vm + voel_on_ * (Math::min(vm, voel) - vm);
        f[VE]  = -ve + std::sqrt(ver * ver + vei * vei);
        f[IN]  = -in + Kc_ * ifd / ve;
        f[FEX] = -fex + rectifier(in);
        f[VB]  = -vb + Math::min(ve * fex, VbMax_);
        f[EFD] = -efd + vlv * vb;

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
      void Esst4b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst4b");
        const Model::ParameterReader    reader(data, "Esst4b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpr_       = reader.readReal(Params::Kpr).value_or(Kpr_);
        Kir_       = reader.readNonNegative(Params::Kir).value_or(Kir_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kpm_       = reader.readReal(Params::Kpm).value_or(Kpm_);
        Kim_       = reader.readNonNegative(Params::Kim).value_or(Kim_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        VgMax_     = reader.readReal(Params::VgMax).value_or(VgMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[VM]; });
        monitor_->set(Variable::vc, [this]
                      { return y_.getData()[VC]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vg, [this]
                      { return y_.getData()[VG]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[VLV]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
        monitor_->set(Variable::in, [this]
                      { return y_.getData()[IN]; });
        monitor_->set(Variable::fex, [this]
                      { return y_.getData()[FEX]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst4b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESST4B_MANIFEST>({&Tr_, &Ta_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
