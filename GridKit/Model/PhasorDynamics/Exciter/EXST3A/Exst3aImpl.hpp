/**
 * @file Exst3aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXST3A exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3A/Exst3a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXST3A/Exst3aData.hpp>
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
       * @brief Construct a EXST3A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exst3a<scalar_type, index_type>::Exst3a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Exst3aInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Exst3aExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Exst3aCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exst3a<scalar_type, index_type>::~Exst3a() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exst3a<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Exst3aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXST3A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exst3a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exst3a");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Kj_ > ZERO<RealT>, "Kj must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kp_ + Ki_ > ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<Exst3aSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check((Kir_ == ZERO<RealT> && Kii_ == ZERO<RealT>) || (ports_.in.template get<Exst3aSignalInputs::ir>().connected() && ports_.in.template get<Exst3aSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check(ports_.out.template get<Exst3aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exst3a<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exst3a: cannot initialize with invalid configuration\n";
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
        const ScalarT omega{speed_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Exst3aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exst3aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vei   = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ver   = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT ve    = std::sqrt(ver * ver + vei * vei);
        const ScalarT vrect = ve * rectifier(Kc_ * ifd / ve);
        const ScalarT vi    = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, ViMin_, ViMax_);
        const ScalarT va    = Kj_ * vi;
        const ScalarT vg    = Math::min(Kg_ * efd, VgMax_);

        y[VR]    = std::clamp(static_cast<RealT>(Ka_ * (va - vg)), Vrmin_, Vrmax_);
        y[VC]    = ec;
        y[XLL]   = vi;
        y[VI]    = vi;
        y[VRECT] = vrect;
        y[VB]    = Math::min(vrect + omega * vrect, VbMax_);
        y[EFD]   = efd_;

        w[OMEGA] = ScalarT{speed_};
        w[IR]    = ScalarT{ir_};
        w[II]    = ScalarT{ii_};
        w[IFD]   = ScalarT{ifd_};
        w[VREF]  = ScalarT{vref_};
        w[VS]    = ScalarT{vs_};
        w[VUEL]  = ScalarT{vuel_};
        w[VOEL]  = ScalarT{voel_};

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
      int Exst3a<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VR]  = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exst3a<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exst3a<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exst3a<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exst3a<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exst3a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vr    = y[VR];
        const ScalarT vc    = y[VC];
        const ScalarT xll   = y[XLL];
        const ScalarT vi    = y[VI];
        const ScalarT vrect = y[VRECT];
        const ScalarT vb    = y[VB];
        const ScalarT efd   = y[EFD];

        const ScalarT vr_dot  = yp[VR];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT omega = w[OMEGA];
        const ScalarT ir    = this->toComponentBase(w[IR]);
        const ScalarT ii    = this->toComponentBase(w[II]);
        const ScalarT ifd   = w[IFD];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT va  = Kj_ * Math::leadlag(vi, xll, Tc_, Tb_);
        const ScalarT vg  = Math::min(Kg_ * efd, VgMax_);
        const ScalarT ver = Kpr_ * vtr - Kpi_ * vti - Kir_ * ii - Kii_ * ir;
        const ScalarT vei = Kpr_ * vti + Kpi_ * vtr + Kir_ * ir - Kii_ * ii;
        const ScalarT ve  = std::sqrt(ver * ver + vei * vei);

        f[VR]    = -vr_dot + Math::antiwindup(vr, (Ka_ * (va - vg) - vr) / Ta_, Vrmin_, Vrmax_);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[XLL]   = -xll_dot + (vi - xll) / Tb_;
        f[VI]    = -vi + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc, ViMin_, ViMax_);
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[VB]    = -vb + Math::min(vrect + omega * vrect, VbMax_);
        f[EFD]   = -efd + vr * vb;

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
      void Exst3a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exst3a");
        const Model::ParameterReader    reader(data, "Exst3a");

        efd_   = initial_values.requireReal(InitialValue::efd);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ir_    = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_    = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_     = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_     = reader.readReal(Params::ViMin).value_or(ViMin_);
        Kj_        = reader.readReal(Params::Kj).value_or(Kj_);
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

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exst3a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[VI]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Exst3a<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXST3A_MANIFEST>({&Tr_, &Tb_, &Ta_});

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
