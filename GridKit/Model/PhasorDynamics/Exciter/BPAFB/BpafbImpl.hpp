/**
 * @file BpafbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the BPAFB exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFB/Bpafb.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/BPAFB/BpafbData.hpp>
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
       * @brief Construct a BPAFB exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Bpafb<scalar_type, index_type>::Bpafb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<BpafbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<BpafbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<BpafbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Bpafb<scalar_type, index_type>::~Bpafb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Bpafb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<BpafbSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the BPAFB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Bpafb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Bpafb");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Rc_ == ZERO<RealT> && Xc_ == ZERO<RealT>) || (ports_.in.template get<BpafbSignalInputs::ir>().connected() && ports_.in.template get<BpafbSignalInputs::ii>().connected()), "ir and ii signals are required when Rc or Xc is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<BpafbSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Bpafb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Bpafb: cannot initialize with invalid configuration\n";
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
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT ev    = vref + vs - vcmp;
        const ScalarT xa{std::clamp(static_cast<RealT>(Ka_ * ev), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_))};

        y[EFD] = efd_;
        y[VC]  = vcmp;
        y[XLL] = ev;
        y[XA]  = xa;
        y[XF]  = efd;
        y[EV]  = ev;
        y[VR]  = Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        y[VFE] = Ke_ * efd + SB_ * Math::qramp(efd - SA_);

        w[IR]   = ScalarT{ir_};
        w[II]   = ScalarT{ii_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};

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
      int Bpafb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XLL] = true;
        tag_[XA]  = true;
        tag_[XF]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Bpafb<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Bpafb<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Bpafb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Bpafb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Bpafb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xll = y[XLL];
        const ScalarT xa  = y[XA];
        const ScalarT xf  = y[XF];
        const ScalarT ev  = y[EV];
        const ScalarT vr  = y[VR];
        const ScalarT vfe = y[VFE];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT ir   = this->toComponentBase(w[IR]);
        const ScalarT ii   = this->toComponentBase(w[II]);
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT vcmpr = vtr + Rc_ * ir - Xc_ * ii;
        const ScalarT vcmpi = vti + Rc_ * ii + Xc_ * ir;
        const ScalarT vcmp  = std::sqrt(vcmpr * vcmpr + vcmpi * vcmpi);
        const ScalarT vf    = Kf_ / Tf_ * (efd - xf);

        f[EFD] = -efd_dot + (vr - vfe) / Te_;
        f[VC]  = -vc_dot + (vcmp - vc) / Tr_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[XA]  = -xa_dot + awmoving<ScalarT>(xa, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]  = -xf_dot + (efd - xf) / Tf_;
        f[EV]  = -ev + vref + vs - vc - vf;
        f[VR]  = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[VFE] = -vfe + Ke_ * efd + SB_ * Math::qramp(efd - SA_);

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
      void Bpafb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Bpafb");
        const Model::ParameterReader    reader(data, "Bpafb");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ir_   = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_   = initial_values.readReal(InitialValue::ii).value_or(ii_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_   = reader.readReal(Params::mva).value_or(mva_);
        Rc_    = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Bpafb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Bpafb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<BPAFB_MANIFEST>({&Tr_, &Tb_, &Ta_, &Te_, &Tf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
