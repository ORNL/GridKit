/**
 * @file St6cptiImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST6CPTI exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST6CPTI/St6cpti.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST6CPTI/St6cptiData.hpp>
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
       * @brief Construct a ST6CPTI exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St6cpti<scalar_type, index_type>::St6cpti(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<St6cptiInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<St6cptiExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<St6cptiCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      St6cpti<scalar_type, index_type>::~St6cpti() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St6cpti<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<St6cptiSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ST6CPTI configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St6cpti<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St6cpti");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(4), "OEL must be 0, 1, 2, 3, or 4");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(4), "UEL must be 0, 1, 2, 3, or 4");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(4), "SCL must be 0, 1, 2, 3, or 4");
        checks.check(Kpa_ > ZERO<RealT> && Kia_ > ZERO<RealT>, "Kpa and Kia must be positive");
        checks.check(Kff_ + Km_ > ZERO<RealT>, "Kff and Km must not both be zero");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(VmMin_ < VmMax_, "VmMin must be less than VmMax");
        checks.check(SW1_ >= static_cast<IdxT>(1) && SW1_ <= static_cast<IdxT>(2), "SW1 must be 1 or 2");
        checks.check(Kp_ > ZERO<RealT> || (sw_on_ == ONE<RealT> && Ki_ > ZERO<RealT>), "Kp must be positive, or Ki when SW1 is 1");
        checks.check(VbMax_ > ZERO<RealT>, "VbMax must be positive");
        checks.check(sw_on_ == ZERO<RealT> || (ki_re_ == ZERO<RealT> && ki_im_ == ZERO<RealT>) || (ports_.in.template get<St6cptiSignalInputs::ir>().connected() && ports_.in.template get<St6cptiSignalInputs::ii>().connected()), "ir and ii signals are required when Ki or Kp and Xl are nonzero");
        checks.check((Kc_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<St6cptiSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Klr is nonzero");
        checks.check(ports_.out.template get<St6cptiSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St6cpti<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "St6cpti: cannot initialize with invalid configuration\n";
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
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<St6cptiSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St6cptiSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St6cptiSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St6cptiSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vei  = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ver  = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT ve   = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);
        const ScalarT vb   = Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        const ScalarT vg   = Kg_ * efd;
        const ScalarT ev   = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh2  = ev + uel2_ * vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT vx   = ec + vh2 + scl2_ * vscluel_on_ * (Math::max(Kpa_ * vh2, Kpa_ * vscluel) / Kpa_ - vh2);
        const ScalarT vhv2 = vx - ec;
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Kpa_ * vhv2, Kpa_ * voel) / Kpa_ - vhv2);
        const ScalarT ep   = vl2 + scl2_ * vscloel_on_ * (Math::min(Kpa_ * vl2, Kpa_ * vscloel) / Kpa_ - vl2) + vs + uel3_ * vuel + oel3_ * voel + scl3_ * vscl;
        const ScalarT vm   = efd / vb;
        const ScalarT va   = (vm + Km_ * vg) / (Kff_ + Km_);

        y[VM]   = vm;
        y[VC]   = ec;
        y[VLR]  = Math::max(Klr_ * (Kcl_ * Ilr_ - ifd), Vrmin_);
        y[XI]   = va;
        y[VG]   = vg;
        y[XD]   = ep;
        y[VX]   = vx;
        y[VA]   = va;
        y[VHV4] = vm;
        y[VR]   = vm;
        y[VB]   = vb;
        y[EFD]  = efd_;

        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[IFD]     = ScalarT{ifd_};
        w[VREF]    = ScalarT{vref_};
        w[VS]      = ScalarT{vs_};
        w[VUEL]    = ScalarT{vuel_};
        w[VOEL]    = ScalarT{voel_};
        w[VSCL]    = ScalarT{vscl_};
        w[VSCLUEL] = ScalarT{vscluel_};
        w[VSCLOEL] = ScalarT{vscloel_};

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
      int St6cpti<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VM]  = true;
        tag_[VC]  = true;
        tag_[VLR] = true;
        tag_[XI]  = true;
        tag_[VG]  = true;
        tag_[XD]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int St6cpti<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void St6cpti<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int St6cpti<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* St6cpti<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int St6cpti<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vm   = y[VM];
        const ScalarT vc   = y[VC];
        const ScalarT vlr  = y[VLR];
        const ScalarT xi   = y[XI];
        const ScalarT vg   = y[VG];
        const ScalarT xd   = y[XD];
        const ScalarT vx   = y[VX];
        const ScalarT va   = y[VA];
        const ScalarT vhv4 = y[VHV4];
        const ScalarT vr   = y[VR];
        const ScalarT vb   = y[VB];
        const ScalarT efd  = y[EFD];

        const ScalarT vm_dot  = yp[VM];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vlr_dot = yp[VLR];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT vg_dot  = yp[VG];
        const ScalarT xd_dot  = yp[XD];

        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT ifd     = w[IFD];
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec  = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT vtr = w[VREAL];
        const ScalarT vti = w[VIMAG];

        const ScalarT ev     = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vh2    = ev + uel2_ * vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT vhv2   = vx - vc;
        const ScalarT vl2    = vhv2 + oel2_ * voel_on_ * (Math::min(Kpa_ * vhv2, Kpa_ * voel) / Kpa_ - vhv2);
        const ScalarT ep     = vl2 + scl2_ * vscloel_on_ * (Math::min(Kpa_ * vl2, Kpa_ * vscloel) / Kpa_ - vl2) + vs + uel3_ * vuel + oel3_ * voel + scl3_ * vscl;
        const ScalarT vpid   = Kpa_ * ep + xi + Kda_ / Tda_ * (ep - xd);
        const ScalarT va_max = VaMax_ + lr_on_ * (Math::min(VaMax_, vlr) - VaMax_);
        const ScalarT vi     = Math::clamp(Kff_ * va + Km_ * (va - vg), Vrmin_, Vrmax_);
        const ScalarT vh4    = vi + uel4_ * vuel_on_ * (Math::max(vi, vuel) - vi);
        const ScalarT vl4    = vhv4 + oel4_ * voel_on_ * (Math::min(vhv4, voel) - vhv4);
        const ScalarT ver    = kp_re_ * vtr - kp_im_ * vti - ki_re_ * ii - ki_im_ * ir;
        const ScalarT vei    = kp_re_ * vti + kp_im_ * vtr + ki_re_ * ir - ki_im_ * ii;
        const ScalarT ve     = std::sqrt(sw_on_ * (ver * ver + vei * vei) + (ONE<RealT> - sw_on_) * Kp_ * Kp_);

        f[VM]   = -vm_dot + Math::antiwindup(vm, (vr + lr_on_ * (Math::min(vr, vlr) - vr) - vm) / Ta_, VmMin_, VmMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[VLR]  = -vlr_dot + (Math::max(Klr_ * (Kcl_ * Ilr_ - ifd), Vrmin_) - vlr) / TIME_CONSTANT_MINIMUM<RealT>;
        f[XI]   = -xi_dot + awmoving<ScalarT>(vpid, Kia_ * ep, static_cast<ScalarT>(VaMin_), va_max);
        f[VG]   = -vg_dot + (Kg_ * efd - vg) / Tg_;
        f[XD]   = -xd_dot + (ep - xd) / Tda_;
        f[VX]   = -vx + vc + vh2 + scl2_ * vscluel_on_ * (Math::max(Kpa_ * vh2, Kpa_ * vscluel) / Kpa_ - vh2);
        f[VA]   = -va + Math::clamp(vpid, VaMin_, va_max);
        f[VHV4] = -vhv4 + vh4 + scl4_ * vscluel_on_ * (Math::max(vh4, vscluel) - vh4);
        f[VR]   = -vr + vl4 + scl4_ * vscloel_on_ * (Math::min(vl4, vscloel) - vl4);
        f[VB]   = -vb + Math::min(ve * rectifier(Kc_ * ifd / ve), VbMax_);
        f[EFD]  = -efd + vm * vb;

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
      void St6cpti<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St6cpti");
        const Model::ParameterReader    reader(data, "St6cpti");

        efd_     = initial_values.requireReal(InitialValue::efd);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        mva_       = reader.readReal(Params::mva).value_or(mva_);
        OEL_       = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_       = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_       = reader.readInteger(Params::SCL).value_or(SCL_);
        SW1_       = reader.readInteger(Params::SW1).value_or(SW1_);
        Tr_        = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_       = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_       = reader.readReal(Params::Kia).value_or(Kia_);
        Kda_       = reader.readReal(Params::Kda).value_or(Kda_);
        Tda_       = reader.readNonNegative(Params::Tda).value_or(Tda_);
        VaMax_     = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_     = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kff_       = reader.readNonNegative(Params::Kff).value_or(Kff_);
        Km_        = reader.readNonNegative(Params::Km).value_or(Km_);
        Kcl_       = reader.readReal(Params::Kcl).value_or(Kcl_);
        Klr_       = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ilr_       = reader.readReal(Params::Ilr).value_or(Ilr_);
        Vrmax_     = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_     = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_        = reader.readNonNegative(Params::Kg).value_or(Kg_);
        Tg_        = reader.readNonNegative(Params::Tg).value_or(Tg_);
        VmMax_     = reader.readReal(Params::VmMax).value_or(VmMax_);
        VmMin_     = reader.readReal(Params::VmMin).value_or(VmMin_);
        Ta_        = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Xl_        = reader.readReal(Params::Xl).value_or(Xl_);
        ThetaPDeg_ = reader.readReal(Params::ThetaPDeg).value_or(ThetaPDeg_);
        Kc_        = reader.readNonNegative(Params::Kc).value_or(Kc_);
        VbMax_     = reader.readReal(Params::VbMax).value_or(VbMax_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St6cpti<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vm, [this]
                      { return y_.getData()[VM]; });
        monitor_->set(Variable::vg, [this]
                      { return y_.getData()[VG]; });
        monitor_->set(Variable::vb, [this]
                      { return y_.getData()[VB]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St6cpti<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ST6CPTI_MANIFEST>({&Tr_, &Tda_, &Tg_, &Ta_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(4))
        {
          oel4_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(4))
        {
          uel4_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(4))
        {
          scl4_ = ONE<RealT>;
        }
        if (Klr_ != ZERO<RealT>)
        {
          lr_on_ = ONE<RealT>;
        }
        const RealT theta = ThetaPDeg_ * std::numbers::pi_v<RealT> / static_cast<RealT>(180.0);
        kp_re_            = Kp_ * std::cos(theta);
        kp_im_            = Kp_ * std::sin(theta);
        ki_re_            = Ki_ + kp_re_ * Xl_;
        ki_im_            = kp_im_ * Xl_;
        if (SW1_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
