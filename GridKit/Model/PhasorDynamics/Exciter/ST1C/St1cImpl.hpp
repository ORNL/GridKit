/**
 * @file St1cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST1C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1cData.hpp>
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
       * @brief Construct a ST1C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::St1c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<St1cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<St1cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<St1cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::~St1c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<St1cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ST1C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St1c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St1c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<St1cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Klr is nonzero");
        checks.check(ports_.out.template get<St1cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "St1c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<St1cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vi   = Math::clamp(vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec, ViMin_, ViMax_);
        const ScalarT vh2  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vhv2 = vh2 + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh2, Ka_ * vscluel) / Ka_ - vh2);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Ka_ * vhv2, Ka_ * voel) / Ka_ - vhv2);
        const ScalarT vlv2 = vl2 + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl2, Ka_ * vscloel) / Ka_ - vl2);
        const ScalarT va{std::clamp(static_cast<RealT>(Ka_ * vlv2), VaMin_, VaMax_)};
        const ScalarT vsum = va + vos2_ * vs - Klr_ * Math::ramp(ifd - Ilr_);
        const ScalarT vh3  = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);

        y[VA]   = va;
        y[VC]   = ec;
        y[XLL]  = vlv2;
        y[XLL1] = vlv2;
        y[XF]   = efd;
        y[VI]   = vi;
        y[VHV2] = vhv2;
        y[VLV2] = vlv2;
        y[VHV3] = vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        y[VLV3] = efd;
        y[EFD]  = efd_;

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
      int St1c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VA]   = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XLL1] = true;
        tag_[XF]   = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* St1c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int St1c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT va   = y[VA];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xll1 = y[XLL1];
        const ScalarT xf   = y[XF];
        const ScalarT vi   = y[VI];
        const ScalarT vhv2 = y[VHV2];
        const ScalarT vlv2 = y[VLV2];
        const ScalarT vhv3 = y[VHV3];
        const ScalarT vlv3 = y[VLV3];
        const ScalarT efd  = y[EFD];

        const ScalarT va_dot   = yp[VA];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xll1_dot = yp[XLL1];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ifd     = w[IFD];
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vf   = Kf_ / Tf_ * (vlv3 - xf);
        const ScalarT vh2  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Ka_ * vhv2, Ka_ * voel) / Ka_ - vhv2);
        const ScalarT vll  = Math::leadlag(vlv2, xll, Tc_, Tb_);
        const ScalarT vsum = va + vos2_ * vs - Klr_ * Math::ramp(ifd - Ilr_);
        const ScalarT vh3  = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);
        const ScalarT vl3  = vhv3 + oel3_ * voel_on_ * (Math::min(vhv3, voel) - vhv3);

        f[VA]   = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va) / Ta_, VaMin_, VaMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (vlv2 - xll) / Tb_;
        f[XLL1] = -xll1_dot + (vll - xll1) / Tb1_;
        f[XF]   = -xf_dot + (vlv3 - xf) / Tf_;
        f[VI]   = -vi + Math::clamp(vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf, ViMin_, ViMax_);
        f[VHV2] = -vhv2 + vh2 + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh2, Ka_ * vscluel) / Ka_ - vh2);
        f[VLV2] = -vlv2 + vl2 + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl2, Ka_ * vscloel) / Ka_ - vl2);
        f[VHV3] = -vhv3 + vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        f[VLV3] = -vlv3 + vl3 + scl3_ * vscloel_on_ * (Math::min(vl3, vscloel) - vl3);
        f[EFD]  = -efd + Math::max(Math::min(vlv3, ec * Vrmax_ - Kc_ * ifd), ec * Vrmin_);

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
      void St1c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St1c");
        const Model::ParameterReader    reader(data, "St1c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_   = reader.readInteger(Params::SCL).value_or(SCL_);
        VOS_   = reader.readInteger(Params::VOS).value_or(VOS_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Klr_   = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[VI]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[VLV3]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ST1C_MANIFEST>({&Tr_, &Tb_, &Tb1_, &Ta_, &Tf_});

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
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
