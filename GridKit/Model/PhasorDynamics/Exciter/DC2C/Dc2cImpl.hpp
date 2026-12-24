/**
 * @file Dc2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DC2C exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC2C/Dc2c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC2C/Dc2cData.hpp>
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
       * @brief Construct a DC2C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dc2c<scalar_type, index_type>::Dc2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Dc2cInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Dc2cExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Dc2cCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Dc2c<scalar_type, index_type>::~Dc2c() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Dc2cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the DC2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dc2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dc2c");

        bus_ports_.verify(checks, this->parent_);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vemin_ < Vemax_, "Vemin must be less than Vemax");
        checks.check(!Spdmlt_ || ports_.in.template get<Dc2cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Dc2cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Dc2c: cannot initialize with invalid configuration\n";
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
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Dc2cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT ve  = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(Ka_ * ev, Ka_ * vuel) / Ka_ - ev);
        const ScalarT vhv = vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        const ScalarT xa{std::clamp(static_cast<RealT>(Ka_ * vlv), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_))};

        y[VE]  = ve;
        y[VC]  = ec;
        y[XA]  = xa;
        y[XF]  = ve;
        y[XLL] = ev;
        y[EV]  = ev;
        y[VHV] = vhv;
        y[VLV] = vlv;
        y[VR]  = Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        y[EFD] = efd_;

        w[OMEGA]   = ScalarT{speed_};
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
      int Dc2c<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XA]  = true;
        tag_[XF]  = true;
        tag_[XLL] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Dc2c<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Dc2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT xa  = y[XA];
        const ScalarT xf  = y[XF];
        const ScalarT xll = y[XLL];
        const ScalarT ev  = y[EV];
        const ScalarT vhv = y[VHV];
        const ScalarT vlv = y[VLV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT omega   = w[OMEGA];
        const ScalarT vref    = w[VREF];
        const ScalarT vs      = w[VS];
        const ScalarT vuel    = w[VUEL];
        const ScalarT voel    = w[VOEL];
        const ScalarT vscl    = w[VSCL];
        const ScalarT vscluel = w[VSCLUEL];
        const ScalarT vscloel = w[VSCLOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vf  = Kf_ / Tf1_ * (ve - xf);
        const ScalarT vll = Math::leadlag(ev, xll, Tc_, Tb_);
        const ScalarT vh  = vll + uel2_ * vuel_on_ * (Math::max(Ka_ * vll, Ka_ * vuel) / Ka_ - vll);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);

        f[VE]  = -ve_dot + Math::antiwindup(ve, (vr - Ke_ * ve - SB_ * Math::qramp(ve - SA_)) / Te_, Vemin_, Vemax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XA]  = -xa_dot + awmoving<ScalarT>(xa, (Ka_ * vlv - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]  = -xf_dot + (ve - xf) / Tf1_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[EV]  = -ev + vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        f[VHV] = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        f[VLV] = -vlv + vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        f[VR]  = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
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
      void Dc2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dc2c");
        const Model::ParameterReader    reader(data, "Dc2c");

        efd_     = initial_values.requireReal(InitialValue::efd);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Vemax_  = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<DC2C_MANIFEST>({&Tr_, &Ta_, &Tb_, &Te_, &Tf1_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
