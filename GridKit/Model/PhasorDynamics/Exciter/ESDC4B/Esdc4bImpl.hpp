/**
 * @file Esdc4bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESDC4B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESDC4B/Esdc4bData.hpp>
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
       * @brief Construct a ESDC4B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esdc4b<scalar_type, index_type>::Esdc4b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esdc4bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc4bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esdc4bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esdc4b<scalar_type, index_type>::~Esdc4b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esdc4bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESDC4B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esdc4b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esdc4b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Kp_ != ZERO<RealT> || Ki_ != ZERO<RealT>, "Kp and Ki must not both be zero");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(!Spdmlt_ || ports_.in.template get<Esdc4bSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Esdc4bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esdc4b: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Esdc4bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esdc4bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT ve  = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT ev  = vref + vs + (ONE<RealT> - uel2_) * vuel - (ONE<RealT> - oel2_) * voel - ec;
        const ScalarT vr  = Ke_ * ve + SB_ * Math::qramp(ve - SA_);
        const ScalarT vlv = vr / (Ka_ * ec);

        y[VE]   = ve;
        y[VC]   = ec;
        y[XI]   = vlv - Kp_ * ev;
        y[XD]   = ev;
        y[XA]   = vr;
        y[XF]   = ve;
        y[EV]   = ev;
        y[VPID] = vlv;
        y[VR]   = vr;
        y[EFD]  = efd_;

        w[OMEGA] = ScalarT{speed_};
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
      int Esdc4b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE] = true;
        tag_[VC] = true;
        tag_[XI] = true;
        tag_[XD] = true;
        tag_[XA] = true;
        tag_[XF] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esdc4b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esdc4b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esdc4b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esdc4b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve   = y[VE];
        const ScalarT vc   = y[VC];
        const ScalarT xi   = y[XI];
        const ScalarT xd   = y[XD];
        const ScalarT xa   = y[XA];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vpid = y[VPID];
        const ScalarT vr   = y[VR];
        const ScalarT efd  = y[EFD];

        const ScalarT ve_dot = yp[VE];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xi_dot = yp[XI];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xa_dot = yp[XA];
        const ScalarT xf_dot = yp[XF];

        const ScalarT omega = w[OMEGA];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vf   = Kf_ / Tf_ * (ve - xf);
        const ScalarT upid = Kp_ * ev + xi + Kd_ / Td_ * (ev - xd);
        const ScalarT vhv  = vpid + uel2_ * vuel_on_ * (Math::max(vpid, vuel) - vpid);
        const ScalarT vlv  = vhv + oel2_ * voel_on_ * (Math::min(vhv, voel) - vhv);

        f[VE]   = -ve_dot + awmin<ScalarT>(ve, (vr - Ke_ * ve - SB_ * Math::qramp(ve - SA_)) / Te_, Vemin_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XI]   = -xi_dot + Math::antiwindup(upid, Ki_ * ev, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[XD]   = -xd_dot + (ev - xd) / Td_;
        f[XA]   = -xa_dot + awmoving<ScalarT>(xa, (Ka_ * ec * vlv - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]   = -xf_dot + (ve - xf) / Tf_;
        f[EV]   = -ev + vref + vs + (ONE<RealT> - uel2_) * vuel - (ONE<RealT> - oel2_) * voel - vc - vf;
        f[VPID] = -vpid + Math::clamp(upid, Vrmin_ / Ka_, Vrmax_ / Ka_);
        f[VR]   = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[EFD]  = -efd + (ONE<RealT> + spd_on_ * omega) * ve;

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
      void Esdc4b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esdc4b");
        const Model::ParameterReader    reader(data, "Esdc4b");

        efd_   = initial_values.requireReal(InitialValue::efd);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Kp_     = reader.readReal(Params::Kp).value_or(Kp_);
        Ki_     = reader.readReal(Params::Ki).value_or(Ki_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esdc4b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[VPID]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esdc4b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESDC4B_MANIFEST>({&Tr_, &Ta_, &Td_, &Te_, &Tf_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
