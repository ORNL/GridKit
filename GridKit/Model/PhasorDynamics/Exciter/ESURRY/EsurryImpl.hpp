/**
 * @file EsurryImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESURRY exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/Esurry.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESURRY/EsurryData.hpp>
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
       * @brief Construct a ESURRY exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esurry<scalar_type, index_type>::Esurry(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<EsurryInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<EsurryExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<EsurryCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esurry<scalar_type, index_type>::~Esurry() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<EsurrySignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESURRY configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esurry<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esurry");

        bus_ports_.verify(checks, this->parent_);

        checks.check(K10_ > ZERO<RealT>, "K10 must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Kd_ == ZERO<RealT>) || ports_.in.template get<EsurrySignalInputs::ifd>().connected(), "ifd signal is required when Kc or Kd is nonzero");
        checks.check(!Spdmlt_ || ports_.in.template get<EsurrySignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<EsurrySignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esurry: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT ve{ve_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT iref{iref_};
        const ScalarT vuel{vuel_};

        const ScalarT vfe = Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        const ScalarT ev  = vref + vs - ec;

        y[VE]    = ve_;
        y[VC]    = ec;
        y[VT1]   = vfe;
        y[XF]    = vfe;
        y[X2]    = ev;
        y[X1]    = ev;
        y[EV]    = ev;
        y[VR]    = Math::clamp(K10_ * ev + iref + vuel - K16_ * vfe, Vrmin_, Vrmax_);
        y[VFE]   = vfe;
        y[VRECT] = ve * rectifier(Kc_ * ifd / ve);
        y[EFD]   = efd_;

        w[OMEGA] = ScalarT{speed_};
        w[IFD]   = ScalarT{ifd_};
        w[VREF]  = ScalarT{vref_};
        w[VS]    = ScalarT{vs_};
        w[IREF]  = ScalarT{iref_};
        w[VUEL]  = ScalarT{vuel_};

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
      int Esurry<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[VT1] = true;
        tag_[XF]  = true;
        tag_[X2]  = true;
        tag_[X1]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esurry<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esurry<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esurry<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT ve    = y[VE];
        const ScalarT vc    = y[VC];
        const ScalarT vt1   = y[VT1];
        const ScalarT xf    = y[XF];
        const ScalarT x2    = y[X2];
        const ScalarT x1    = y[X1];
        const ScalarT ev    = y[EV];
        const ScalarT vr    = y[VR];
        const ScalarT vfe   = y[VFE];
        const ScalarT vrect = y[VRECT];
        const ScalarT efd   = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT vt1_dot = yp[VT1];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x1_dot  = yp[X1];

        const ScalarT omega = w[OMEGA];
        const ScalarT ifd   = w[IFD];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT iref  = w[IREF];
        const ScalarT vuel  = w[VUEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT v1 = Math::leadlag(ev, x1, Ta_, Tb_);
        const ScalarT v2 = Math::leadlag(v1, x2, Tc_, Td_);
        const ScalarT vf = Kf_ / Tf_ * (vt1 - xf);

        f[VE]    = -ve_dot + awmin<ScalarT>(ve, (vr - vfe) / Te_, ZERO<RealT>);
        f[VC]    = -vc_dot + (ec - vc) / Tr_;
        f[VT1]   = -vt1_dot + (vfe - vt1) / T1_;
        f[XF]    = -xf_dot + (vt1 - xf) / Tf_;
        f[X2]    = -x2_dot + (v1 - x2) / Td_;
        f[X1]    = -x1_dot + (ev - x1) / Tb_;
        f[EV]    = -ev + vref + vs - vc;
        f[VR]    = -vr + Math::clamp(K10_ * v2 + iref + vuel - K16_ * vt1 - vf, Vrmin_, Vrmax_);
        f[VFE]   = -vfe + Ke_ * ve + SB_ * Math::qramp(ve - SA_) + Kd_ * ifd;
        f[VRECT] = -vrect + ve * rectifier(Kc_ * ifd / ve);
        f[EFD]   = -efd + vrect + spd_on_ * omega * vrect;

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
      void Esurry<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esurry");
        const Model::ParameterReader    reader(data, "Esurry");

        efd_   = initial_values.requireReal(InitialValue::efd);
        ve_    = initial_values.requireReal(InitialValue::ve);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        ifd_   = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        iref_  = initial_values.readReal(InitialValue::iref).value_or(iref_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        K10_    = reader.readReal(Params::K10).value_or(K10_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        K16_    = reader.readReal(Params::K16).value_or(K16_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Kc_     = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kd_     = reader.readReal(Params::Kd).value_or(Kd_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[VE]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vfe, [this]
                      { return y_.getData()[VFE]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esurry<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESURRY_MANIFEST>({&Tr_, &Tb_, &Td_, &T1_, &Tf_, &Te_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);

        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
