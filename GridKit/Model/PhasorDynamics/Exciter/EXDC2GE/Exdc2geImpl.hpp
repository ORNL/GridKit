/**
 * @file Exdc2geImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the EXDC2GE exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2GE/Exdc2ge.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/EXDC2GE/Exdc2geData.hpp>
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
       * @brief Construct a EXDC2GE exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Exdc2ge<scalar_type, index_type>::Exdc2ge(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Exdc2geInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Exdc2geExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Exdc2geCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Exdc2ge<scalar_type, index_type>::~Exdc2ge() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Exdc2geSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the EXDC2GE configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Exdc2ge<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Exdc2ge");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Exdc2geSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Exdc2ge: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<Exdc2geSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Exdc2geSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT efdp = efd / (ONE<RealT> + omega);
        const ScalarT ev   = vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec;
        const ScalarT xa{std::clamp(static_cast<RealT>(Ka_ * ev), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_))};
        const ScalarT saturation = SB_ * Math::qramp(efdp - SA_);

        Keff_ = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = static_cast<RealT>((Vrmax_ / static_cast<RealT>(10.0) - saturation) / efdp);
        }

        y[EFDP] = efdp;
        y[VC]   = ec;
        y[XLL]  = ev;
        y[XA]   = xa;
        y[XF]   = efdp;
        y[XF2]  = efdp;
        y[EV]   = ev;
        y[VR]   = Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        y[VFE]  = Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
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
      int Exdc2ge<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFDP] = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XA]   = true;
        tag_[XF]   = true;
        tag_[XF2]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Exdc2ge<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Exdc2ge<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Exdc2ge<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Exdc2ge<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efdp = y[EFDP];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xa   = y[XA];
        const ScalarT xf   = y[XF];
        const ScalarT xf2  = y[XF2];
        const ScalarT ev   = y[EV];
        const ScalarT vr   = y[VR];
        const ScalarT vfe  = y[VFE];
        const ScalarT efd  = y[EFD];

        const ScalarT efdp_dot = yp[EFDP];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xa_dot   = yp[XA];
        const ScalarT xf_dot   = yp[XF];
        const ScalarT xf2_dot  = yp[XF2];

        const ScalarT omega = w[OMEGA];
        const ScalarT vref  = w[VREF];
        const ScalarT vs    = w[VS];
        const ScalarT vuel  = w[VUEL];
        const ScalarT voel  = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vf = Kf_ / Tf1_ * (xf2 - xf);

        f[EFDP] = -efdp_dot + (vr - vfe) / Te_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (ev - xll) / Tb_;
        f[XA]   = -xa_dot + awmoving<ScalarT>(xa, (Ka_ * Math::leadlag(ev, xll, Tc_, Tb_) - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]   = -xf_dot + (xf2 - xf) / Tf1_;
        f[XF2]  = -xf2_dot + (efdp - xf2) / Tf2_;
        f[EV]   = -ev + vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc - vf;
        f[VR]   = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[VFE]  = -vfe + Keff_ * efdp + SB_ * Math::qramp(efdp - SA_);
        f[EFD]  = -efd + (ONE<RealT> + omega) * efdp;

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
      void Exdc2ge<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Exdc2ge");
        const Model::ParameterReader    reader(data, "Exdc2ge");

        efd_   = initial_values.requireReal(InitialValue::efd);
        speed_ = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_  = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_    = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_  = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_  = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_    = reader.readReal(Params::Ke).value_or(Ke_);
        Te_    = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_   = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Tf2_   = reader.readNonNegative(Params::Tf2).value_or(Tf2_);
        E1_    = reader.readReal(Params::E1).value_or(E1_);
        SE1_   = reader.readReal(Params::SE1).value_or(SE1_);
        E2_    = reader.readReal(Params::E2).value_or(E2_);
        SE2_   = reader.readReal(Params::SE2).value_or(SE2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Exdc2ge<scalar_type, index_type>::initializeMonitor()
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
      void Exdc2ge<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<EXDC2GE_MANIFEST>({&Tr_, &Ta_, &Tb_, &Te_, &Tf1_, &Tf2_});

        std::tie(SA_, SB_) = saturationCoefficients(E1_, SE1_, E2_, SE2_);
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
