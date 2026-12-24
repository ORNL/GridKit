/**
 * @file TexsImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TEXS exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/Texs.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/TEXS/TexsData.hpp>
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
       * @brief Construct a TEXS exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Texs<scalar_type, index_type>::Texs(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<TexsInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<TexsExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<TexsCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Texs<scalar_type, index_type>::~Texs() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<TexsSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the TEXS configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Texs<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Texs");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Kvp_ != ZERO<RealT> || Kvi_ != ZERO<RealT>, "Kvp and Kvi must not both be zero");
        checks.check(ViMax_ > ZERO<RealT>, "ViMax must be positive");
        checks.check(Kff_ + Km_ > ZERO<RealT>, "the sum of Kff and Km must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(ports_.out.template get<TexsSignalOutputs::efd>().connected(), "efd output signal must be assigned");
        checks.check(ports_.in.template get<TexsSignalInputs::ifd>().connected(), "ifd input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Texs: cannot initialize with invalid configuration\n";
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

        if (ports_.in.template get<TexsSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<TexsSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT xg   = Kg_ * ifd;
        const ScalarT ev   = Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - ec, -ViMax_, ViMax_);
        vsrc_              = static_cast<RealT>(ec);
        const ScalarT vr   = (efd + Xc_ * ifd) / ec;
        const ScalarT vpid = (vr + Km_ * xg) / (Kff_ + Km_);

        y[XG]   = xg;
        y[VC]   = ec;
        y[XD]   = ev;
        y[XI]   = vpid - Kvp_ * ev;
        y[EV]   = ev;
        y[VPID] = vpid;
        y[VA]   = vr;
        y[VR]   = vr;
        y[EFD]  = efd_;

        w[IFD]  = ScalarT{ifd_};
        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};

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
      int Texs<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XG] = true;
        tag_[VC] = true;
        tag_[XD] = true;
        tag_[XI] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Texs<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Texs<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Texs<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xg   = y[XG];
        const ScalarT vc   = y[VC];
        const ScalarT xd   = y[XD];
        const ScalarT xi   = y[XI];
        const ScalarT ev   = y[EV];
        const ScalarT vpid = y[VPID];
        const ScalarT va   = y[VA];
        const ScalarT vr   = y[VR];
        const ScalarT efd  = y[EFD];

        const ScalarT xg_dot = yp[XG];
        const ScalarT vc_dot = yp[VC];
        const ScalarT xd_dot = yp[XD];
        const ScalarT xi_dot = yp[XI];

        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT upi = Kvp_ * ev + xi;
        const ScalarT vlr = Math::ramp(Klr_ * (Kcl_ * Ilr_ - ifd));

        f[XG]   = -xg_dot + (Kg_ * ifd - xg) / Tg_;
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XD]   = -xd_dot + (ev - xd) / Tvd_;
        f[XI]   = -xi_dot + Math::antiwindup(upi, Kvi_ * ev, Vrmin_, Vrmax_);
        f[EV]   = -ev + Math::clamp(vref + vs + vuel_on_ * vuel + voel_on_ * voel - vc, -ViMax_, ViMax_);
        f[VPID] = -vpid + Math::clamp(upi, Vrmin_, Vrmax_) + Kvd_ / Tvd_ * (ev - xd);
        f[VA]   = -va + Math::clamp(Kff_ * vpid + Km_ * (vpid - xg), Vrmin_, Vrmax_);
        f[VR]   = -vr + Math::min(va, vlr);
        f[EFD]  = -efd + (flag_on_ * ec + (ONE<RealT> - flag_on_) * vsrc_) * vr - Xc_ * ifd;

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
      void Texs<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Texs");
        const Model::ParameterReader    reader(data, "Texs");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kvp_   = reader.readReal(Params::Kvp).value_or(Kvp_);
        Kvi_   = reader.readReal(Params::Kvi).value_or(Kvi_);
        Kvd_   = reader.readReal(Params::Kvd).value_or(Kvd_);
        Tvd_   = reader.readNonNegative(Params::Tvd).value_or(Tvd_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        Kff_   = reader.readReal(Params::Kff).value_or(Kff_);
        Km_    = reader.readReal(Params::Km).value_or(Km_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kg_    = reader.readReal(Params::Kg).value_or(Kg_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Kcl_   = reader.readReal(Params::Kcl).value_or(Kcl_);
        Klr_   = reader.readReal(Params::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);
        Xc_    = reader.readReal(Params::Xc).value_or(Xc_);
        Flag_  = reader.readBool(Params::Flag).value_or(Flag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vpid, [this]
                      { return y_.getData()[VPID]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Texs<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TEXS_MANIFEST>({&Tr_, &Tvd_, &Tg_});

        if (Flag_)
        {
          flag_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
