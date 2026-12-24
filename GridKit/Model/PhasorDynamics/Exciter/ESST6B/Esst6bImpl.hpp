/**
 * @file Esst6bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST6B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST6B/Esst6bData.hpp>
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
       * @brief Construct a ESST6B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst6b<scalar_type, index_type>::Esst6b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esst6bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esst6bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esst6bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esst6b<scalar_type, index_type>::~Esst6b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esst6bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESST6B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst6b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst6b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Kpa_ > ZERO<RealT> && Kia_ > ZERO<RealT>, "Kpa and Kia must be positive");
        checks.check(Kff_ + Km_ > ZERO<RealT>, "Kff and Km must not both be zero");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(Klr_ == ZERO<RealT> || ports_.in.template get<Esst6bSignalInputs::ifd>().connected(), "ifd signal is required when Klr is nonzero");
        checks.check(ports_.out.template get<Esst6bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esst6b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};

        if (ports_.in.template get<Esst6bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        const ScalarT ev  = vref - ec - oel1_ * voel;
        const ScalarT vhv = ev + vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT ep  = vhv + vs - oel2_ * voel;
        const ScalarT vb  = ONE<RealT> + vt_on_ * (ec - ONE<RealT>);
        const ScalarT vr  = efd / vb;
        const ScalarT vg  = Kg_ * vr * vb;
        const ScalarT va  = (vr + Km_ * vg) / (Kff_ + Km_);

        y[EFD] = efd_;
        y[VC]  = ec;
        y[XI]  = va;
        y[XD]  = ep;
        y[VG]  = vg;
        y[EP]  = ep;
        y[VA]  = va;
        y[VR]  = vr;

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
      int Esst6b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XI]  = true;
        tag_[XD]  = true;
        tag_[VG]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esst6b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esst6b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esst6b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xi  = y[XI];
        const ScalarT xd  = y[XD];
        const ScalarT vg  = y[VG];
        const ScalarT ep  = y[EP];
        const ScalarT va  = y[VA];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xi_dot  = yp[XI];
        const ScalarT xd_dot  = yp[XD];
        const ScalarT vg_dot  = yp[VG];

        const ScalarT ifd  = w[IFD];
        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT ev   = vref - vc - oel1_ * voel;
        const ScalarT vhv  = ev + vuel_on_ * (Math::max(Kpa_ * ev, Kpa_ * vuel) / Kpa_ - ev);
        const ScalarT vpid = Kpa_ * ep + xi + Kda_ / Tda_ * (ep - xd);
        const ScalarT vm   = Math::clamp(Kff_ * va + Km_ * (va - vg), Vrmin_, Vrmax_);
        const ScalarT vlr  = Math::max(Klr_ * (Kcl_ * Ilr_ - ifd), Vrmin_);
        const ScalarT vb   = ONE<RealT> + vt_on_ * (ec - ONE<RealT>);

        f[EFD] = -efd_dot + (vr * vb - efd) / Ts_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XI]  = -xi_dot + Math::antiwindup(vpid, Kia_ * ep, VaMin_, VaMax_);
        f[XD]  = -xd_dot + (ep - xd) / Tda_;
        f[VG]  = -vg_dot + (Kg_ * vr * vb - vg) / Tg_;
        f[EP]  = -ep + vhv + vs - oel2_ * voel;
        f[VA]  = -va + Math::clamp(vpid, VaMin_, VaMax_);
        f[VR]  = -vr + vm + lr_on_ * (Math::min(vm, vlr) - vm);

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
      void Esst6b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst6b");
        const Model::ParameterReader    reader(data, "Esst6b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_    = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_    = reader.readReal(Params::Kia).value_or(Kia_);
        Kda_    = reader.readReal(Params::Kda).value_or(Kda_);
        Tda_    = reader.readNonNegative(Params::Tda).value_or(Tda_);
        VaMax_  = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_  = reader.readReal(Params::VaMin).value_or(VaMin_);
        Kff_    = reader.readNonNegative(Params::Kff).value_or(Kff_);
        Km_     = reader.readNonNegative(Params::Km).value_or(Km_);
        Kg_     = reader.readReal(Params::Kg).value_or(Kg_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        VRMult_ = reader.readBool(Params::VRMult).value_or(VRMult_);
        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        Ilr_    = reader.readReal(Params::Ilr).value_or(Ilr_);
        Kcl_    = reader.readReal(Params::Kcl).value_or(Kcl_);
        Klr_    = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ts_     = reader.readNonNegative(Params::Ts).value_or(Ts_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[VA]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
        monitor_->set(Variable::vg, [this]
                      { return y_.getData()[VG]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst6b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESST6B_MANIFEST>({&Tr_, &Tda_, &Tg_, &Ts_});

        if (VRMult_)
        {
          vt_on_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (Klr_ != ZERO<RealT>)
        {
          lr_on_ = ONE<RealT>;
        }
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
