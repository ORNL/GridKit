/**
 * @file Esst7bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST7B exciter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST7B/Esst7bData.hpp>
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
       * @brief Construct a ESST7B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::Esst7b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Esst7bInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Esst7bExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Esst7bCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Esst7b<scalar_type, index_type>::~Esst7b() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Esst7bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &indices[EFD]);
        }
        return 0;
      }

      /**
       * @brief Validate the ESST7B configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst7b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst7b");

        bus_ports_.verify(checks, this->parent_);

        checks.check(Kpa_ > ZERO<RealT>, "Kpa must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vmin_ < Vmax_, "Vmin must be less than Vmax");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(ports_.out.template get<Esst7bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Esst7b: cannot initialize with invalid configuration\n";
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
        const ScalarT vscl{vscl_};

        if (ports_.in.template get<Esst7bSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esst7bSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vsum    = vref + vscl + uel1_ * vuel + oel1_ * voel;
        const ScalarT vlv1    = vsum + oel2_ * voel_on_ * (Math::min(vsum, voel) - vsum);
        const ScalarT vhv1    = vlv1 + uel2_ * vuel_on_ * (Math::max(vlv1, vuel) - vlv1);
        const ScalarT vrf     = Math::clamp(vhv1, Vmin_, Vmax_);
        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT vp      = Kpa_ * (vrf + vs - ec);
        const ScalarT xf      = Kia_ * efd;
        const ScalarT vhv     = Math::max(vp, efd_min - Kh_ * xf);
        const ScalarT vlv     = Math::min(vhv, efd_max - Kl_ * xf);

        y[EFD] = efd_;
        y[VC]  = ec;
        y[XG]  = ec;
        y[XLL] = vlv;
        y[XF]  = xf;
        y[VRF] = vrf;
        y[VPI] = vlv + xf;
        y[VR]  = efd;

        w[VREF] = ScalarT{vref_};
        w[VS]   = ScalarT{vs_};
        w[VUEL] = ScalarT{vuel_};
        w[VOEL] = ScalarT{voel_};
        w[VSCL] = ScalarT{vscl_};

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
      int Esst7b<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD] = true;
        tag_[VC]  = true;
        tag_[XG]  = true;
        tag_[XLL] = true;
        tag_[XF]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VREAL]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VREAL]        = bus->Vr();
        w[VIMAG]        = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Esst7b<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Esst7b<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Esst7b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT efd = y[EFD];
        const ScalarT vc  = y[VC];
        const ScalarT xg  = y[XG];
        const ScalarT xll = y[XLL];
        const ScalarT xf  = y[XF];
        const ScalarT vrf = y[VRF];
        const ScalarT vpi = y[VPI];
        const ScalarT vr  = y[VR];

        const ScalarT efd_dot = yp[EFD];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xg_dot  = yp[XG];
        const ScalarT xll_dot = yp[XLL];
        const ScalarT xf_dot  = yp[XF];

        const ScalarT vref = w[VREF];
        const ScalarT vs   = w[VS];
        const ScalarT vuel = w[VUEL];
        const ScalarT voel = w[VOEL];
        const ScalarT vscl = w[VSCL];

        const ScalarT ec = std::sqrt(w[VREAL] * w[VREAL] + w[VIMAG] * w[VIMAG]);

        const ScalarT vsum    = vref + vscl + uel1_ * vuel + oel1_ * voel;
        const ScalarT vlv1    = vsum + oel2_ * voel_on_ * (Math::min(vsum, voel) - vsum);
        const ScalarT vhv1    = vlv1 + uel2_ * vuel_on_ * (Math::max(vlv1, vuel) - vlv1);
        const ScalarT efd_min = ec * Vrmin_;
        const ScalarT efd_max = ec * Vrmax_;
        const ScalarT vp      = Kpa_ * (vrf + vs - Math::leadlag(vc, xg, Tg_, Tf_));
        const ScalarT vhv     = Math::max(vp, efd_min - Kh_ * xf);
        const ScalarT vlv     = Math::min(vhv, efd_max - Kl_ * xf);
        const ScalarT vlv2    = vpi + oel3_ * voel_on_ * (Math::min(vpi, voel) - vpi);
        const ScalarT vhv2    = vlv2 + uel3_ * vuel_on_ * (Math::max(vlv2, vuel) - vlv2);

        f[EFD] = -efd_dot + (vr - efd) / Ts_;
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XG]  = -xg_dot + (vc - xg) / Tf_;
        f[XLL] = -xll_dot + (vlv - xll) / Tb_;
        f[XF]  = -xf_dot + (Kia_ * vr - xf) / Tia_;
        f[VRF] = -vrf + Math::clamp(vhv1, Vmin_, Vmax_);
        f[VPI] = -vpi + Math::leadlag(vlv, xll, Tc_, Tb_) + xf;
        f[VR]  = -vr + Math::clamp(vhv2, efd_min, efd_max);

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
      void Esst7b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst7b");
        const Model::ParameterReader    reader(data, "Esst7b");

        efd_  = initial_values.requireReal(InitialValue::efd);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_ = initial_values.readReal(InitialValue::vscl).value_or(vscl_);

        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Kpa_   = reader.readReal(Params::Kpa).value_or(Kpa_);
        Kia_   = reader.readNonNegative(Params::Kia).value_or(Kia_);
        Tia_   = reader.readNonNegative(Params::Tia).value_or(Tia_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tg_    = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Kl_    = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Kh_    = reader.readNonNegative(Params::Kh).value_or(Kh_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Vmax_  = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_  = reader.readReal(Params::Vmin).value_or(Vmin_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        Ts_    = reader.readNonNegative(Params::Ts).value_or(Ts_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[EFD]; });
        monitor_->set(Variable::vrf, [this]
                      { return y_.getData()[VRF]; });
        monitor_->set(Variable::vpi, [this]
                      { return y_.getData()[VPI]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[VR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst7b<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<ESST7B_MANIFEST>({&Tr_, &Tia_, &Tb_, &Tf_, &Ts_});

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
      }

    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
