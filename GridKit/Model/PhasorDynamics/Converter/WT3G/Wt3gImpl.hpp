/**
 * @file Wt3gImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the WT3G converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G/Wt3g.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/WT3G/Wt3gData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Converter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a WT3G converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Wt3g<scalar_type, index_type>::Wt3g(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Wt3gInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3gExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Wt3gCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Wt3g<scalar_type, index_type>::~Wt3g() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Wt3gSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Wt3gSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the WT3G configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Wt3g<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Wt3g");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Lpp_ > ZERO<RealT>, "Lpp must be positive");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(zerox_ < brkpt_, "zerox must be less than brkpt");
        checks.check(LVPnt0_ < LVPnt1_ && LVPnt1_ < VLim_, "LVPnt0, LVPnt1, and VLim must be increasing");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Wt3g: cannot initialize with invalid configuration\n";
          return 1;
        }
        if (!in_service_)
        {
          return this->initializeOutOfService();
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT pbr{pbranch_};
        const ScalarT eqcmd{eqcmd_};

        y[EQ]   = eqcmd;
        y[IP]   = this->toComponentBase(pbr / ec) / Math::linseg(ec, LVPnt0_, LVPnt1_, ONE<RealT>);
        y[VM]   = ec;
        y[IQX]  = VLim_ - ec - (VLim_ - ec);
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[PBR]  = pbranch_;
        y[QBR]  = qbranch_;

        w[EQCMD] = ScalarT{eqcmd_};
        w[IPCMD] = ScalarT{ipcmd_};

        w_.setDataUpdated();
        auto* h = h_.getData();
        h[H_IR] = y[Y_IR];
        h[H_II] = y[Y_II];
        h_.setDataUpdated();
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
      int Wt3g<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EQ] = in_service_;
        tag_[IP] = in_service_;
        tag_[VM] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        auto*       h_indices = h_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        bus.setCurrentIndices(&h_indices[H_IR], &h_.getData()[H_IR]);
        h_indices_.setDataUpdated();
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::scatter()
      {
        const auto* h   = h_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        if (bus.canScatter())
        {
          bus->Ir() += h[H_IR];
          bus->Ii() += h[H_II];
        }
      }

      template <typename scalar_type, typename index_type>
      int Wt3g<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Wt3g<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3g<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT eq  = y[EQ];
        const ScalarT ip  = y[IP];
        const ScalarT vm  = y[VM];
        const ScalarT iqx = y[IQX];
        const ScalarT ir  = y[Y_IR];
        const ScalarT ii  = y[Y_II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT eq_dot = yp[EQ];
        const ScalarT ip_dot = yp[IP];
        const ScalarT vm_dot = yp[VM];

        const ScalarT eqcmd = w[EQCMD];
        const ScalarT ipcmd = this->toComponentBase(w[IPCMD]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT il      = Math::linseg(vm, zerox_, brkpt_, LVPL1_) + KL_ * Math::ramp(vm - brkpt_);
        const ScalarT ip_rate = rrpwr<ScalarT>(ip, (ipcmd - ip) / Td_, rrpwr_);
        const ScalarT ipnet   = ip * Math::linseg(ec, LVPnt0_, LVPnt1_, ONE<RealT>);
        const ScalarT iqnet   = (eq - ec) / Lpp_ - iqx;

        f[EQ]   = -eq_dot + (eqcmd - eq) / Td_;
        f[IP]   = -ip_dot + ip_rate + lvpl_on_ * (Math::min(ip_rate, (il - ip) / TIME_CONSTANT_MINIMUM<RealT>) - ip_rate);
        f[VM]   = -vm_dot + (ec - vm) / T_LVPL_;
        f[IQX]  = -Math::min(iqx, VLim_ - ec);
        f[Y_IR] = -this->toComponentBase(ec * ir) + vr * ipnet + vi * iqnet;
        f[Y_II] = -this->toComponentBase(ec * ii) + vi * ipnet - vr * iqnet;
        f[PBR]  = -pbr + vr * ir + vi * ii;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Wt3g<scalar_type, index_type>::evaluateCouplingResidual(
          const ScalarT* y,
          const ScalarT*,
          const ScalarT*,
          ScalarT* h)
      {
        h[H_IR] = in_service_ ? y[Y_IR] : ScalarT{0};
        h[H_II] = in_service_ ? y[Y_II] : ScalarT{0};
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
      void Wt3g<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Wt3g");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Wt3g");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        eqcmd_   = initial_values.readReal(InitialValue::eqcmd).value_or(eqcmd_);
        ipcmd_   = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Lpp_    = reader.readReal(Params::Lpp).value_or(Lpp_);
        LVPLSW_ = reader.readBool(Params::LVPLSW).value_or(LVPLSW_);
        rrpwr_  = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        brkpt_  = reader.readReal(Params::brkpt).value_or(brkpt_);
        zerox_  = reader.readNonNegative(Params::zerox).value_or(zerox_);
        LVPL1_  = reader.readNonNegative(Params::LVPL1).value_or(LVPL1_);
        VLim_   = reader.readReal(Params::VLim).value_or(VLim_);
        LVPnt1_ = reader.readReal(Params::LVPnt1).value_or(LVPnt1_);
        LVPnt0_ = reader.readNonNegative(Params::LVPnt0).value_or(LVPnt0_);
        Td_     = reader.readNonNegative(Params::Td).value_or(Td_);
        T_LVPL_ = reader.readNonNegative(Params::T_LVPL).value_or(T_LVPL_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[Y_IR]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[Y_II]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[PBR]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[QBR]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Wt3g<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<WT3G_MANIFEST>({&Td_, &T_LVPL_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        KL_ = static_cast<RealT>(100.0);
        if (LVPLSW_ && LVPL1_ > ZERO<RealT>)
        {
          lvpl_on_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
