/**
 * @file RegcbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGCB converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/Regcb.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCB/RegcbData.hpp>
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
       * @brief Construct a REGCB converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::Regcb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RegcbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RegcbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RegcbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regcb<scalar_type, index_type>::~Regcb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RegcbSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<RegcbSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the REGCB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regcb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regcb");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ > ZERO<RealT>, "Xe must be positive");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Regcb: cannot initialize with invalid configuration\n";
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
        const ScalarT qbr{qbranch_};

        rqmax_on_ = ZERO<RealT>;
        rqmin_on_ = ZERO<RealT>;
        if (qbr > std::numeric_limits<RealT>::epsilon() && Iqrmax_ > ZERO<RealT>)
        {
          rqmax_on_ = ONE<RealT>;
        }
        if (qbr < -std::numeric_limits<RealT>::epsilon() && Iqrmin_ < ZERO<RealT>)
        {
          rqmin_on_ = ONE<RealT>;
        }

        const ScalarT idl  = this->toComponentBase(pbr / ec);
        const ScalarT iql  = -this->toComponentBase(qbr / ec);
        const ScalarT vdiv = ONE<RealT> + rate_on_ * (Math::max(ec, Vmmin_) - ONE<RealT>);
        const ScalarT xp   = vdiv * idl;
        const ScalarT ip   = xp / vdiv;
        const ScalarT iq   = -iql;

        y[IQ]   = iq;
        y[XP]   = xp;
        y[VM]   = ec;
        y[EQ]   = Xe_ * ip - Re_ * iq;
        y[ED]   = ec + Re_ * ip + Xe_ * iq;
        y[ITD]  = idl;
        y[ITQ]  = iql;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[PBR]  = pbranch_;
        y[QBR]  = qbranch_;

        w[IPCMD] = ScalarT{ipcmd_};
        w[IQCMD] = ScalarT{iqcmd_};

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
      int Regcb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = in_service_;
        tag_[XP] = in_service_;
        tag_[VM] = in_service_;
        tag_[EQ] = in_service_;
        tag_[ED] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcb<scalar_type, index_type>::setIndices()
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
      void Regcb<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::scatter()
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
      int Regcb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regcb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regcb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT iq  = y[IQ];
        const ScalarT xp  = y[XP];
        const ScalarT vm  = y[VM];
        const ScalarT eq  = y[EQ];
        const ScalarT ed  = y[ED];
        const ScalarT itd = y[ITD];
        const ScalarT itq = y[ITQ];
        const ScalarT ir  = y[Y_IR];
        const ScalarT ii  = y[Y_II];
        const ScalarT pbr = y[PBR];
        const ScalarT qbr = y[QBR];

        const ScalarT iq_dot = yp[IQ];
        const ScalarT xp_dot = yp[XP];
        const ScalarT vm_dot = yp[VM];
        const ScalarT eq_dot = yp[EQ];
        const ScalarT ed_dot = yp[ED];

        const ScalarT ipcmd = this->toComponentBase(w[IPCMD]);
        const ScalarT iqcmd = this->toComponentBase(w[IQCMD]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vdiv  = ONE<RealT> + rate_on_ * (Math::max(vm, Vmmin_) - ONE<RealT>);
        const ScalarT ip    = xp / vdiv;
        const ScalarT fq    = (iqcmd - iq) / Tg_;
        const ScalarT fp    = (vdiv * ipcmd - xp) / Tg_;
        const ScalarT idc   = Math::clamp(itd, -Imax_, Imax_);
        const ScalarT iqc   = Math::clamp(itq, -Imax_, Imax_);
        const ScalarT idmax = dprio_ * Imax_ + (ONE<RealT> - dprio_) * sqrtramp((Imax_ - iqc) * (Imax_ + iqc));
        const ScalarT iqmax = (ONE<RealT> - dprio_) * Imax_ + dprio_ * sqrtramp((Imax_ - idc) * (Imax_ + idc));
        const ScalarT idl   = Math::clamp(itd, -idmax, idmax);
        const ScalarT iql   = Math::clamp(itq, -iqmax, iqmax);

        f[IQ]   = -iq_dot + fq + rqmax_on_ * (Math::min(fq, Iqrmax_) - fq) + rqmin_on_ * (Math::max(fq, Iqrmin_) - fq);
        f[XP]   = -xp_dot + rrpwr<ScalarT>(xp, fp, rrpwr_);
        f[VM]   = -vm_dot + (ec - vm) / Tfltr_;
        f[EQ]   = -eq_dot + (Xe_ * ip - Re_ * iq - eq) / Te_;
        f[ED]   = -ed_dot + (ec + Re_ * ip + Xe_ * iq - ed) / Te_;
        f[ITD]  = -itd + G_ * (ed - ec) - B_ * eq;
        f[ITQ]  = -itq + B_ * (ed - ec) + G_ * eq;
        f[Y_IR] = -this->toComponentBase(ir) + (vr * idl - vi * iql) / ec;
        f[Y_II] = -this->toComponentBase(ii) + (vi * idl + vr * iql) / ec;
        f[PBR]  = -pbr + vr * ir + vi * ii;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regcb<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Regcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regcb");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Regcb");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        ipcmd_   = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);
        iqcmd_   = initial_values.readReal(InitialValue::iqcmd).value_or(iqcmd_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tfltr_    = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Tg_       = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        rrpwr_    = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        Re_       = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_       = reader.readReal(Params::Xe).value_or(Xe_);
        Iqrmax_   = reader.readReal(Params::Iqrmax).value_or(Iqrmax_);
        Iqrmin_   = reader.readReal(Params::Iqrmin).value_or(Iqrmin_);
        Rateflag_ = reader.readBool(Params::Rateflag).value_or(Rateflag_);
        Imax_     = reader.readReal(Params::Imax).value_or(Imax_);
        DQFlag_   = reader.readBool(Params::DQFlag).value_or(DQFlag_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regcb<scalar_type, index_type>::initializeMonitor()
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
      void Regcb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REGCB_MANIFEST>({&Tfltr_, &Tg_, &Te_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        G_     = Re_ / (Re_ * Re_ + Xe_ * Xe_);
        B_     = -Xe_ / (Re_ * Re_ + Xe_ * Xe_);
        Vmmin_ = static_cast<RealT>(0.01);
        if (Rateflag_)
        {
          rate_on_ = ONE<RealT>;
        }
        if (DQFlag_)
        {
          dprio_ = ONE<RealT>;
        }
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
