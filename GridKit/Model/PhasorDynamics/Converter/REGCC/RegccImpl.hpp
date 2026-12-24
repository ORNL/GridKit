/**
 * @file RegccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REGCC converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/Regcc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/REGCC/RegccData.hpp>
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
       * @brief Construct a REGCC converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Regcc<scalar_type, index_type>::Regcc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RegccInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RegccExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RegccCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Regcc<scalar_type, index_type>::~Regcc() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Regcc<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RegccSignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<RegccSignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<RegccSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<RegccSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the REGCC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Regcc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Regcc");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Xe_ > ZERO<RealT>, "Xe must be positive");
        checks.check(rrpwr_ > ZERO<RealT>, "rrpwr must be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(wmin_ < ZERO<RealT> && wmax_ > ZERO<RealT>, "wmin must be negative and wmax positive");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Regcc<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Regcc: cannot initialize with invalid configuration\n";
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

        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];
        const ScalarT ec = std::sqrt(vr * vr + vi * vi);
        const ScalarT ir{ir_};
        const ScalarT ii{ii_};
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

        const ScalarT delta = std::atan2(vi, vr);
        const ScalarT idl   = this->toComponentBase(pbr / ec);
        const ScalarT iql   = -this->toComponentBase(qbr / ec);
        const ScalarT cosd  = std::cos(delta);
        const ScalarT vdiv  = ONE<RealT> + rate_on_ * (Math::max(ec, Vmmin_) - ONE<RealT>);
        const ScalarT ipref = vdiv * idl;
        const ScalarT sind  = std::sin(delta);
        const ScalarT ep    = ipref / vdiv - this->toComponentBase(ir * cosd + ii * sind);
        const ScalarT ip    = Math::clamp(Kip_ * ep + idl, -Imax_, Imax_);
        const ScalarT iqref = -iql;
        const ScalarT eiq   = iqref - this->toComponentBase(ir * sind - ii * cosd);
        const ScalarT xq    = -iql;
        const ScalarT iq    = Math::clamp(Kip_ * eiq + xq, -Imax_, Imax_);
        const ScalarT vd    = vr * cosd + vi * sind;
        const ScalarT vq    = vi * cosd - vr * sind;

        y[XQ]    = xq;
        y[XP]    = idl;
        y[VM]    = ec;
        y[EQ]    = vq - Re_ * iq + Xe_ * ip;
        y[ED]    = vd + Re_ * ip + Xe_ * iq;
        y[IQREF] = iqref;
        y[IPREF] = ipref;
        y[XPLL]  = ZERO<RealT>;
        y[DELTA] = delta;
        y[ITD]   = idl;
        y[ITQ]   = iql;
        y[Y_IR]  = ir_;
        y[Y_II]  = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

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
      int Regcc<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XQ]    = in_service_;
        tag_[XP]    = in_service_;
        tag_[VM]    = in_service_;
        tag_[EQ]    = in_service_;
        tag_[ED]    = in_service_;
        tag_[IQREF] = in_service_;
        tag_[IPREF] = in_service_;
        tag_[XPLL]  = in_service_;
        tag_[DELTA] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Regcc<scalar_type, index_type>::setIndices()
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
      void Regcc<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Regcc<scalar_type, index_type>::scatter()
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
      int Regcc<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Regcc<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regcc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT xq    = y[XQ];
        const ScalarT xp    = y[XP];
        const ScalarT vm    = y[VM];
        const ScalarT eq    = y[EQ];
        const ScalarT ed    = y[ED];
        const ScalarT iqref = y[IQREF];
        const ScalarT ipref = y[IPREF];
        const ScalarT xpll  = y[XPLL];
        const ScalarT delta = y[DELTA];
        const ScalarT itd   = y[ITD];
        const ScalarT itq   = y[ITQ];
        const ScalarT ir    = y[Y_IR];
        const ScalarT ii    = y[Y_II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT xq_dot    = yp[XQ];
        const ScalarT xp_dot    = yp[XP];
        const ScalarT vm_dot    = yp[VM];
        const ScalarT eq_dot    = yp[EQ];
        const ScalarT ed_dot    = yp[ED];
        const ScalarT iqref_dot = yp[IQREF];
        const ScalarT ipref_dot = yp[IPREF];
        const ScalarT xpll_dot  = yp[XPLL];
        const ScalarT delta_dot = yp[DELTA];

        const ScalarT ipcmd = this->toComponentBase(w[IPCMD]);
        const ScalarT iqcmd = this->toComponentBase(w[IQCMD]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT cosd  = std::cos(delta);
        const ScalarT sind  = std::sin(delta);
        const ScalarT vd    = vr * cosd + vi * sind;
        const ScalarT vq    = vi * cosd - vr * sind;
        const ScalarT vdiv  = ONE<RealT> + rate_on_ * (Math::max(vm, Vmmin_) - ONE<RealT>);
        const ScalarT ep    = ipref / vdiv - this->toComponentBase(ir * cosd + ii * sind);
        const ScalarT eiq   = iqref - this->toComponentBase(ir * sind - ii * cosd);
        const ScalarT ip    = Math::clamp(Kip_ * ep + xp, -Imax_, Imax_);
        const ScalarT iq    = Math::clamp(Kip_ * eiq + xq, -Imax_, Imax_);
        const ScalarT fq    = (iqcmd - iqref) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT fp    = (vdiv * ipcmd - ipref) / TIME_CONSTANT_MINIMUM<RealT>;
        const ScalarT er    = ed * cosd - eq * sind - vr;
        const ScalarT ei    = ed * sind + eq * cosd - vi;
        const ScalarT iur   = G_ * er - B_ * ei;
        const ScalarT iui   = B_ * er + G_ * ei;
        const ScalarT idc   = Math::clamp(itd, -Imax_, Imax_);
        const ScalarT iqc   = Math::clamp(itq, -Imax_, Imax_);
        const ScalarT idmax = dprio_ * Imax_ + (ONE<RealT> - dprio_) * std::sqrt(Math::ramp(Imax_ * Imax_ - iqc * iqc));
        const ScalarT iqmax = (ONE<RealT> - dprio_) * Imax_ + dprio_ * std::sqrt(Math::ramp(Imax_ * Imax_ - idc * idc));
        const ScalarT idl   = Math::clamp(itd, -idmax, idmax);
        const ScalarT iql   = Math::clamp(itq, -iqmax, iqmax);

        f[XQ]    = -xq_dot + Math::antiwindup(xq, Kii_ * eiq, -Imax_, Imax_);
        f[XP]    = -xp_dot + Math::antiwindup(xp, Kii_ * ep, -Imax_, Imax_);
        f[VM]    = -vm_dot + (ec - vm) / Tfltr_;
        f[EQ]    = -eq_dot + (vq - Re_ * iq + Xe_ * ip - eq) / Te_;
        f[ED]    = -ed_dot + (vd + Re_ * ip + Xe_ * iq - ed) / Te_;
        f[IQREF] = -iqref_dot + fq + rqmax_on_ * (Math::min(fq, Iqrmax_) - fq) + rqmin_on_ * (Math::max(fq, Iqrmin_) - fq);
        f[IPREF] = -ipref_dot + rrpwr<ScalarT>(ipref, fp, rrpwr_);
        f[XPLL]  = -xpll_dot + Math::above(vm, Vdip_) * Math::antiwindup(xpll, Kipll_ * vq, wmin_, wmax_);
        f[DELTA] = -delta_dot + Math::clamp(Kppll_ * vq + xpll, wmin_, wmax_);
        f[ITD]   = -itd + (vr * iur + vi * iui) / ec;
        f[ITQ]   = -itq + (vr * iui - vi * iur) / ec;
        f[Y_IR]  = -this->toComponentBase(ir) + (vr * idl - vi * iql) / ec;
        f[Y_II]  = -this->toComponentBase(ii) + (vi * idl + vr * iql) / ec;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Regcc<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Regcc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Regcc");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Regcc");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        ipcmd_   = initial_values.readReal(InitialValue::ipcmd).value_or(ipcmd_);
        iqcmd_   = initial_values.readReal(InitialValue::iqcmd).value_or(iqcmd_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Tfltr_    = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Te_       = reader.readNonNegative(Params::Te).value_or(Te_);
        rrpwr_    = reader.readReal(Params::rrpwr).value_or(rrpwr_);
        Re_       = reader.readNonNegative(Params::Re).value_or(Re_);
        Xe_       = reader.readReal(Params::Xe).value_or(Xe_);
        Iqrmax_   = reader.readReal(Params::Iqrmax).value_or(Iqrmax_);
        Iqrmin_   = reader.readReal(Params::Iqrmin).value_or(Iqrmin_);
        Rateflag_ = reader.readBool(Params::Rateflag).value_or(Rateflag_);
        Imax_     = reader.readReal(Params::Imax).value_or(Imax_);
        DQFlag_   = reader.readBool(Params::DQFlag).value_or(DQFlag_);
        Kip_      = reader.readNonNegative(Params::Kip).value_or(Kip_);
        Kii_      = reader.readNonNegative(Params::Kii).value_or(Kii_);
        Kppll_    = reader.readNonNegative(Params::Kppll).value_or(Kppll_);
        Kipll_    = reader.readNonNegative(Params::Kipll).value_or(Kipll_);
        wmax_     = reader.readReal(Params::wmax).value_or(wmax_);
        wmin_     = reader.readReal(Params::wmin).value_or(wmin_);
        Vdip_     = reader.readReal(Params::Vdip).value_or(Vdip_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Regcc<scalar_type, index_type>::initializeMonitor()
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
        monitor_->set(Variable::delta, [this]
                      { return y_.getData()[DELTA]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Regcc<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REGCC_MANIFEST>({&Tfltr_, &Te_});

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
