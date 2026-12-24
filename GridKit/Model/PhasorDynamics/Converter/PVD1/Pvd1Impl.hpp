/**
 * @file Pvd1Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the PVD1 converter model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/PVD1/Pvd1Data.hpp>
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
       * @brief Construct a PVD1 converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Pvd1<scalar_type, index_type>::Pvd1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Pvd1InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Pvd1ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Pvd1CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Pvd1<scalar_type, index_type>::~Pvd1() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Pvd1SignalOutputs::ir>())
        {
          port.link(&y[Y_IR], &indices[Y_IR]);
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::ii>())
        {
          port.link(&y[Y_II], &indices[Y_II]);
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &indices[PBR]);
        }
        if (auto port = ports_.out.template get<Pvd1SignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &indices[QBR]);
        }
        return 0;
      }

      /**
       * @brief Validate the PVD1 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Pvd1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Pvd1");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Qmn_ < ZERO<RealT> && Qmx_ > ZERO<RealT>, "Qmn must be negative and Qmx positive");
        checks.check(V0_ < V1_, "V0 must be less than V1");
        checks.check(Dqdv_ <= ZERO<RealT>, "Dqdv must not be positive");
        checks.check(fdbd_ <= ZERO<RealT>, "fdbd must not be positive");
        checks.check(Imax_ > ZERO<RealT>, "Imax must be positive");
        checks.check(Vt0_ < Vt1_ && Vt1_ < Vt2_ && Vt2_ < Vt3_, "Vt0 to Vt3 must be increasing");
        checks.check(Vrflag_ == ONE<RealT>, "Vrflag must be 1; partial and permanent voltage cut-out are not modeled");
        checks.check(Ft0_ < Ft1_ && Ft1_ < Ft2_ && Ft2_ < Ft3_, "Ft0 to Ft3 must be increasing");
        checks.check(Frflag_ == ONE<RealT>, "Frflag must be 1; partial and permanent frequency cut-out are not modeled");
        checks.check(lvpnt0_ < Lvpnt1_ && Lvpnt1_ < Vtmax_, "lvpnt0, Lvpnt1 and Vtmax must be increasing");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Pvd1: cannot initialize with invalid configuration\n";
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
        const ScalarT freq{freq_};
        const ScalarT freqref{freqref_};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT qref{this->toComponentBase(qref_)};

        const ScalarT vci = vi + Xc_ * this->toComponentBase(ir);
        const ScalarT vcr = vr - Xc_ * this->toComponentBase(ii);
        const ScalarT vc  = std::sqrt(vcr * vcr + vci * vci);
        W0_               = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT ip  = this->toComponentBase(pbr / ec) / Math::linseg(ec, lvpnt0_, Lvpnt1_, ONE<RealT>);
        const ScalarT iqx{ZERO<RealT>};
        const ScalarT iq     = this->toComponentBase(qbr / ec) + iqx;
        const ScalarT ifirst = Math::clamp(iq + pprio_ * (ip - iq), -Imax_, Imax_);
        const ScalarT irem   = std::sqrt(Math::max(Imax_ * Imax_ - ifirst * ifirst, ZERO<RealT>));
        const ScalarT ipmax  = irem + pprio_ * (Imax_ - irem);
        const ScalarT pdrp   = Ddn_ / W0_ * Math::min(W0_ * (freqref - freq - fdbd_), ZERO<RealT>);
        const ScalarT vdiv   = Math::max(ec, Vtmin_);
        const ScalarT iqmax  = Imax_ + pprio_ * (irem - Imax_);
        const ScalarT qdrp   = Math::clamp(Dqdv_ * Math::deadband2(vc, V0_, V1_), Qmn_, Qmx_);

        y[IQ]   = iq;
        y[IP]   = ip;
        y[FM]   = freq;
        y[VC]   = vc;
        y[IREM] = irem;
        y[IPL]  = Math::min(Math::max((pref + paux + pdrp) / vdiv, ZERO<RealT>), ipmax);
        y[IQL]  = Math::min(Math::max((qref + qdrp) / vdiv, -iqmax), iqmax);
        y[IQX]  = iqx;
        y[Y_IR] = ir_;
        y[Y_II] = ii_;
        y[PBR]  = pbranch_;
        y[QBR]  = qbranch_;

        w[FREQ]    = ScalarT{freq_};
        w[FREQREF] = ScalarT{freqref_};
        w[PAUX]    = ScalarT{paux_};
        w[PREF]    = ScalarT{pref_};
        w[QREF]    = ScalarT{qref_};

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
      int Pvd1<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[IQ] = in_service_;
        tag_[IP] = in_service_;
        tag_[FM] = in_service_;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Pvd1<scalar_type, index_type>::setIndices()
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
      void Pvd1<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Pvd1<scalar_type, index_type>::scatter()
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
      int Pvd1<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Pvd1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pvd1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        if (!in_service_)
        {
          return this->evaluateOutOfService(y, f);
        }

        const ScalarT iq   = y[IQ];
        const ScalarT ip   = y[IP];
        const ScalarT fm   = y[FM];
        const ScalarT vc   = y[VC];
        const ScalarT irem = y[IREM];
        const ScalarT ipl  = y[IPL];
        const ScalarT iql  = y[IQL];
        const ScalarT iqx  = y[IQX];
        const ScalarT ir   = y[Y_IR];
        const ScalarT ii   = y[Y_II];
        const ScalarT pbr  = y[PBR];
        const ScalarT qbr  = y[QBR];

        const ScalarT iq_dot = yp[IQ];
        const ScalarT ip_dot = yp[IP];
        const ScalarT fm_dot = yp[FM];

        const ScalarT freq    = w[FREQ];
        const ScalarT freqref = w[FREQREF];
        const ScalarT paux    = this->toComponentBase(w[PAUX]);
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT qref    = this->toComponentBase(w[QREF]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vr = w[VR];
        const ScalarT vi = w[VI];

        const ScalarT vcr    = vr - Xc_ * this->toComponentBase(ii);
        const ScalarT vci    = vi + Xc_ * this->toComponentBase(ir);
        const ScalarT wm     = W0_ * fm;
        const ScalarT fv     = Math::linseg(ec, Vt0_, Vt1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(ec, Vt2_, Vt3_, ONE<RealT>));
        const ScalarT ff     = Math::linseg(wm, W0_ * Ft0_, W0_ * Ft1_, ONE<RealT>) * (ONE<RealT> - Math::linseg(wm, W0_ * Ft2_, W0_ * Ft3_, ONE<RealT>));
        const ScalarT pdrp   = Ddn_ / W0_ * Math::min(W0_ * (freqref - fm - fdbd_), ZERO<RealT>);
        const ScalarT qdrp   = Math::clamp(Dqdv_ * Math::deadband2(vc, V0_, V1_), Qmn_, Qmx_);
        const ScalarT vdiv   = Math::max(ec, Vtmin_);
        const ScalarT cut    = fv * ff;
        const ScalarT ipc    = cut * ipl;
        const ScalarT iqc    = cut * iql;
        const ScalarT ifirst = Math::clamp(iqc + pprio_ * (ipc - iqc), -Imax_, Imax_);
        const ScalarT ipmax  = irem + pprio_ * (Imax_ - irem);
        const ScalarT iqmax  = Imax_ + pprio_ * (irem - Imax_);
        const ScalarT ipnet  = ip * Math::linseg(ec, lvpnt0_, Lvpnt1_, ONE<RealT>);
        const ScalarT iqnet  = iq - iqx;

        f[IQ]   = -iq_dot + (iqc - iq) / Tg_;
        f[IP]   = -ip_dot + (ipc - ip) / Tg_;
        f[FM]   = -fm_dot + (freq - fm) / Tf_;
        f[VC]   = -vc + std::sqrt(vcr * vcr + vci * vci);
        f[IREM] = -irem + std::sqrt(Math::max(Imax_ * Imax_ - ifirst * ifirst, ZERO<RealT>));
        f[IPL]  = -ipl + Math::min(Math::max((pref + paux + pdrp) / vdiv, ZERO<RealT>), ipmax);
        f[IQL]  = -iql + Math::min(Math::max((qref + qdrp) / vdiv, -iqmax), iqmax);
        f[IQX]  = -Math::min(iqx, Vtmax_ - ec);
        f[Y_IR] = -this->toComponentBase(ec * ir) + vr * ipnet + vi * iqnet;
        f[Y_II] = -this->toComponentBase(ec * ii) + vi * ipnet - vr * iqnet;
        f[PBR]  = -pbr + vr * ir + vi * ii;
        f[QBR]  = -qbr + vi * ir - vr * ii;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Pvd1<scalar_type, index_type>::evaluateCouplingResidual(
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
      void Pvd1<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Pvd1");
        in_service_ = initial_values.readBool(InitialValue::in_service).value_or(true);
        const Model::ParameterReader reader(data, "Pvd1");

        ir_      = in_service_ ? initial_values.requireReal(InitialValue::ir) : ZERO<RealT>;
        ii_      = in_service_ ? initial_values.requireReal(InitialValue::ii) : ZERO<RealT>;
        pbranch_ = initial_values.requireReal(InitialValue::pbranch);
        qbranch_ = initial_values.requireReal(InitialValue::qbranch);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Pqflag_ = reader.readBool(Params::Pqflag).value_or(Pqflag_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        Qmx_    = reader.readReal(Params::Qmx).value_or(Qmx_);
        Qmn_    = reader.readReal(Params::Qmn).value_or(Qmn_);
        V0_     = reader.readReal(Params::V0).value_or(V0_);
        V1_     = reader.readReal(Params::V1).value_or(V1_);
        Dqdv_   = reader.readReal(Params::Dqdv).value_or(Dqdv_);
        fdbd_   = reader.readReal(Params::fdbd).value_or(fdbd_);
        Ddn_    = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Imax_   = reader.readReal(Params::Imax).value_or(Imax_);
        Vt0_    = reader.readReal(Params::Vt0).value_or(Vt0_);
        Vt1_    = reader.readReal(Params::Vt1).value_or(Vt1_);
        Vt2_    = reader.readReal(Params::Vt2).value_or(Vt2_);
        Vt3_    = reader.readReal(Params::Vt3).value_or(Vt3_);
        Vrflag_ = reader.readReal(Params::Vrflag).value_or(Vrflag_);
        Ft0_    = reader.readReal(Params::Ft0).value_or(Ft0_);
        Ft1_    = reader.readReal(Params::Ft1).value_or(Ft1_);
        Ft2_    = reader.readReal(Params::Ft2).value_or(Ft2_);
        Ft3_    = reader.readReal(Params::Ft3).value_or(Ft3_);
        Frflag_ = reader.readReal(Params::Frflag).value_or(Frflag_);
        Tg_     = reader.readNonNegative(Params::Tg).value_or(Tg_);
        Tf_     = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Vtmax_  = reader.readReal(Params::Vtmax).value_or(Vtmax_);
        Lvpnt1_ = reader.readReal(Params::Lvpnt1).value_or(Lvpnt1_);
        lvpnt0_ = reader.readNonNegative(Params::lvpnt0).value_or(lvpnt0_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Pvd1<scalar_type, index_type>::initializeMonitor()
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
      void Pvd1<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<PVD1_MANIFEST>({&Tg_, &Tf_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        if (Pqflag_)
        {
          pprio_ = ONE<RealT>;
        }
        Vtmin_ = static_cast<RealT>(0.01);
      }

    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
