/**
 * @file RepcbImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the REPCB plant control model.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <numbers>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/Repcb.hpp>
#include <GridKit/Model/PhasorDynamics/Controller/REPCB/RepcbData.hpp>
#include <GridKit/Model/PhasorDynamics/ModelMath.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Controller
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a REPCB plant control from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Repcb<scalar_type, index_type>::Repcb(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<RepcbInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<RepcbExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<RepcbCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Repcb<scalar_type, index_type>::~Repcb() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo1>())
        {
          port.link(&y[WO1], &indices[WO1]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo2>())
        {
          port.link(&y[WO2], &indices[WO2]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo3>())
        {
          port.link(&y[WO3], &indices[WO3]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo4>())
        {
          port.link(&y[WO4], &indices[WO4]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo5>())
        {
          port.link(&y[WO5], &indices[WO5]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo6>())
        {
          port.link(&y[WO6], &indices[WO6]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo7>())
        {
          port.link(&y[WO7], &indices[WO7]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo8>())
        {
          port.link(&y[WO8], &indices[WO8]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo9>())
        {
          port.link(&y[WO9], &indices[WO9]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::wo10>())
        {
          port.link(&y[WO10], &indices[WO10]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po1>())
        {
          port.link(&y[PO1], &indices[PO1]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po2>())
        {
          port.link(&y[PO2], &indices[PO2]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po3>())
        {
          port.link(&y[PO3], &indices[PO3]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po4>())
        {
          port.link(&y[PO4], &indices[PO4]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po5>())
        {
          port.link(&y[PO5], &indices[PO5]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po6>())
        {
          port.link(&y[PO6], &indices[PO6]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po7>())
        {
          port.link(&y[PO7], &indices[PO7]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po8>())
        {
          port.link(&y[PO8], &indices[PO8]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po9>())
        {
          port.link(&y[PO9], &indices[PO9]);
        }
        if (auto port = ports_.out.template get<RepcbSignalOutputs::po10>())
        {
          port.link(&y[PO10], &indices[PO10]);
        }
        return 0;
      }

      /**
       * @brief Validate the REPCB configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Repcb<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Repcb");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "MVABase must be positive");
        checks.check(RefFlag_ == 0 || RefFlag_ == 1 || RefFlag_ == 2, "RefFlag must be 0, 1 or 2");
        checks.check(emin_ < ZERO<RealT> && emax_ > ZERO<RealT>, "emin must be negative and emax positive");
        checks.check(Qmin_ < Qmax_, "Qmin must be less than Qmax");
        checks.check(fdbd1_ <= ZERO<RealT>, "fdbd1 must not be positive");
        checks.check(femin_ < ZERO<RealT> && femax_ > ZERO<RealT>, "femin must be negative and femax positive");
        checks.check(Pmin_ < Pmax_, "Pmin must be less than Pmax");
        checks.check(Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ + Kw7_ + Kw8_ + Kw9_ + Kw10_ > ZERO<RealT>, "at least one Kw must be positive");
        checks.check(!Freqflag_ || Kz1_ + Kz2_ + Kz3_ + Kz4_ + Kz5_ + Kz6_ + Kz7_ + Kz8_ + Kz9_ + Kz10_ > ZERO<RealT>, "Freqflag needs a positive Kz");
        checks.check(ports_.in.template get<RepcbSignalInputs::ir>().connected(), "ir input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::ii>().connected(), "ii input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::p>().connected(), "p input signal must be assigned");
        checks.check(ports_.in.template get<RepcbSignalInputs::q>().connected(), "q input signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Repcb: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];
        const ScalarT ec  = std::sqrt(vtr * vtr + vti * vti);
        const ScalarT wo1{wo1_};
        const ScalarT wo2{wo2_};
        const ScalarT wo3{wo3_};
        const ScalarT wo4{wo4_};
        const ScalarT wo5{wo5_};
        const ScalarT wo6{wo6_};
        const ScalarT wo7{wo7_};
        const ScalarT wo8{wo8_};
        const ScalarT wo9{wo9_};
        const ScalarT wo10{wo10_};
        const ScalarT po1{po1_};
        const ScalarT po2{po2_};
        const ScalarT po3{po3_};
        const ScalarT po4{po4_};
        const ScalarT po5{po5_};
        const ScalarT po6{po6_};
        const ScalarT po7{po7_};
        const ScalarT po8{po8_};
        const ScalarT po9{po9_};
        const ScalarT po10{po10_};
        const ScalarT ir{this->toComponentBase(ir_)};
        const ScalarT ii{this->toComponentBase(ii_)};
        const ScalarT pmw{this->toComponentBase(p_)};
        const ScalarT qmv{this->toComponentBase(q_)};
        const ScalarT freq{freq_};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT freqref{freqref_};

        const ScalarT vci  = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vcr  = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vldc = std::sqrt(vcr * vcr + vci * vci);
        W0_                = TWO<RealT> * std::numbers::pi_v<RealT> * static_cast<RealT>(freq_system_base_);
        const ScalarT wext = (wo1 + wo2 + wo3 + wo4 + wo5 + wo6 + wo7 + wo8 + wo9 + wo10) / (Kw1_ + Kw2_ + Kw3_ + Kw4_ + Kw5_ + Kw6_ + Kw7_ + Kw8_ + Kw9_ + Kw10_);

        ScalarT pext{ZERO<RealT>};
        if (Freqflag_)
        {
          pext = (po1 + po2 + po3 + po4 + po5 + po6 + po7 + po8 + po9 + po10) / (Kz1_ + Kz2_ + Kz3_ + Kz4_ + Kz5_ + Kz6_ + Kz7_ + Kz8_ + Kz9_ + Kz10_);
        }

        const ScalarT qpi = this->toComponentBase(wext);

        ScalarT command = Math::clamp(pmw, Pmin_, Pmax_);
        if (Freqflag_)
        {
          command = this->toComponentBase(pext);
        }

        const ScalarT ef  = Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_);
        const ScalarT epl = freq_on_ * Math::clamp(pref + paux - pmw + droop(ef, Ddn_, Dup_) / W0_, femin_, femax_);
        const ScalarT ppi = Math::clamp(Kpg_ * epl + command, Pmin_, Pmax_);

        y[VMEAS] = comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + Kc_ * qmv);
        y[QMEAS] = qmv;
        y[XPIQ]  = qpi;
        y[XQLAG] = qpi;
        y[PMEAS] = pmw;
        y[XPIP]  = command;
        y[PLAG]  = ppi;
        y[WO1]   = wo1_;
        y[WO2]   = wo2_;
        y[WO3]   = wo3_;
        y[WO4]   = wo4_;
        y[WO5]   = wo5_;
        y[WO6]   = wo6_;
        y[WO7]   = wo7_;
        y[WO8]   = wo8_;
        y[WO9]   = wo9_;
        y[WO10]  = wo10_;
        y[PO1]   = po1_;
        y[PO2]   = po2_;
        y[PO3]   = po3_;
        y[PO4]   = po4_;
        y[PO5]   = po5_;
        y[PO6]   = po6_;
        y[PO7]   = po7_;
        y[PO8]   = po8_;
        y[PO9]   = po9_;
        y[PO10]  = po10_;
        y[QPI]   = qpi;
        y[PPI]   = ppi;
        y[WEXT]  = wext;
        y[PEXT]  = pext;

        w[IR]      = ScalarT{ir_};
        w[II]      = ScalarT{ii_};
        w[PMW]     = ScalarT{p_};
        w[QMV]     = ScalarT{q_};
        w[FREQ]    = ScalarT{freq_};
        w[VAUX]    = ScalarT{vaux_};
        w[QAUX]    = ScalarT{qaux_};
        w[PAUX]    = ScalarT{paux_};
        w[VREF]    = ScalarT{vref_};
        w[QREF]    = ScalarT{qref_};
        w[PFAREF]  = ScalarT{pfaref_};
        w[PREF]    = ScalarT{pref_};
        w[FREQREF] = ScalarT{freqref_};
        w[WREF1]   = ScalarT{wref1_};
        w[WREF2]   = ScalarT{wref2_};
        w[WREF3]   = ScalarT{wref3_};
        w[WREF4]   = ScalarT{wref4_};
        w[WREF5]   = ScalarT{wref5_};
        w[WREF6]   = ScalarT{wref6_};
        w[WREF7]   = ScalarT{wref7_};
        w[WREF8]   = ScalarT{wref8_};
        w[WREF9]   = ScalarT{wref9_};
        w[WREF10]  = ScalarT{wref10_};
        w[PREF1]   = ScalarT{pref1_};
        w[PREF2]   = ScalarT{pref2_};
        w[PREF3]   = ScalarT{pref3_};
        w[PREF4]   = ScalarT{pref4_};
        w[PREF5]   = ScalarT{pref5_};
        w[PREF6]   = ScalarT{pref6_};
        w[PREF7]   = ScalarT{pref7_};
        w[PREF8]   = ScalarT{pref8_};
        w[PREF9]   = ScalarT{pref9_};
        w[PREF10]  = ScalarT{pref10_};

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
      int Repcb<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VMEAS] = true;
        tag_[QMEAS] = true;
        tag_[XPIQ]  = true;
        tag_[XQLAG] = true;
        tag_[PMEAS] = true;
        tag_[XPIP]  = true;
        tag_[PLAG]  = true;
        tag_[WO1]   = true;
        tag_[WO2]   = true;
        tag_[WO3]   = true;
        tag_[WO4]   = true;
        tag_[WO5]   = true;
        tag_[WO6]   = true;
        tag_[WO7]   = true;
        tag_[WO8]   = true;
        tag_[WO9]   = true;
        tag_[WO10]  = true;
        tag_[PO1]   = true;
        tag_[PO2]   = true;
        tag_[PO3]   = true;
        tag_[PO4]   = true;
        tag_[PO5]   = true;
        tag_[PO6]   = true;
        tag_[PO7]   = true;
        tag_[PO8]   = true;
        tag_[PO9]   = true;
        tag_[PO10]  = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Repcb<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Repcb<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Repcb<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT vmeas = y[VMEAS];
        const ScalarT qmeas = y[QMEAS];
        const ScalarT xpiq  = y[XPIQ];
        const ScalarT xqlag = y[XQLAG];
        const ScalarT pmeas = y[PMEAS];
        const ScalarT xpip  = y[XPIP];
        const ScalarT plag  = y[PLAG];
        const ScalarT wo1   = y[WO1];
        const ScalarT wo2   = y[WO2];
        const ScalarT wo3   = y[WO3];
        const ScalarT wo4   = y[WO4];
        const ScalarT wo5   = y[WO5];
        const ScalarT wo6   = y[WO6];
        const ScalarT wo7   = y[WO7];
        const ScalarT wo8   = y[WO8];
        const ScalarT wo9   = y[WO9];
        const ScalarT wo10  = y[WO10];
        const ScalarT po1   = y[PO1];
        const ScalarT po2   = y[PO2];
        const ScalarT po3   = y[PO3];
        const ScalarT po4   = y[PO4];
        const ScalarT po5   = y[PO5];
        const ScalarT po6   = y[PO6];
        const ScalarT po7   = y[PO7];
        const ScalarT po8   = y[PO8];
        const ScalarT po9   = y[PO9];
        const ScalarT po10  = y[PO10];
        const ScalarT qpi   = y[QPI];
        const ScalarT ppi   = y[PPI];
        const ScalarT wext  = y[WEXT];
        const ScalarT pext  = y[PEXT];

        const ScalarT vmeas_dot = yp[VMEAS];
        const ScalarT qmeas_dot = yp[QMEAS];
        const ScalarT xpiq_dot  = yp[XPIQ];
        const ScalarT xqlag_dot = yp[XQLAG];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT xpip_dot  = yp[XPIP];
        const ScalarT plag_dot  = yp[PLAG];
        const ScalarT wo1_dot   = yp[WO1];
        const ScalarT wo2_dot   = yp[WO2];
        const ScalarT wo3_dot   = yp[WO3];
        const ScalarT wo4_dot   = yp[WO4];
        const ScalarT wo5_dot   = yp[WO5];
        const ScalarT wo6_dot   = yp[WO6];
        const ScalarT wo7_dot   = yp[WO7];
        const ScalarT wo8_dot   = yp[WO8];
        const ScalarT wo9_dot   = yp[WO9];
        const ScalarT wo10_dot  = yp[WO10];
        const ScalarT po1_dot   = yp[PO1];
        const ScalarT po2_dot   = yp[PO2];
        const ScalarT po3_dot   = yp[PO3];
        const ScalarT po4_dot   = yp[PO4];
        const ScalarT po5_dot   = yp[PO5];
        const ScalarT po6_dot   = yp[PO6];
        const ScalarT po7_dot   = yp[PO7];
        const ScalarT po8_dot   = yp[PO8];
        const ScalarT po9_dot   = yp[PO9];
        const ScalarT po10_dot  = yp[PO10];

        const ScalarT ir      = this->toComponentBase(w[IR]);
        const ScalarT ii      = this->toComponentBase(w[II]);
        const ScalarT pmw     = this->toComponentBase(w[PMW]);
        const ScalarT qmv     = this->toComponentBase(w[QMV]);
        const ScalarT freq    = w[FREQ];
        const ScalarT vaux    = w[VAUX];
        const ScalarT qaux    = this->toComponentBase(w[QAUX]);
        const ScalarT paux    = this->toComponentBase(w[PAUX]);
        const ScalarT vref    = w[VREF];
        const ScalarT qref    = this->toComponentBase(w[QREF]);
        const ScalarT pfaref  = w[PFAREF];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT freqref = w[FREQREF];
        const ScalarT wref1   = w[WREF1];
        const ScalarT wref2   = w[WREF2];
        const ScalarT wref3   = w[WREF3];
        const ScalarT wref4   = w[WREF4];
        const ScalarT wref5   = w[WREF5];
        const ScalarT wref6   = w[WREF6];
        const ScalarT wref7   = w[WREF7];
        const ScalarT wref8   = w[WREF8];
        const ScalarT wref9   = w[WREF9];
        const ScalarT wref10  = w[WREF10];
        const ScalarT pref1   = w[PREF1];
        const ScalarT pref2   = w[PREF2];
        const ScalarT pref3   = w[PREF3];
        const ScalarT pref4   = w[PREF4];
        const ScalarT pref5   = w[PREF5];
        const ScalarT pref6   = w[PREF6];
        const ScalarT pref7   = w[PREF7];
        const ScalarT pref8   = w[PREF8];
        const ScalarT pref9   = w[PREF9];
        const ScalarT pref10  = w[PREF10];

        const ScalarT ec  = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);
        const ScalarT vtr = w[VR];
        const ScalarT vti = w[VI];

        const ScalarT vcr  = vtr - Rc_ * ir + Xc_ * ii;
        const ScalarT vci  = vti - Rc_ * ii - Xc_ * ir;
        const ScalarT vldc = std::sqrt(vcr * vcr + vci * vci);
        const ScalarT sfrz = Math::above(ec, Vfrz_);
        const ScalarT erq  = v_on_ * (vref + vaux - vmeas) + q_on_ * (qref + qaux - qmeas) + pf_on_ * (pmeas * std::tan(pfaref) - qmeas);
        const ScalarT eql  = Math::clamp(Math::deadband2(erq, -dbd_, dbd_), emin_, emax_);
        const ScalarT ef   = Math::deadband2(W0_ * (freqref - freq), W0_ * fdbd1_, W0_ * fdbd2_);
        const ScalarT epl  = freq_on_ * Math::clamp(pref + paux - pmeas + droop(ef, Ddn_, Dup_) / W0_, femin_, femax_);

        f[VMEAS] = -vmeas_dot + (comp_on_ * vldc + (ONE<RealT> - comp_on_) * (ec + Kc_ * qmv) - vmeas) / Tfltr_;
        f[QMEAS] = -qmeas_dot + (qmv - qmeas) / Tfltr_;
        f[XPIQ]  = -xpiq_dot + sfrz * (rateq_ * (qpi - Math::clamp(xpiq, Qmin_, Qmax_)) + intq_ * Math::antiwindup(xpiq, eql, Qmin_, Qmax_));
        f[XQLAG] = -xqlag_dot + (qpi - xqlag) / Tfv_;
        f[PMEAS] = -pmeas_dot + (pmw - pmeas) / Tp_;
        f[XPIP]  = -xpip_dot + ratep_ * (ppi - Math::clamp(xpip, Pmin_, Pmax_)) + intp_ * Math::antiwindup(xpip, epl, Pmin_, Pmax_);
        f[PLAG]  = -plag_dot + (ppi - plag) / Tlag_;
        f[WO1]   = -wo1_dot + (Kw1_ * (wref1 + wext) - wo1) / Tw1_;
        f[WO2]   = -wo2_dot + (Kw2_ * (wref2 + wext) - wo2) / Tw2_;
        f[WO3]   = -wo3_dot + (Kw3_ * (wref3 + wext) - wo3) / Tw3_;
        f[WO4]   = -wo4_dot + (Kw4_ * (wref4 + wext) - wo4) / Tw4_;
        f[WO5]   = -wo5_dot + (Kw5_ * (wref5 + wext) - wo5) / Tw5_;
        f[WO6]   = -wo6_dot + (Kw6_ * (wref6 + wext) - wo6) / Tw6_;
        f[WO7]   = -wo7_dot + (Kw7_ * (wref7 + wext) - wo7) / Tw7_;
        f[WO8]   = -wo8_dot + (Kw8_ * (wref8 + wext) - wo8) / Tw8_;
        f[WO9]   = -wo9_dot + (Kw9_ * (wref9 + wext) - wo9) / Tw9_;
        f[WO10]  = -wo10_dot + (Kw10_ * (wref10 + wext) - wo10) / Tw10_;
        f[PO1]   = -po1_dot + (Kz1_ * (pref1 + pext) - po1) / Tw1_;
        f[PO2]   = -po2_dot + (Kz2_ * (pref2 + pext) - po2) / Tw2_;
        f[PO3]   = -po3_dot + (Kz3_ * (pref3 + pext) - po3) / Tw3_;
        f[PO4]   = -po4_dot + (Kz4_ * (pref4 + pext) - po4) / Tw4_;
        f[PO5]   = -po5_dot + (Kz5_ * (pref5 + pext) - po5) / Tw5_;
        f[PO6]   = -po6_dot + (Kz6_ * (pref6 + pext) - po6) / Tw6_;
        f[PO7]   = -po7_dot + (Kz7_ * (pref7 + pext) - po7) / Tw7_;
        f[PO8]   = -po8_dot + (Kz8_ * (pref8 + pext) - po8) / Tw8_;
        f[PO9]   = -po9_dot + (Kz9_ * (pref9 + pext) - po9) / Tw9_;
        f[PO10]  = -po10_dot + (Kz10_ * (pref10 + pext) - po10) / Tw10_;
        f[QPI]   = -qpi + Math::clamp(Kp_ * eql + xpiq, Qmin_, Qmax_);
        f[PPI]   = -ppi + Math::clamp(Kpg_ * epl + xpip, Pmin_, Pmax_);
        f[WEXT]  = -this->toComponentBase(wext) + Math::leadlag(qpi, xqlag, Tft_, Tfv_);
        f[PEXT]  = -this->toComponentBase(pext) + freq_on_ * plag;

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
      void Repcb<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Repcb");
        const Model::ParameterReader    reader(data, "Repcb");

        wo1_     = initial_values.requireReal(InitialValue::wo1);
        wo2_     = initial_values.requireReal(InitialValue::wo2);
        wo3_     = initial_values.requireReal(InitialValue::wo3);
        wo4_     = initial_values.requireReal(InitialValue::wo4);
        wo5_     = initial_values.requireReal(InitialValue::wo5);
        wo6_     = initial_values.requireReal(InitialValue::wo6);
        wo7_     = initial_values.requireReal(InitialValue::wo7);
        wo8_     = initial_values.requireReal(InitialValue::wo8);
        wo9_     = initial_values.requireReal(InitialValue::wo9);
        wo10_    = initial_values.requireReal(InitialValue::wo10);
        po1_     = initial_values.requireReal(InitialValue::po1);
        po2_     = initial_values.requireReal(InitialValue::po2);
        po3_     = initial_values.requireReal(InitialValue::po3);
        po4_     = initial_values.requireReal(InitialValue::po4);
        po5_     = initial_values.requireReal(InitialValue::po5);
        po6_     = initial_values.requireReal(InitialValue::po6);
        po7_     = initial_values.requireReal(InitialValue::po7);
        po8_     = initial_values.requireReal(InitialValue::po8);
        po9_     = initial_values.requireReal(InitialValue::po9);
        po10_    = initial_values.requireReal(InitialValue::po10);
        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        p_       = initial_values.readReal(InitialValue::p).value_or(p_);
        q_       = initial_values.readReal(InitialValue::q).value_or(q_);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        vaux_    = initial_values.readReal(InitialValue::vaux).value_or(vaux_);
        qaux_    = initial_values.readReal(InitialValue::qaux).value_or(qaux_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        qref_    = initial_values.readReal(InitialValue::qref).value_or(qref_);
        pfaref_  = initial_values.readReal(InitialValue::pfaref).value_or(pfaref_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        freqref_ = initial_values.readReal(InitialValue::freqref).value_or(freqref_);
        wref1_   = initial_values.readReal(InitialValue::wref1).value_or(wref1_);
        wref2_   = initial_values.readReal(InitialValue::wref2).value_or(wref2_);
        wref3_   = initial_values.readReal(InitialValue::wref3).value_or(wref3_);
        wref4_   = initial_values.readReal(InitialValue::wref4).value_or(wref4_);
        wref5_   = initial_values.readReal(InitialValue::wref5).value_or(wref5_);
        wref6_   = initial_values.readReal(InitialValue::wref6).value_or(wref6_);
        wref7_   = initial_values.readReal(InitialValue::wref7).value_or(wref7_);
        wref8_   = initial_values.readReal(InitialValue::wref8).value_or(wref8_);
        wref9_   = initial_values.readReal(InitialValue::wref9).value_or(wref9_);
        wref10_  = initial_values.readReal(InitialValue::wref10).value_or(wref10_);
        pref1_   = initial_values.readReal(InitialValue::pref1).value_or(pref1_);
        pref2_   = initial_values.readReal(InitialValue::pref2).value_or(pref2_);
        pref3_   = initial_values.readReal(InitialValue::pref3).value_or(pref3_);
        pref4_   = initial_values.readReal(InitialValue::pref4).value_or(pref4_);
        pref5_   = initial_values.readReal(InitialValue::pref5).value_or(pref5_);
        pref6_   = initial_values.readReal(InitialValue::pref6).value_or(pref6_);
        pref7_   = initial_values.readReal(InitialValue::pref7).value_or(pref7_);
        pref8_   = initial_values.readReal(InitialValue::pref8).value_or(pref8_);
        pref9_   = initial_values.readReal(InitialValue::pref9).value_or(pref9_);
        pref10_  = initial_values.readReal(InitialValue::pref10).value_or(pref10_);

        MVABase_   = reader.readReal(Params::MVABase).value_or(MVABase_);
        RefFlag_   = reader.readInteger(Params::RefFlag).value_or(RefFlag_);
        VcompFlag_ = reader.readBool(Params::VcompFlag).value_or(VcompFlag_);
        Freqflag_  = reader.readBool(Params::Freqflag).value_or(Freqflag_);
        Tfltr_     = reader.readNonNegative(Params::Tfltr).value_or(Tfltr_);
        Kp_        = reader.readNonNegative(Params::Kp).value_or(Kp_);
        Ki_        = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Tft_       = reader.readNonNegative(Params::Tft).value_or(Tft_);
        Tfv_       = reader.readNonNegative(Params::Tfv).value_or(Tfv_);
        Vfrz_      = reader.readNonNegative(Params::Vfrz).value_or(Vfrz_);
        Rc_        = reader.readReal(Params::Rc).value_or(Rc_);
        Xc_        = reader.readReal(Params::Xc).value_or(Xc_);
        Kc_        = reader.readReal(Params::Kc).value_or(Kc_);
        emax_      = reader.readReal(Params::emax).value_or(emax_);
        emin_      = reader.readReal(Params::emin).value_or(emin_);
        dbd_       = reader.readNonNegative(Params::dbd).value_or(dbd_);
        Qmax_      = reader.readReal(Params::Qmax).value_or(Qmax_);
        Qmin_      = reader.readReal(Params::Qmin).value_or(Qmin_);
        Kpg_       = reader.readNonNegative(Params::Kpg).value_or(Kpg_);
        Kig_       = reader.readNonNegative(Params::Kig).value_or(Kig_);
        Tp_        = reader.readNonNegative(Params::Tp).value_or(Tp_);
        fdbd1_     = reader.readReal(Params::fdbd1).value_or(fdbd1_);
        fdbd2_     = reader.readNonNegative(Params::fdbd2).value_or(fdbd2_);
        femax_     = reader.readReal(Params::femax).value_or(femax_);
        femin_     = reader.readReal(Params::femin).value_or(femin_);
        Pmax_      = reader.readReal(Params::Pmax).value_or(Pmax_);
        Pmin_      = reader.readReal(Params::Pmin).value_or(Pmin_);
        Tlag_      = reader.readNonNegative(Params::Tlag).value_or(Tlag_);
        Ddn_       = reader.readNonNegative(Params::Ddn).value_or(Ddn_);
        Dup_       = reader.readNonNegative(Params::Dup).value_or(Dup_);
        Kw1_       = reader.readNonNegative(Params::Kw1).value_or(Kw1_);
        Kz1_       = reader.readNonNegative(Params::Kz1).value_or(Kz1_);
        Tw1_       = reader.readNonNegative(Params::Tw1).value_or(Tw1_);
        Kw2_       = reader.readNonNegative(Params::Kw2).value_or(Kw2_);
        Kz2_       = reader.readNonNegative(Params::Kz2).value_or(Kz2_);
        Tw2_       = reader.readNonNegative(Params::Tw2).value_or(Tw2_);
        Kw3_       = reader.readNonNegative(Params::Kw3).value_or(Kw3_);
        Kz3_       = reader.readNonNegative(Params::Kz3).value_or(Kz3_);
        Tw3_       = reader.readNonNegative(Params::Tw3).value_or(Tw3_);
        Kw4_       = reader.readNonNegative(Params::Kw4).value_or(Kw4_);
        Kz4_       = reader.readNonNegative(Params::Kz4).value_or(Kz4_);
        Tw4_       = reader.readNonNegative(Params::Tw4).value_or(Tw4_);
        Kw5_       = reader.readNonNegative(Params::Kw5).value_or(Kw5_);
        Kz5_       = reader.readNonNegative(Params::Kz5).value_or(Kz5_);
        Tw5_       = reader.readNonNegative(Params::Tw5).value_or(Tw5_);
        Kw6_       = reader.readNonNegative(Params::Kw6).value_or(Kw6_);
        Kz6_       = reader.readNonNegative(Params::Kz6).value_or(Kz6_);
        Tw6_       = reader.readNonNegative(Params::Tw6).value_or(Tw6_);
        Kw7_       = reader.readNonNegative(Params::Kw7).value_or(Kw7_);
        Kz7_       = reader.readNonNegative(Params::Kz7).value_or(Kz7_);
        Tw7_       = reader.readNonNegative(Params::Tw7).value_or(Tw7_);
        Kw8_       = reader.readNonNegative(Params::Kw8).value_or(Kw8_);
        Kz8_       = reader.readNonNegative(Params::Kz8).value_or(Kz8_);
        Tw8_       = reader.readNonNegative(Params::Tw8).value_or(Tw8_);
        Kw9_       = reader.readNonNegative(Params::Kw9).value_or(Kw9_);
        Kz9_       = reader.readNonNegative(Params::Kz9).value_or(Kz9_);
        Tw9_       = reader.readNonNegative(Params::Tw9).value_or(Tw9_);
        Kw10_      = reader.readNonNegative(Params::Kw10).value_or(Kw10_);
        Kz10_      = reader.readNonNegative(Params::Kz10).value_or(Kz10_);
        Tw10_      = reader.readNonNegative(Params::Tw10).value_or(Tw10_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::wext, [this]
                      { return y_.getData()[WEXT]; });
        monitor_->set(Variable::pext, [this]
                      { return y_.getData()[PEXT]; });
        monitor_->set(Variable::vmeas, [this]
                      { return y_.getData()[VMEAS]; });
        monitor_->set(Variable::qmeas, [this]
                      { return y_.getData()[QMEAS]; });
        monitor_->set(Variable::pmeas, [this]
                      { return y_.getData()[PMEAS]; });
        monitor_->set(Variable::wo1, [this]
                      { return y_.getData()[WO1]; });
        monitor_->set(Variable::wo2, [this]
                      { return y_.getData()[WO2]; });
        monitor_->set(Variable::wo3, [this]
                      { return y_.getData()[WO3]; });
        monitor_->set(Variable::wo4, [this]
                      { return y_.getData()[WO4]; });
        monitor_->set(Variable::wo5, [this]
                      { return y_.getData()[WO5]; });
        monitor_->set(Variable::wo6, [this]
                      { return y_.getData()[WO6]; });
        monitor_->set(Variable::wo7, [this]
                      { return y_.getData()[WO7]; });
        monitor_->set(Variable::wo8, [this]
                      { return y_.getData()[WO8]; });
        monitor_->set(Variable::wo9, [this]
                      { return y_.getData()[WO9]; });
        monitor_->set(Variable::wo10, [this]
                      { return y_.getData()[WO10]; });
        monitor_->set(Variable::po1, [this]
                      { return y_.getData()[PO1]; });
        monitor_->set(Variable::po2, [this]
                      { return y_.getData()[PO2]; });
        monitor_->set(Variable::po3, [this]
                      { return y_.getData()[PO3]; });
        monitor_->set(Variable::po4, [this]
                      { return y_.getData()[PO4]; });
        monitor_->set(Variable::po5, [this]
                      { return y_.getData()[PO5]; });
        monitor_->set(Variable::po6, [this]
                      { return y_.getData()[PO6]; });
        monitor_->set(Variable::po7, [this]
                      { return y_.getData()[PO7]; });
        monitor_->set(Variable::po8, [this]
                      { return y_.getData()[PO8]; });
        monitor_->set(Variable::po9, [this]
                      { return y_.getData()[PO9]; });
        monitor_->set(Variable::po10, [this]
                      { return y_.getData()[PO10]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Repcb<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<REPCB_MANIFEST>({&Tfltr_, &Tfv_, &Tp_, &Tlag_, &Tw1_, &Tw2_, &Tw3_, &Tw4_, &Tw5_, &Tw6_, &Tw7_, &Tw8_, &Tw9_, &Tw10_});

        this->setComponentBase(MVABase_ * static_cast<RealT>(1.0e6));

        if (RefFlag_ == 1)
        {
          v_on_ = ONE<RealT>;
        }
        if (RefFlag_ == 0)
        {
          q_on_ = ONE<RealT>;
        }
        if (RefFlag_ == 2)
        {
          pf_on_ = ONE<RealT>;
        }
        if (VcompFlag_)
        {
          comp_on_ = ONE<RealT>;
        }
        if (Freqflag_)
        {
          freq_on_ = ONE<RealT>;
        }
        if (Kp_ > ZERO<RealT>)
        {
          rateq_ = Ki_ / Kp_;
        }
        else
        {
          intq_ = Ki_;
        }
        if (Kpg_ > ZERO<RealT>)
        {
          ratep_ = Kig_ / Kpg_;
        }
        else
        {
          intp_ = Kig_;
        }
      }

    } // namespace Controller
  } // namespace PhasorDynamics
} // namespace GridKit
