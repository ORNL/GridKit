/**
 * @file Tgov5Impl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the TGOV5 governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/TGOV5/Tgov5Data.hpp>
#include <GridKit/Model/PhasorDynamics/TimeConstants.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Governor
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a TGOV5 governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Tgov5<scalar_type, index_type>::Tgov5(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<Tgov5InternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov5ExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<Tgov5CouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Tgov5<scalar_type, index_type>::~Tgov5() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<Tgov5SignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        if (auto port = ports_.out.template get<Tgov5SignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &indices[PMECHLP]);
        }
        return 0;
      }

      /**
       * @brief Validate the TGOV5 configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Tgov5<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Tgov5");

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Uc_ < ZERO<RealT> && ZERO<RealT> < Uo_, "Uc must be negative and Uo positive");
        checks.check(Vmin_ <= Vmax_, "Vmin must not exceed Vmax");
        checks.check(khp_ > ZERO<RealT>, "K1 + K3 + K5 + K7 must be positive");
        checks.check(Rmin_ < ZERO<RealT> && ZERO<RealT> < Rmax_, "Rmin must be negative and Rmax positive");
        checks.check(Lmin_ <= Lmax_, "Lmin must not exceed Lmax");
        checks.check(Cmin_ < Cmax_, "Cmin must be less than Cmax");
        checks.check(Td_ == ZERO<RealT>, "fuel transport delay Td is not supported");
        checks.check(B_ == ZERO<RealT> || ports_.in.template get<Tgov5SignalInputs::freq>().connected(), "freq signal is required when B is nonzero");
        checks.check(Kmw_ == ZERO<RealT> || ports_.in.template get<Tgov5SignalInputs::pelec>().connected(), "pelec signal is required when Kmw is nonzero");
        checks.check(ports_.out.template get<Tgov5SignalOutputs::pmech>().connected(), "pmech output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Tgov5: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();
        auto* w = w_.getData();

        const ScalarT pmech{pmech_};
        const ScalarT omega{speed_};
        const ScalarT freq{freq_};
        const ScalarT pelec{this->toComponentBase(pelec_)};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};

        const ScalarT xll    = K_ * omega;
        const ScalarT demand = pref + paux;

        pset_ = C3_;
        if (Psp_ > ZERO<RealT>)
        {
          pset_ = static_cast<RealT>(Psp_ - K13_ * demand);
        }

        const ScalarT psp     = K13_ * demand + pset_;
        const ScalarT ms      = this->toComponentBase(pmech) / khp_;
        const ScalarT valve   = ms / psp;
        const ScalarT desired = demand - B_ * (freq - ONE<RealT>);

        y[VALVE]   = valve;
        y[XLL]     = xll;
        y[MS]      = ms;
        y[P5]      = ms;
        y[P6]      = ms;
        y[P7]      = ms;
        y[PMEAS]   = pelec;
        y[PO]      = valve + xll;
        y[XF]      = ms;
        y[XW]      = ms;
        y[XC]      = ZERO<RealT>;
        y[XI]      = ms - K10_ * ms - K11_ * desired;
        y[PD]      = (psp + C1_ * ms * ms) / (ONE<RealT> + K9_ * ms * ms);
        y[PMECH]   = pmech_;
        y[PMECHLP] = pmechlp_;

        w[OMEGA] = ScalarT{speed_};
        w[FREQ]  = ScalarT{freq_};
        w[PELEC] = ScalarT{pelec_};
        w[PREF]  = ScalarT{pref_};
        w[PAUX]  = ScalarT{paux_};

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
      int Tgov5<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VALVE] = true;
        tag_[XLL]   = true;
        tag_[MS]    = true;
        tag_[P5]    = true;
        tag_[P6]    = true;
        tag_[P7]    = true;
        tag_[PMEAS] = true;
        tag_[PO]    = true;
        tag_[XF]    = true;
        tag_[XW]    = true;
        tag_[XC]    = true;
        tag_[XI]    = true;
        tag_[PD]    = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Tgov5<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Tgov5<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Tgov5<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT valve   = y[VALVE];
        const ScalarT xll     = y[XLL];
        const ScalarT ms      = y[MS];
        const ScalarT p5      = y[P5];
        const ScalarT p6      = y[P6];
        const ScalarT p7      = y[P7];
        const ScalarT pmeas   = y[PMEAS];
        const ScalarT po      = y[PO];
        const ScalarT xf      = y[XF];
        const ScalarT xw      = y[XW];
        const ScalarT xc      = y[XC];
        const ScalarT xi      = y[XI];
        const ScalarT pd      = y[PD];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT valve_dot = yp[VALVE];
        const ScalarT xll_dot   = yp[XLL];
        const ScalarT ms_dot    = yp[MS];
        const ScalarT p5_dot    = yp[P5];
        const ScalarT p6_dot    = yp[P6];
        const ScalarT p7_dot    = yp[P7];
        const ScalarT pmeas_dot = yp[PMEAS];
        const ScalarT po_dot    = yp[PO];
        const ScalarT xf_dot    = yp[XF];
        const ScalarT xw_dot    = yp[XW];
        const ScalarT xc_dot    = yp[XC];
        const ScalarT xi_dot    = yp[XI];
        const ScalarT pd_dot    = yp[PD];

        const ScalarT omega = w[OMEGA];
        const ScalarT freq  = w[FREQ];
        const ScalarT pelec = this->toComponentBase(w[PELEC]);
        const ScalarT pref  = this->toComponentBase(w[PREF]);
        const ScalarT paux  = this->toComponentBase(w[PAUX]);

        const ScalarT demand  = pref + paux;
        const ScalarT desired = demand - B_ * (freq - ONE<RealT>);
        const ScalarT psp     = K13_ * demand + pset_;
        const ScalarT pt      = pd - ms * ms * (C1_ - K9_ * pd);
        const ScalarT pe      = psp - pt;
        const ScalarT bias    = (C2_ + K12_ * psp * po) * Math::deadband2(pe, -DeltaPe_, DeltaPe_);
        const ScalarT yc      = Math::leadlag(pe, xc, Tr_, Tr1_);
        const ScalarT uc      = Ki_ * Ti_ * yc + xi;

        f[VALVE]   = -valve_dot + Math::antiwindup(valve, Math::clamp((po - Math::leadlag(K_ * omega, xll, T2_, T1_) - valve) / T3_, Uc_, Uo_), Vmin_, Vmax_);
        f[XLL]     = -xll_dot + (K_ * omega - xll) / T1_;
        f[MS]      = -ms_dot + (valve * pt - ms) / T4_;
        f[P5]      = -p5_dot + (ms - p5) / T5_;
        f[P6]      = -p6_dot + (p5 - p6) / T6_;
        f[P7]      = -p7_dot + (p6 - p7) / T7_;
        f[PMEAS]   = -pmeas_dot + (pelec - pmeas) / Tmw_;
        f[PO]      = -po_dot + K14_ * Math::antiwindup(po, Math::clamp(desired - bias - Kmw_ * pmeas - Kl_ * po, elo_, ehi_), Lmin_, Lmax_);
        f[XF]      = -xf_dot + (Math::clamp(uc, Cmin_, Cmax_) + K11_ * desired + K10_ * ms - xf) / Tf_;
        f[XW]      = -xw_dot + (xf - xw) / Tw_;
        f[XC]      = -xc_dot + (pe - xc) / Tr1_;
        f[XI]      = -xi_dot + Ki_ * Math::antiwindup(uc, yc, Cmin_, Cmax_);
        f[PD]      = -pd_dot + (xw - ms) / Cb_;
        f[PMECH]   = -this->toComponentBase(pmech) + K1_ * ms + K3_ * p5 + K5_ * p6 + K7_ * p7;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + K2_ * ms + K4_ * p5 + K6_ * p6 + K8_ * p7;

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
      void Tgov5<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Tgov5");
        const Model::ParameterReader    reader(data, "Tgov5");

        pmech_   = initial_values.requireReal(InitialValue::pmech);
        pmechlp_ = initial_values.requireReal(InitialValue::pmechlp);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        freq_    = initial_values.readReal(InitialValue::freq).value_or(freq_);
        pelec_   = initial_values.readReal(InitialValue::pelec).value_or(pelec_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        K_       = reader.readNonNegative(Params::K).value_or(K_);
        T1_      = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_      = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_      = reader.readNonNegative(Params::T3).value_or(T3_);
        Uo_      = reader.readReal(Params::Uo).value_or(Uo_);
        Uc_      = reader.readReal(Params::Uc).value_or(Uc_);
        Vmax_    = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_    = reader.readReal(Params::Vmin).value_or(Vmin_);
        T4_      = reader.readNonNegative(Params::T4).value_or(T4_);
        K1_      = reader.readReal(Params::K1).value_or(K1_);
        K2_      = reader.readReal(Params::K2).value_or(K2_);
        T5_      = reader.readNonNegative(Params::T5).value_or(T5_);
        K3_      = reader.readReal(Params::K3).value_or(K3_);
        K4_      = reader.readReal(Params::K4).value_or(K4_);
        T6_      = reader.readNonNegative(Params::T6).value_or(T6_);
        K5_      = reader.readReal(Params::K5).value_or(K5_);
        K6_      = reader.readReal(Params::K6).value_or(K6_);
        T7_      = reader.readNonNegative(Params::T7).value_or(T7_);
        K7_      = reader.readReal(Params::K7).value_or(K7_);
        K8_      = reader.readReal(Params::K8).value_or(K8_);
        K9_      = reader.readNonNegative(Params::K9).value_or(K9_);
        K10_     = reader.readReal(Params::K10).value_or(K10_);
        K11_     = reader.readReal(Params::K11).value_or(K11_);
        K12_     = reader.readReal(Params::K12).value_or(K12_);
        K13_     = reader.readNonNegative(Params::K13).value_or(K13_);
        K14_     = reader.readNonNegative(Params::K14).value_or(K14_);
        Rmax_    = reader.readReal(Params::Rmax).value_or(Rmax_);
        Rmin_    = reader.readReal(Params::Rmin).value_or(Rmin_);
        Lmax_    = reader.readReal(Params::Lmax).value_or(Lmax_);
        Lmin_    = reader.readReal(Params::Lmin).value_or(Lmin_);
        C1_      = reader.readNonNegative(Params::C1).value_or(C1_);
        C2_      = reader.readReal(Params::C2).value_or(C2_);
        C3_      = reader.readReal(Params::C3).value_or(C3_);
        B_       = reader.readReal(Params::B).value_or(B_);
        Cb_      = reader.readNonNegative(Params::Cb).value_or(Cb_);
        Ki_      = reader.readNonNegative(Params::Ki).value_or(Ki_);
        Ti_      = reader.readNonNegative(Params::Ti).value_or(Ti_);
        Tr_      = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tr1_     = reader.readNonNegative(Params::Tr1).value_or(Tr1_);
        Cmax_    = reader.readReal(Params::Cmax).value_or(Cmax_);
        Cmin_    = reader.readReal(Params::Cmin).value_or(Cmin_);
        Td_      = reader.readReal(Params::Td).value_or(Td_);
        Tf_      = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Tw_      = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Psp_     = reader.readNonNegative(Params::Psp).value_or(Psp_);
        Tmw_     = reader.readNonNegative(Params::Tmw).value_or(Tmw_);
        Kl_      = reader.readNonNegative(Params::Kl).value_or(Kl_);
        Kmw_     = reader.readNonNegative(Params::Kmw).value_or(Kmw_);
        DeltaPe_ = reader.readNonNegative(Params::DeltaPe).value_or(DeltaPe_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[PMECHLP]; });
        monitor_->set(Variable::valve, [this]
                      { return y_.getData()[VALVE]; });
        monitor_->set(Variable::reference, [this]
                      { return y_.getData()[PO]; });
        monitor_->set(Variable::drum, [this]
                      { return y_.getData()[PD]; });
        monitor_->set(Variable::steamflow, [this]
                      { return y_.getData()[MS]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Tgov5<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<TGOV5_MANIFEST>({&T1_, &T3_, &T4_, &T5_, &T6_, &T7_, &Cb_, &Tr1_, &Tf_, &Tw_, &Tmw_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        khp_ = K1_ + K3_ + K5_ + K7_;
        if (K14_ > ZERO<RealT>)
        {
          elo_ = Rmin_ / K14_;
          ehi_ = Rmax_ / K14_;
        }
        else
        {
          elo_ = Rmin_;
          ehi_ = Rmax_;
        }
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
