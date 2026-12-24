/**
 * @file CrcmgvImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CRCMGV governor model.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/Crcmgv.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/CrcmgvData.hpp>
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
       * @brief Construct a CRCMGV governor from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Crcmgv<scalar_type, index_type>::Crcmgv(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        size_   = static_cast<IdxT>(Utilities::enum_size<CrcmgvInternalVariables>());
        w_size_ = static_cast<IdxT>(Utilities::enum_size<CrcmgvExternalVariables>());
        h_size_ = static_cast<IdxT>(Utilities::enum_size<CrcmgvCouplingTerms>());

        initializeParameters(data);
        initializeMonitor();
      }

      template <typename scalar_type, typename index_type>
      Crcmgv<scalar_type, index_type>::~Crcmgv() = default;

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::allocate()
      {
        this->allocateVectors();
        auto* y       = y_.getData();
        auto* indices = y_indices_.getData();

        if (auto port = ports_.out.template get<CrcmgvSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &indices[PMECH]);
        }
        if (auto port = ports_.out.template get<CrcmgvSignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &indices[PMECHLP]);
        }
        return 0;
      }

      /**
       * @brief Validate the CRCMGV configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Crcmgv<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Crcmgv");

        bus_ports_.verify(checks, this->parent_);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(RHP_ > ZERO<RealT> && RLP_ > ZERO<RealT>, "RHP and RLP must be positive");
        checks.check(PmaxHP_ > ZERO<RealT> && PmaxLP_ > ZERO<RealT>, "PmaxHP and PmaxLP must be positive");
        checks.check((DHHP_ == ZERO<RealT> && DHLP_ == ZERO<RealT>) || ports_.in.template get<CrcmgvSignalInputs::speedlp>().connected(), "speedlp signal is required when DHHP or DHLP is nonzero");
        checks.check(ports_.out.template get<CrcmgvSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.out.template get<CrcmgvSignalOutputs::pmechlp>().connected(), "pmechlp output signal must be assigned");

        this->verifySignalInputs(ports_, checks);

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::initialize()
      {
        if (!this->verifyAndLog())
        {
          Log::error() << "Crcmgv: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto*       y   = y_.getData();
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();

        const ScalarT omega{speed_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT preflp{this->toComponentBase(preflp_)};

        const ScalarT xw   = omega / RHP_;
        const ScalarT p3   = Math::clamp(pref - xw, ZERO<RealT>, PmaxHP_);
        const ScalarT xwlp = omega / RLP_;
        const ScalarT p3lp = Math::clamp(scale_ * preflp - xwlp, ZERO<RealT>, PmaxLP_);

        y[XW]      = xw;
        y[P3]      = p3;
        y[P4]      = p3;
        y[XT]      = p3;
        y[XWLP]    = xwlp;
        y[P3LP]    = p3lp;
        y[P4LP]    = p3lp;
        y[XTLP]    = p3lp;
        y[PMECH]   = pmech_;
        y[PMECHLP] = pmechlp_;

        w[OMEGA]   = ScalarT{speed_};
        w[OMEGALP] = ScalarT{speedlp_};
        w[PREF]    = ScalarT{pref_};
        w[PREFLP]  = ScalarT{preflp_};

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
      int Crcmgv<scalar_type, index_type>::tagDifferentiable()
      {
        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XW]   = true;
        tag_[P3]   = true;
        tag_[P4]   = true;
        tag_[XT]   = true;
        tag_[XWLP] = true;
        tag_[P3LP] = true;
        tag_[P4LP] = true;
        tag_[XTLP] = true;
        return 0;
      }

      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::setIndices()
      {
        this->setInputIndices(ports_);
        auto*       w_indices = w_indices_.getData();
        const auto& bus       = bus_ports_.template get<ModelDataT::Buses::bus>();
        bus.setVoltageIndices(&w_indices[VR]);
        return w_indices_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::gather()
      {
        this->gatherInputs(ports_);
        auto*       w   = w_.getData();
        const auto& bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        w[VR]           = bus->Vr();
        w[VI]           = bus->Vi();
        w_.setDataUpdated();
      }

      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::evaluateResidual()
      {
        return this->evaluateResiduals(*this);
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Crcmgv<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Crcmgv<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* w,
          ScalarT*       f)
      {
        const ScalarT xw      = y[XW];
        const ScalarT p3      = y[P3];
        const ScalarT p4      = y[P4];
        const ScalarT xt      = y[XT];
        const ScalarT xwlp    = y[XWLP];
        const ScalarT p3lp    = y[P3LP];
        const ScalarT p4lp    = y[P4LP];
        const ScalarT xtlp    = y[XTLP];
        const ScalarT pmech   = y[PMECH];
        const ScalarT pmechlp = y[PMECHLP];

        const ScalarT xw_dot   = yp[XW];
        const ScalarT p3_dot   = yp[P3];
        const ScalarT p4_dot   = yp[P4];
        const ScalarT xt_dot   = yp[XT];
        const ScalarT xwlp_dot = yp[XWLP];
        const ScalarT p3lp_dot = yp[P3LP];
        const ScalarT p4lp_dot = yp[P4LP];
        const ScalarT xtlp_dot = yp[XTLP];

        const ScalarT omega   = w[OMEGA];
        const ScalarT omegalp = w[OMEGALP];
        const ScalarT pref    = this->toComponentBase(w[PREF]);
        const ScalarT preflp  = this->toComponentBase(w[PREFLP]);

        const ScalarT ec = std::sqrt(w[VR] * w[VR] + w[VI] * w[VI]);

        const ScalarT damping = ec * ec * (omega - omegalp);

        f[XW]      = -xw_dot + (omega / RHP_ - xw) / T1HP_;
        f[P3]      = -p3_dot + (Math::clamp(pref - xw, ZERO<RealT>, PmaxHP_) - p3) / T3HP_;
        f[P4]      = -p4_dot + (p3 - p4) / T4HP_;
        f[XT]      = -xt_dot + (p4 - xt) / T5HP_;
        f[XWLP]    = -xwlp_dot + (omega / RLP_ - xwlp) / T1LP_;
        f[P3LP]    = -p3lp_dot + (Math::clamp(scale_ * preflp - xwlp, ZERO<RealT>, PmaxLP_) - p3lp) / T3LP_;
        f[P4LP]    = -p4lp_dot + (p3lp - p4lp) / T4LP_;
        f[XTLP]    = -xtlp_dot + (p4lp - xtlp) / T5LP_;
        f[PMECH]   = -this->toComponentBase(pmech) + Math::leadlag(p4, xt, FHP_ * T5HP_, T5HP_) - DHHP_ * damping;
        f[PMECHLP] = -this->toComponentBase(pmechlp) + (Math::leadlag(p4lp, xtlp, FLP_ * T5LP_, T5LP_) + DHLP_ * damping) / scale_;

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
      void Crcmgv<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Crcmgv");
        const Model::ParameterReader    reader(data, "Crcmgv");

        pmech_   = initial_values.requireReal(InitialValue::pmech);
        pmechlp_ = initial_values.requireReal(InitialValue::pmechlp);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        speedlp_ = initial_values.readReal(InitialValue::speedlp).value_or(speedlp_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        preflp_  = initial_values.readReal(InitialValue::preflp).value_or(preflp_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        mvalp_  = reader.readNonNegative(Params::mvalp).value_or(mvalp_);
        PmaxHP_ = reader.readReal(Params::PmaxHP).value_or(PmaxHP_);
        RHP_    = reader.readReal(Params::RHP).value_or(RHP_);
        T1HP_   = reader.readNonNegative(Params::T1HP).value_or(T1HP_);
        FHP_    = reader.readNonNegative(Params::FHP).value_or(FHP_);
        T3HP_   = reader.readNonNegative(Params::T3HP).value_or(T3HP_);
        T4HP_   = reader.readNonNegative(Params::T4HP).value_or(T4HP_);
        T5HP_   = reader.readNonNegative(Params::T5HP).value_or(T5HP_);
        DHHP_   = reader.readReal(Params::DHHP).value_or(DHHP_);
        PmaxLP_ = reader.readReal(Params::PmaxLP).value_or(PmaxLP_);
        RLP_    = reader.readReal(Params::RLP).value_or(RLP_);
        T1LP_   = reader.readNonNegative(Params::T1LP).value_or(T1LP_);
        FLP_    = reader.readNonNegative(Params::FLP).value_or(FLP_);
        T3LP_   = reader.readNonNegative(Params::T3LP).value_or(T3LP_);
        T4LP_   = reader.readNonNegative(Params::T4LP).value_or(T4LP_);
        T5LP_   = reader.readNonNegative(Params::T5LP).value_or(T5LP_);
        DHLP_   = reader.readReal(Params::DHLP).value_or(DHLP_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::pmech, [this]
                      { return y_.getData()[PMECH]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[PMECHLP]; });
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::setDerivedParameters()
      {
        floorTimeConstants<CRCMGV_MANIFEST>({&T1HP_, &T3HP_, &T4HP_, &T5HP_, &T1LP_, &T3LP_, &T4LP_, &T5LP_});

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        scale_ = ONE<RealT>;
        if (mvalp_ > ZERO<RealT>)
        {
          scale_ = mva_ / mvalp_;
        }
      }

    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
