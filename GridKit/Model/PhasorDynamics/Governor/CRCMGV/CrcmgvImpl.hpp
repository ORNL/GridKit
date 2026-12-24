/**
 * @file CrcmgvImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CRCMGV governor model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/Crcmgv.hpp>
#include <GridKit/Model/PhasorDynamics/Governor/CRCMGV/CrcmgvData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<CrcmgvInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Crcmgv<scalar_type, index_type>::~Crcmgv()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::allocate()
      {
        const auto PMECH   = static_cast<size_t>(CrcmgvInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(CrcmgvInternalVariables::PMECHLP);

        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_);

        tag_.assign(size, false);
        variable_indices_.resize(size);
        residual_indices_.resize(size);

        wb_.resize(2);
        wb_.setToZero();

        const auto signal_size = Utilities::enum_size<CrcmgvExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<CrcmgvSignalOutputs::pmech>())
        {
          port.link(&y[PMECH], &(this->getVariableIndex(static_cast<IdxT>(PMECH))));
        }
        if (auto port = ports_.out.template get<CrcmgvSignalOutputs::pmechlp>())
        {
          port.link(&y[PMECHLP], &(this->getVariableIndex(static_cast<IdxT>(PMECHLP))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CRCMGV configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Crcmgv<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Crcmgv");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(RHP_ > ZERO<RealT> && RLP_ > ZERO<RealT>, "RHP and RLP must be positive");
        checks.check(PmaxHP_ > ZERO<RealT> && PmaxLP_ > ZERO<RealT>, "PmaxHP and PmaxLP must be positive");
        checks.check((DHHP_ == ZERO<RealT> && DHLP_ == ZERO<RealT>) || ports_.in.template get<CrcmgvSignalInputs::speedlp>().connected(), "speedlp signal is required when DHHP or DHLP is nonzero");
        checks.check(ports_.out.template get<CrcmgvSignalOutputs::pmech>().connected(), "pmech output signal must be assigned");
        checks.check(ports_.out.template get<CrcmgvSignalOutputs::pmechlp>().connected(), "pmechlp output signal must be assigned");

        auto check_attached_signal = [&]<CrcmgvSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<CrcmgvSignalInputs::speed>("speed");
        check_attached_signal.template operator()<CrcmgvSignalInputs::speedlp>("speedlp");
        check_attached_signal.template operator()<CrcmgvSignalInputs::pref>("pref");
        check_attached_signal.template operator()<CrcmgvSignalInputs::preflp>("preflp");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::initialize()
      {
        const auto XW      = static_cast<size_t>(CrcmgvInternalVariables::XW);
        const auto P3      = static_cast<size_t>(CrcmgvInternalVariables::P3);
        const auto P4      = static_cast<size_t>(CrcmgvInternalVariables::P4);
        const auto XT      = static_cast<size_t>(CrcmgvInternalVariables::XT);
        const auto XWLP    = static_cast<size_t>(CrcmgvInternalVariables::XWLP);
        const auto P3LP    = static_cast<size_t>(CrcmgvInternalVariables::P3LP);
        const auto P4LP    = static_cast<size_t>(CrcmgvInternalVariables::P4LP);
        const auto XTLP    = static_cast<size_t>(CrcmgvInternalVariables::XTLP);
        const auto PMECH   = static_cast<size_t>(CrcmgvInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(CrcmgvInternalVariables::PMECHLP);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Crcmgv: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT pmech   = static_cast<RealT>(y[PMECH]);
        const RealT pmechlp = static_cast<RealT>(y[PMECHLP]);
        const RealT ec      = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speed>())
        {
          omega_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speedlp>())
        {
          omegalp_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT omega   = static_cast<RealT>(omega_set_);
        const RealT omegalp = static_cast<RealT>(omegalp_set_);

        ret = std::isfinite(pmech) && std::isfinite(pmechlp) && std::isfinite(ec) && std::isfinite(omega) && std::isfinite(omegalp);
        if (!ret)
        {
          Log::error() << "Crcmgv: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Crcmgv: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT damping = ec * ec * (omega - omegalp);
        const RealT xt      = this->toComponentBase(pmech) + DHHP_ * damping;

        ret = xt > ZERO<RealT> && xt < PmaxHP_;
        if (!ret)
        {
          Log::error() << "Crcmgv: initial high-pressure power is outside the limits\n";
          return 1;
        }

        const RealT p4   = xt;
        const RealT p3   = xt;
        const RealT xw   = omega / RHP_;
        const RealT xtlp = scale_ * this->toComponentBase(pmechlp) - DHLP_ * damping;

        ret = xtlp > ZERO<RealT> && xtlp < PmaxLP_;
        if (!ret)
        {
          Log::error() << "Crcmgv: initial low-pressure power is outside the limits\n";
          return 1;
        }

        const RealT p4lp = xtlp;
        const RealT p3lp = xtlp;
        const RealT xwlp = omega / RLP_;

        y[XW]   = xw;
        y[P3]   = p3;
        y[P4]   = p4;
        y[XT]   = xt;
        y[XWLP] = xwlp;
        y[P3LP] = p3lp;
        y[P4LP] = p4lp;
        y[XTLP] = xtlp;

        pref_set_ = this->toSystemBase(inverseClamp(p3, ZERO<RealT>, PmaxHP_) + xw);
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::pref>())
        {
          port.writeValue(pref_set_);
        }
        preflp_set_ = this->toSystemBase((inverseClamp(p3lp, ZERO<RealT>, PmaxLP_) + xwlp) / scale_);
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::preflp>())
        {
          port.writeValue(preflp_set_);
        }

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
        const auto XW   = static_cast<size_t>(CrcmgvInternalVariables::XW);
        const auto P3   = static_cast<size_t>(CrcmgvInternalVariables::P3);
        const auto P4   = static_cast<size_t>(CrcmgvInternalVariables::P4);
        const auto XT   = static_cast<size_t>(CrcmgvInternalVariables::XT);
        const auto XWLP = static_cast<size_t>(CrcmgvInternalVariables::XWLP);
        const auto P3LP = static_cast<size_t>(CrcmgvInternalVariables::P3LP);
        const auto P4LP = static_cast<size_t>(CrcmgvInternalVariables::P4LP);
        const auto XTLP = static_cast<size_t>(CrcmgvInternalVariables::XTLP);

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

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(CrcmgvExternalVariables::OMEGA);
        const auto OMEGALP = static_cast<size_t>(CrcmgvExternalVariables::OMEGALP);
        const auto PREF    = static_cast<size_t>(CrcmgvExternalVariables::PREF);
        const auto PREFLP  = static_cast<size_t>(CrcmgvExternalVariables::PREFLP);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speed>())
        {
          ws_indices_[OMEGA] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speedlp>())
        {
          ws_indices_[OMEGALP] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::pref>())
        {
          ws_indices_[PREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::preflp>())
        {
          ws_indices_[PREFLP] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Crcmgv<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(CrcmgvExternalVariables::OMEGA);
        const auto OMEGALP = static_cast<size_t>(CrcmgvExternalVariables::OMEGALP);
        const auto PREF    = static_cast<size_t>(CrcmgvExternalVariables::PREF);
        const auto PREFLP  = static_cast<size_t>(CrcmgvExternalVariables::PREFLP);

        auto* ws = ws_.getData();

        ws[OMEGA]   = omega_set_;
        ws[OMEGALP] = omegalp_set_;
        ws[PREF]    = pref_set_;
        ws[PREFLP]  = preflp_set_;

        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speed>())
        {
          ws[OMEGA] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::speedlp>())
        {
          ws[OMEGALP] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::pref>())
        {
          ws[PREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<CrcmgvSignalInputs::preflp>())
        {
          ws[PREFLP] = port.readSignal();
        }

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Crcmgv<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      /**
       * @brief Evaluate the internal residual
       *
       * The body is free of branches so sparse automatic differentiation sees a fixed structure.
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[in] ws Signal values.
       * @param[out] f Internal residuals.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Crcmgv<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XW      = static_cast<size_t>(CrcmgvInternalVariables::XW);
        const auto P3      = static_cast<size_t>(CrcmgvInternalVariables::P3);
        const auto P4      = static_cast<size_t>(CrcmgvInternalVariables::P4);
        const auto XT      = static_cast<size_t>(CrcmgvInternalVariables::XT);
        const auto XWLP    = static_cast<size_t>(CrcmgvInternalVariables::XWLP);
        const auto P3LP    = static_cast<size_t>(CrcmgvInternalVariables::P3LP);
        const auto P4LP    = static_cast<size_t>(CrcmgvInternalVariables::P4LP);
        const auto XTLP    = static_cast<size_t>(CrcmgvInternalVariables::XTLP);
        const auto PMECH   = static_cast<size_t>(CrcmgvInternalVariables::PMECH);
        const auto PMECHLP = static_cast<size_t>(CrcmgvInternalVariables::PMECHLP);

        const auto OMEGA   = static_cast<size_t>(CrcmgvExternalVariables::OMEGA);
        const auto OMEGALP = static_cast<size_t>(CrcmgvExternalVariables::OMEGALP);
        const auto PREF    = static_cast<size_t>(CrcmgvExternalVariables::PREF);
        const auto PREFLP  = static_cast<size_t>(CrcmgvExternalVariables::PREFLP);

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

        const ScalarT omega   = ws[OMEGA];
        const ScalarT omegalp = ws[OMEGALP];
        const ScalarT pref    = this->toComponentBase(ws[PREF]);
        const ScalarT preflp  = this->toComponentBase(ws[PREFLP]);

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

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
       * @brief Invert the smooth clamp strictly inside its limits
       *
       * Used only by initialize().
       *
       * @param[in] value Smooth-clamp output strictly between the limits.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Input whose smooth-clamp output equals @p value.
       */
      template <typename scalar_type, typename index_type>
      typename Crcmgv<scalar_type, index_type>::RealT Crcmgv<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
      {
        const RealT mu = Math::MU<RealT>;
        return value + (std::log(-std::expm1(-mu * (value - lower))) - std::log(-std::expm1(-mu * (upper - value)))) / mu;
      }

      /**
       * @brief Read the parameters out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Crcmgv");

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
                      { return y_.getData()[static_cast<size_t>(CrcmgvInternalVariables::PMECH)]; });
        monitor_->set(Variable::pmechlp, [this]
                      { return y_.getData()[static_cast<size_t>(CrcmgvInternalVariables::PMECHLP)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Crcmgv: T1HP, T3HP, T4HP, T5HP, T1LP, T3LP, T4LP, and T5LP below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Crcmgv<scalar_type, index_type>::setDerivedParameters()
      {
        if (T1HP_ < TIME_CONSTANT_MINIMUM || T3HP_ < TIME_CONSTANT_MINIMUM || T4HP_ < TIME_CONSTANT_MINIMUM || T5HP_ < TIME_CONSTANT_MINIMUM || T1LP_ < TIME_CONSTANT_MINIMUM || T3LP_ < TIME_CONSTANT_MINIMUM || T4LP_ < TIME_CONSTANT_MINIMUM || T5LP_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T1HP_ = std::max(T1HP_, TIME_CONSTANT_MINIMUM);
        T3HP_ = std::max(T3HP_, TIME_CONSTANT_MINIMUM);
        T4HP_ = std::max(T4HP_, TIME_CONSTANT_MINIMUM);
        T5HP_ = std::max(T5HP_, TIME_CONSTANT_MINIMUM);
        T1LP_ = std::max(T1LP_, TIME_CONSTANT_MINIMUM);
        T3LP_ = std::max(T3LP_, TIME_CONSTANT_MINIMUM);
        T4LP_ = std::max(T4LP_, TIME_CONSTANT_MINIMUM);
        T5LP_ = std::max(T5LP_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        scale_ = ONE<RealT>;
        if (mvalp_ > ZERO<RealT>)
        {
          scale_ = mva_ / mvalp_;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Crcmgv<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Crcmgv<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Governor
  } // namespace PhasorDynamics
} // namespace GridKit
