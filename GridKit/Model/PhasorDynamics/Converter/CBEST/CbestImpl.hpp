/**
 * @file CbestImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CBEST converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/Cbest.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CBEST/CbestData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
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
       * @brief Construct a CBEST converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Cbest<scalar_type, index_type>::Cbest(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<CbestInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Cbest<scalar_type, index_type>::~Cbest()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(CbestInternalVariables::IR);
        const auto II  = static_cast<size_t>(CbestInternalVariables::II);
        const auto PBR = static_cast<size_t>(CbestInternalVariables::PBR);
        const auto QBR = static_cast<size_t>(CbestInternalVariables::QBR);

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
        h_.resize(2);
        h_.setToZero();

        const auto signal_size = Utilities::enum_size<CbestExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<CbestSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::pbranch>())
        {
          port.link(&y[PBR], &(this->getVariableIndex(static_cast<IdxT>(PBR))));
        }
        if (auto port = ports_.out.template get<CbestSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CBEST configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Cbest<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Cbest");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Pmax_ > ZERO<RealT>, "Pmax must be positive");
        checks.check(OutEff_ >= ONE<RealT>, "OutEff must be at least 1");
        checks.check(InEff_ >= ZERO<RealT> && InEff_ <= ONE<RealT>, "InEff must be in [0, 1]");
        checks.check(Iacmaxpu_ > ZERO<RealT>, "Iacmaxpu must be positive");
        checks.check(Kavr_ > ZERO<RealT>, "Kavr must be positive");
        checks.check(Vmin_ < ZERO<RealT> && Vmax_ > ZERO<RealT>, "Vmin must be negative and Vmax positive");

        auto check_attached_signal = [&]<CbestSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<CbestSignalInputs::pref>("pref");
        check_attached_signal.template operator()<CbestSignalInputs::paux>("paux");
        check_attached_signal.template operator()<CbestSignalInputs::vref>("vref");
        check_attached_signal.template operator()<CbestSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::initialize()
      {
        const auto X1    = static_cast<size_t>(CbestInternalVariables::X1);
        const auto X2    = static_cast<size_t>(CbestInternalVariables::X2);
        const auto IQ    = static_cast<size_t>(CbestInternalVariables::IQ);
        const auto EOUT  = static_cast<size_t>(CbestInternalVariables::EOUT);
        const auto EIN   = static_cast<size_t>(CbestInternalVariables::EIN);
        const auto PAC   = static_cast<size_t>(CbestInternalVariables::PAC);
        const auto IQMAX = static_cast<size_t>(CbestInternalVariables::IQMAX);
        const auto IR    = static_cast<size_t>(CbestInternalVariables::IR);
        const auto II    = static_cast<size_t>(CbestInternalVariables::II);
        const auto PBR   = static_cast<size_t>(CbestInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(CbestInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Cbest: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT qbr{qbranch_};
        const ScalarT pref{this->toComponentBase(pref_)};
        const ScalarT paux{this->toComponentBase(paux_)};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT plim = Iacmaxpu_ * ec;
        const ScalarT pac  = Math::min(Math::max(Math::clamp(pref + paux, -Pmax_, Pmax_), -plim), plim);
        const ScalarT ip   = pac / ec;
        const ScalarT ipl  = Math::clamp(ip, -Iacmaxpu_, Iacmaxpu_);
        const ScalarT iq   = this->toComponentBase(qbr / ec);
        const ScalarT verr = vref - ec + vs - Droop_ * iq;

        y[X1]    = verr;
        y[X2]    = verr;
        y[IQ]    = iq;
        y[EOUT]  = ZERO<RealT>;
        y[EIN]   = ZERO<RealT>;
        y[PAC]   = pac;
        y[IQMAX] = std::sqrt(Math::max(Iacmaxpu_ * Iacmaxpu_ - ipl * ipl, ZERO<RealT>));
        y[IR]    = ir_;
        y[II]    = ii_;
        y[PBR]   = pbranch_;
        y[QBR]   = qbranch_;

        ports_.in.template get<CbestSignalInputs::pref>().writeValue(ScalarT{pref_});
        ports_.in.template get<CbestSignalInputs::paux>().writeValue(ScalarT{paux_});
        ports_.in.template get<CbestSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<CbestSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Cbest<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1   = static_cast<size_t>(CbestInternalVariables::X1);
        const auto X2   = static_cast<size_t>(CbestInternalVariables::X2);
        const auto IQ   = static_cast<size_t>(CbestInternalVariables::IQ);
        const auto EOUT = static_cast<size_t>(CbestInternalVariables::EOUT);
        const auto EIN  = static_cast<size_t>(CbestInternalVariables::EIN);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[IQ]   = true;
        tag_[EOUT] = true;
        tag_[EIN]  = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::setSignalIndices()
      {
        const auto PREF = static_cast<size_t>(CbestExternalVariables::PREF);
        const auto PAUX = static_cast<size_t>(CbestExternalVariables::PAUX);
        const auto VREF = static_cast<size_t>(CbestExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CbestExternalVariables::VS);

        ws_indices_[PREF] = ports_.in.template get<CbestSignalInputs::pref>().signalVariableIndex();
        ws_indices_[PAUX] = ports_.in.template get<CbestSignalInputs::paux>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<CbestSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<CbestSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Cbest<scalar_type, index_type>::evaluateResidual()
      {
        const auto PREF = static_cast<size_t>(CbestExternalVariables::PREF);
        const auto PAUX = static_cast<size_t>(CbestExternalVariables::PAUX);
        const auto VREF = static_cast<size_t>(CbestExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CbestExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[PREF] = ports_.in.template get<CbestSignalInputs::pref>().readSignal();
        ws[PAUX] = ports_.in.template get<CbestSignalInputs::paux>().readSignal();
        ws[VREF] = ports_.in.template get<CbestSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<CbestSignalInputs::vs>().readSignal();

        auto* wb = wb_.getData();
        wb[0]    = Vr();
        wb[1]    = Vi();

        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();

        evaluateInternalResidual(y, yp, wb, ws, f);
        f_.setDataUpdated();

        auto* h = h_.getData();
        evaluateBusResidual(y, yp, wb, h);
        Ir() += h[0];
        Ii() += h[1];
        if (auto bus = bus_ports_.template get<ModelDataT::Buses::bus>(); bus->size() > 0)
        {
          bus->getResidual().setDataUpdated();
        }

        return 0;
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Cbest<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Cbest<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1    = static_cast<size_t>(CbestInternalVariables::X1);
        const auto X2    = static_cast<size_t>(CbestInternalVariables::X2);
        const auto IQ    = static_cast<size_t>(CbestInternalVariables::IQ);
        const auto EOUT  = static_cast<size_t>(CbestInternalVariables::EOUT);
        const auto EIN   = static_cast<size_t>(CbestInternalVariables::EIN);
        const auto PAC   = static_cast<size_t>(CbestInternalVariables::PAC);
        const auto IQMAX = static_cast<size_t>(CbestInternalVariables::IQMAX);
        const auto IR    = static_cast<size_t>(CbestInternalVariables::IR);
        const auto II    = static_cast<size_t>(CbestInternalVariables::II);
        const auto PBR   = static_cast<size_t>(CbestInternalVariables::PBR);
        const auto QBR   = static_cast<size_t>(CbestInternalVariables::QBR);

        const auto PREF = static_cast<size_t>(CbestExternalVariables::PREF);
        const auto PAUX = static_cast<size_t>(CbestExternalVariables::PAUX);
        const auto VREF = static_cast<size_t>(CbestExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(CbestExternalVariables::VS);

        const ScalarT x1    = y[X1];
        const ScalarT x2    = y[X2];
        const ScalarT iq    = y[IQ];
        const ScalarT pac   = y[PAC];
        const ScalarT iqmax = y[IQMAX];
        const ScalarT ir    = y[IR];
        const ScalarT ii    = y[II];
        const ScalarT pbr   = y[PBR];
        const ScalarT qbr   = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT iq_dot   = yp[IQ];
        const ScalarT eout_dot = yp[EOUT];
        const ScalarT ein_dot  = yp[EIN];

        const ScalarT pref = this->toComponentBase(ws[PREF]);
        const ScalarT paux = this->toComponentBase(ws[PAUX]);
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT plim     = Iacmaxpu_ * ec;
        const ScalarT ip       = pac / ec;
        const ScalarT ipl      = Math::clamp(ip, -Iacmaxpu_, Iacmaxpu_);
        const ScalarT verr     = vref - ec + vs - Droop_ * iq;
        const ScalarT y1       = Math::leadlag(verr, x1, T1_, T3_);
        const ScalarT y2       = Math::clamp(Math::leadlag(y1, x2, T2_, T4_), Vmin_, Vmax_);
        const ScalarT rate_max = (iqmax - iq) / TIME_CONSTANT_MINIMUM;
        const ScalarT rate_min = (-iqmax - iq) / TIME_CONSTANT_MINIMUM;

        f[X1]    = -x1_dot + (verr - x1) / T3_;
        f[X2]    = -x2_dot + (y1 - x2) / T4_;
        f[IQ]    = -iq_dot + Math::min(Math::max(Kavr_ * y2, rate_min), rate_max);
        f[EOUT]  = -eout_dot + OutEff_ * pbr * Math::above(pbr, ZERO<RealT>);
        f[EIN]   = -ein_dot + InEff_ * pbr * Math::below(pbr, ZERO<RealT>);
        f[PAC]   = -pac + Math::min(Math::max(Math::clamp(pref + paux, -Pmax_, Pmax_), -plim), plim);
        f[IQMAX] = -iqmax + std::sqrt(Math::max(Iacmaxpu_ * Iacmaxpu_ - ipl * ipl, ZERO<RealT>));
        f[IR]    = -this->toComponentBase(ec * ir) + vr * ip + vi * iq;
        f[II]    = -this->toComponentBase(ec * ii) + vi * ip - vr * iq;
        f[PBR]   = -pbr + vr * ir + vi * ii;
        f[QBR]   = -qbr + vi * ir - vr * ii;

        return 0;
      }

      /**
       * @brief Evaluate the terminal-current contribution to the bus
       *
       * @param[in] y Internal variables.
       * @param[in] yp Internal derivatives.
       * @param[in] wb Terminal-bus voltage components.
       * @param[out] h Bus-current contributions on system base.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Cbest<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(CbestInternalVariables::IR);
        const auto II = static_cast<size_t>(CbestInternalVariables::II);

        h[0] = y[IR];
        h[1] = y[II];

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Cbest");
        const Model::ParameterReader    reader(data, "Cbest");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        pbranch_ = initial_values.readReal(InitialValue::pbranch).value_or(pbranch_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        pref_    = initial_values.readReal(InitialValue::pref).value_or(pref_);
        paux_    = initial_values.readReal(InitialValue::paux).value_or(paux_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_      = reader.readReal(Params::mva).value_or(mva_);
        Pmax_     = reader.readReal(Params::Pmax).value_or(Pmax_);
        OutEff_   = reader.readReal(Params::OutEff).value_or(OutEff_);
        InEff_    = reader.readReal(Params::InEff).value_or(InEff_);
        Iacmaxpu_ = reader.readReal(Params::Iacmaxpu).value_or(Iacmaxpu_);
        Kavr_     = reader.readReal(Params::Kavr).value_or(Kavr_);
        T1_       = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_       = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_       = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_       = reader.readNonNegative(Params::T4).value_or(T4_);
        Vmax_     = reader.readReal(Params::Vmax).value_or(Vmax_);
        Vmin_     = reader.readReal(Params::Vmin).value_or(Vmin_);
        Droop_    = reader.readNonNegative(Params::Droop).value_or(Droop_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(CbestInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(CbestInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return y_.getData()[static_cast<size_t>(CbestInternalVariables::PBR)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(CbestInternalVariables::QBR)]; });
        monitor_->set(Variable::e, [this]
                      { return y_.getData()[static_cast<size_t>(CbestInternalVariables::EOUT)] + y_.getData()[static_cast<size_t>(CbestInternalVariables::EIN)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Cbest: T3 and T4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Cbest<scalar_type, index_type>::setDerivedParameters()
      {
        if (T3_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T3_ = std::max(T3_, TIME_CONSTANT_MINIMUM);
        T4_ = std::max(T4_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cbest<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cbest<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cbest<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Cbest<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
