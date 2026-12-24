/**
 * @file VwsccImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the VWSCC converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/Vwscc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/VWSCC/VwsccData.hpp>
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
       * @brief Construct a VWSCC converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Vwscc<scalar_type, index_type>::Vwscc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<VwsccInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Vwscc<scalar_type, index_type>::~Vwscc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(VwsccInternalVariables::IR);
        const auto II  = static_cast<size_t>(VwsccInternalVariables::II);
        const auto QBR = static_cast<size_t>(VwsccInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<VwsccExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<VwsccSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<VwsccSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<VwsccSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the VWSCC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Vwscc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Vwscc");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ksvs_ > ZERO<RealT>, "Ksvs must be positive");
        checks.check(Bpmin_ < Bpmax_, "Bpmin must be less than Bpmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(Dv_ > ZERO<RealT> || (Bpmin_ < ZERO<RealT> && Bpmax_ > ZERO<RealT>), "Dv = 0 needs a negative Bpmin and a positive Bpmax");
        checks.check(Vemax_ > ZERO<RealT>, "Vemax must be positive");
        checks.check(a_ == ONE<RealT> && b_ == ONE<RealT>, "a and b must be 1");
        checks.check(Tdelay_ == ZERO<RealT>, "Tdelay must be zero; the controller delay is not modeled");

        auto check_attached_signal = [&]<VwsccSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<VwsccSignalInputs::vref>("vref");
        check_attached_signal.template operator()<VwsccSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::initialize()
      {
        const auto X1   = static_cast<size_t>(VwsccInternalVariables::X1);
        const auto X2   = static_cast<size_t>(VwsccInternalVariables::X2);
        const auto X3   = static_cast<size_t>(VwsccInternalVariables::X3);
        const auto BSVS = static_cast<size_t>(VwsccInternalVariables::BSVS);
        const auto BR   = static_cast<size_t>(VwsccInternalVariables::BR);
        const auto IR   = static_cast<size_t>(VwsccInternalVariables::IR);
        const auto II   = static_cast<size_t>(VwsccInternalVariables::II);
        const auto QBR  = static_cast<size_t>(VwsccInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Vwscc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT qbr{qbranch_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};

        const ScalarT bsvs = this->toComponentBase(qbr) / (ec * ec);
        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT verr = vref - vin;
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), -Ksvs_ * Vemax_, Ksvs_ * Vemax_);

        y[X1]   = vin;
        y[X2]   = ve;
        y[X3]   = ve;
        y[BSVS] = bsvs;
        y[BR]   = ve;
        y[IR]   = ir_;
        y[II]   = ii_;
        y[QBR]  = qbranch_;

        ports_.in.template get<VwsccSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<VwsccSignalInputs::vs>().writeValue(ScalarT{vs_});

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
      int Vwscc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1   = static_cast<size_t>(VwsccInternalVariables::X1);
        const auto X2   = static_cast<size_t>(VwsccInternalVariables::X2);
        const auto X3   = static_cast<size_t>(VwsccInternalVariables::X3);
        const auto BSVS = static_cast<size_t>(VwsccInternalVariables::BSVS);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]   = true;
        tag_[X2]   = true;
        tag_[X3]   = true;
        tag_[BSVS] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(VwsccExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(VwsccExternalVariables::VS);

        ws_indices_[VREF] = ports_.in.template get<VwsccSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<VwsccSignalInputs::vs>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Vwscc<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(VwsccExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(VwsccExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<VwsccSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<VwsccSignalInputs::vs>().readSignal();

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
      const Model::VariableMonitorBase* Vwscc<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Vwscc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1   = static_cast<size_t>(VwsccInternalVariables::X1);
        const auto X2   = static_cast<size_t>(VwsccInternalVariables::X2);
        const auto X3   = static_cast<size_t>(VwsccInternalVariables::X3);
        const auto BSVS = static_cast<size_t>(VwsccInternalVariables::BSVS);
        const auto BR   = static_cast<size_t>(VwsccInternalVariables::BR);
        const auto IR   = static_cast<size_t>(VwsccInternalVariables::IR);
        const auto II   = static_cast<size_t>(VwsccInternalVariables::II);
        const auto QBR  = static_cast<size_t>(VwsccInternalVariables::QBR);

        const auto VREF = static_cast<size_t>(VwsccExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(VwsccExternalVariables::VS);

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT bsvs = y[BSVS];
        const ScalarT br   = y[BR];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot   = yp[X1];
        const ScalarT x2_dot   = yp[X2];
        const ScalarT x3_dot   = yp[X3];
        const ScalarT bsvs_dot = yp[BSVS];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT verr = vref - Math::leadlag(vin, x1, Tc_, Ts1_);
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), -Ksvs_ * Vemax_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::leadlag(ve, x2, Ts2_, Ts3_);
        const ScalarT smax = Math::sigmoid(Ksvs_ * (verr - dvhi_));
        const ScalarT smin = Math::sigmoid(Ksvs_ * (dvlo_ - verr));
        const ScalarT bo   = br + smax * (Bpmax_ + Ksd_ * (verr - Dv_) - br) + smin * (Bpmin_ - br);

        f[X1]   = -x1_dot + (vin - x1) / Ts1_;
        f[X2]   = -x2_dot + (ve - x2) / Ts3_;
        f[X3]   = -x3_dot + (v1 - x3) / Ts5_;
        f[BSVS] = -bsvs_dot + Math::antiwindup(bsvs, (bo - bsvs) / Ts6_, Bmin_, Bmax_);
        f[BR]   = -br + Math::leadlag(v1, x3, Ts4_, Ts5_);
        f[IR]   = -this->toComponentBase(ir) + vi * bsvs;
        f[II]   = -this->toComponentBase(ii) - vr * bsvs;
        f[QBR]  = -qbr + vi * ir - vr * ii;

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
      __attribute__((always_inline)) inline int Vwscc<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(VwsccInternalVariables::IR);
        const auto II = static_cast<size_t>(VwsccInternalVariables::II);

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
      void Vwscc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Vwscc");
        const Model::ParameterReader    reader(data, "Vwscc");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Ts1_    = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Vemax_  = reader.readReal(Params::Vemax).value_or(Vemax_);
        Ts2_    = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Ts3_    = reader.readNonNegative(Params::Ts3).value_or(Ts3_);
        a_      = reader.readReal(Params::a).value_or(a_);
        b_      = reader.readReal(Params::b).value_or(b_);
        Ts4_    = reader.readNonNegative(Params::Ts4).value_or(Ts4_);
        Ts5_    = reader.readNonNegative(Params::Ts5).value_or(Ts5_);
        Ksvs_   = reader.readReal(Params::Ksvs).value_or(Ksvs_);
        Ksd_    = reader.readReal(Params::Ksd).value_or(Ksd_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bpmax_  = reader.readReal(Params::Bpmax).value_or(Bpmax_);
        Bpmin_  = reader.readReal(Params::Bpmin).value_or(Bpmin_);
        Bmin_   = reader.readReal(Params::Bmin).value_or(Bmin_);
        Ts6_    = reader.readNonNegative(Params::Ts6).value_or(Ts6_);
        Dv_     = reader.readNonNegative(Params::Dv).value_or(Dv_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tdelay_ = reader.readNonNegative(Params::Tdelay).value_or(Tdelay_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(VwsccInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(VwsccInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(VwsccInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(VwsccInternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(VwsccInternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(VwsccInternalVariables::BSVS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Vwscc: Ts1, Ts3, Ts5, and Ts6 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Vwscc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ts1_ < TIME_CONSTANT_MINIMUM || Ts3_ < TIME_CONSTANT_MINIMUM || Ts5_ < TIME_CONSTANT_MINIMUM || Ts6_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ts1_ = std::max(Ts1_, TIME_CONSTANT_MINIMUM);
        Ts3_ = std::max(Ts3_, TIME_CONSTANT_MINIMUM);
        Ts5_ = std::max(Ts5_, TIME_CONSTANT_MINIMUM);
        Ts6_ = std::max(Ts6_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dvhi_ = Dv_;
        dvlo_ = -Dv_;
        if (Dv_ == ZERO<RealT>)
        {
          dvhi_ = Bpmax_ / Ksvs_;
          dvlo_ = Bpmin_ / Ksvs_;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vwscc<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vwscc<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vwscc<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Vwscc<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
