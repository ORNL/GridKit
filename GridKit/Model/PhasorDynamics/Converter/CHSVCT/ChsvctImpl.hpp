/**
 * @file ChsvctImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the CHSVCT converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/Chsvct.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/CHSVCT/ChsvctData.hpp>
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
       * @brief Construct a CHSVCT converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Chsvct<scalar_type, index_type>::Chsvct(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<ChsvctInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Chsvct<scalar_type, index_type>::~Chsvct()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(ChsvctInternalVariables::IR);
        const auto II  = static_cast<size_t>(ChsvctInternalVariables::II);
        const auto QBR = static_cast<size_t>(ChsvctInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<ChsvctExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<ChsvctSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<ChsvctSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<ChsvctSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the CHSVCT configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Chsvct<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Chsvct");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(V2_ == V1_ && Td2_ == ZERO<RealT>, "V2 must equal V1 and Td2 must be zero; the voltage clamp release logic is not modeled");
        checks.check(K_ > ZERO<RealT>, "K must be positive");
        checks.check(Bfmin_ < Bfmax_, "Bfmin must be less than Bfmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(Vsmin_ < Vsmax_, "Vsmin must be less than Vsmax");

        auto check_attached_signal = [&]<ChsvctSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<ChsvctSignalInputs::vref>("vref");
        check_attached_signal.template operator()<ChsvctSignalInputs::ismf>("ismf");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::initialize()
      {
        const auto X1   = static_cast<size_t>(ChsvctInternalVariables::X1);
        const auto X2   = static_cast<size_t>(ChsvctInternalVariables::X2);
        const auto X3   = static_cast<size_t>(ChsvctInternalVariables::X3);
        const auto X4   = static_cast<size_t>(ChsvctInternalVariables::X4);
        const auto X5   = static_cast<size_t>(ChsvctInternalVariables::X5);
        const auto X6   = static_cast<size_t>(ChsvctInternalVariables::X6);
        const auto X7   = static_cast<size_t>(ChsvctInternalVariables::X7);
        const auto X8   = static_cast<size_t>(ChsvctInternalVariables::X8);
        const auto X9   = static_cast<size_t>(ChsvctInternalVariables::X9);
        const auto X10  = static_cast<size_t>(ChsvctInternalVariables::X10);
        const auto BSVC = static_cast<size_t>(ChsvctInternalVariables::BSVC);
        const auto VF   = static_cast<size_t>(ChsvctInternalVariables::VF);
        const auto IR   = static_cast<size_t>(ChsvctInternalVariables::IR);
        const auto II   = static_cast<size_t>(ChsvctInternalVariables::II);
        const auto QBR  = static_cast<size_t>(ChsvctInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Chsvct: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT qbr{qbranch_};
        const ScalarT ismf{ismf_};

        const ScalarT bsvc = this->toComponentBase(qbr) / (ec * ec);
        const ScalarT vin  = ec - Xc_ * ec * this->toSystemBase(bsvc);

        y[X1]   = vin;
        y[X2]   = vin;
        y[X3]   = bsvc;
        y[X4]   = bsvc;
        y[X5]   = ZERO<RealT>;
        y[X6]   = ismf;
        y[X7]   = ZERO<RealT>;
        y[X8]   = ZERO<RealT>;
        y[X9]   = ZERO<RealT>;
        y[X10]  = ZERO<RealT>;
        y[BSVC] = bsvc;
        y[VF]   = vin;
        y[IR]   = ir_;
        y[II]   = ii_;
        y[QBR]  = qbranch_;

        ports_.in.template get<ChsvctSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<ChsvctSignalInputs::ismf>().writeValue(ScalarT{ismf_});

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
      int Chsvct<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1  = static_cast<size_t>(ChsvctInternalVariables::X1);
        const auto X2  = static_cast<size_t>(ChsvctInternalVariables::X2);
        const auto X3  = static_cast<size_t>(ChsvctInternalVariables::X3);
        const auto X4  = static_cast<size_t>(ChsvctInternalVariables::X4);
        const auto X5  = static_cast<size_t>(ChsvctInternalVariables::X5);
        const auto X6  = static_cast<size_t>(ChsvctInternalVariables::X6);
        const auto X7  = static_cast<size_t>(ChsvctInternalVariables::X7);
        const auto X8  = static_cast<size_t>(ChsvctInternalVariables::X8);
        const auto X9  = static_cast<size_t>(ChsvctInternalVariables::X9);
        const auto X10 = static_cast<size_t>(ChsvctInternalVariables::X10);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[X3]  = true;
        tag_[X4]  = true;
        tag_[X5]  = true;
        tag_[X6]  = true;
        tag_[X7]  = true;
        tag_[X8]  = true;
        tag_[X9]  = true;
        tag_[X10] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(ChsvctExternalVariables::VREF);
        const auto ISMF = static_cast<size_t>(ChsvctExternalVariables::ISMF);

        ws_indices_[VREF] = ports_.in.template get<ChsvctSignalInputs::vref>().signalVariableIndex();
        ws_indices_[ISMF] = ports_.in.template get<ChsvctSignalInputs::ismf>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Chsvct<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(ChsvctExternalVariables::VREF);
        const auto ISMF = static_cast<size_t>(ChsvctExternalVariables::ISMF);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<ChsvctSignalInputs::vref>().readSignal();
        ws[ISMF] = ports_.in.template get<ChsvctSignalInputs::ismf>().readSignal();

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
      const Model::VariableMonitorBase* Chsvct<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Chsvct<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1   = static_cast<size_t>(ChsvctInternalVariables::X1);
        const auto X2   = static_cast<size_t>(ChsvctInternalVariables::X2);
        const auto X3   = static_cast<size_t>(ChsvctInternalVariables::X3);
        const auto X4   = static_cast<size_t>(ChsvctInternalVariables::X4);
        const auto X5   = static_cast<size_t>(ChsvctInternalVariables::X5);
        const auto X6   = static_cast<size_t>(ChsvctInternalVariables::X6);
        const auto X7   = static_cast<size_t>(ChsvctInternalVariables::X7);
        const auto X8   = static_cast<size_t>(ChsvctInternalVariables::X8);
        const auto X9   = static_cast<size_t>(ChsvctInternalVariables::X9);
        const auto X10  = static_cast<size_t>(ChsvctInternalVariables::X10);
        const auto BSVC = static_cast<size_t>(ChsvctInternalVariables::BSVC);
        const auto VF   = static_cast<size_t>(ChsvctInternalVariables::VF);
        const auto IR   = static_cast<size_t>(ChsvctInternalVariables::IR);
        const auto II   = static_cast<size_t>(ChsvctInternalVariables::II);
        const auto QBR  = static_cast<size_t>(ChsvctInternalVariables::QBR);

        const auto VREF = static_cast<size_t>(ChsvctExternalVariables::VREF);
        const auto ISMF = static_cast<size_t>(ChsvctExternalVariables::ISMF);

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT x4   = y[X4];
        const ScalarT x5   = y[X5];
        const ScalarT x6   = y[X6];
        const ScalarT x7   = y[X7];
        const ScalarT x8   = y[X8];
        const ScalarT x9   = y[X9];
        const ScalarT x10  = y[X10];
        const ScalarT bsvc = y[BSVC];
        const ScalarT vf   = y[VF];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT x3_dot  = yp[X3];
        const ScalarT x4_dot  = yp[X4];
        const ScalarT x5_dot  = yp[X5];
        const ScalarT x6_dot  = yp[X6];
        const ScalarT x7_dot  = yp[X7];
        const ScalarT x8_dot  = yp[X8];
        const ScalarT x9_dot  = yp[X9];
        const ScalarT x10_dot = yp[X10];

        const ScalarT vref = ws[VREF];
        const ScalarT ismf = ws[ISMF];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vin      = ec - Xc_ * ec * this->toSystemBase(bsvc);
        const ScalarT y1       = Math::leadlag(vin, x1, T1_, T2_);
        const ScalarT y6       = Km_ / Tw_ * (ismf - x6);
        const ScalarT y9       = Math::leadlag(y6 - x8, x9, Tm1_, Tm2_);
        const ScalarT vsmf     = Math::clamp(Math::leadlag(y9, x10, Tm3_, Tm4_), Vsmin_, Vsmax_);
        const ScalarT kvc      = ONE<RealT> - clamp_on_ * Math::below(ec, V1_);
        const ScalarT rate_max = (kvc * Bfmax_ - x3) / TIME_CONSTANT_MINIMUM;
        const ScalarT rate_min = (kvc * Bfmin_ - x3) / TIME_CONSTANT_MINIMUM;

        f[X1]   = -x1_dot + (vin - x1) / T2_;
        f[X2]   = -x2_dot + (y1 - x2) / T4_;
        f[X3]   = -x3_dot + Math::min(Math::max(K_ * (vref - vf + mod_on_ * vsmf), rate_min), rate_max);
        f[X4]   = -x4_dot + x5 / Td1_;
        f[X5]   = -x5_dot + (pade0_ * (x3 - x4) - pade1_ * x5) / Td1_;
        f[X6]   = -x6_dot + (ismf - x6) / Tw_;
        f[X7]   = -x7_dot + x8 / Td3_;
        f[X8]   = -x8_dot + (pade0_ * (y6 - x7) - pade1_ * x8) / Td3_;
        f[X9]   = -x9_dot + (y6 - x8 - x9) / Tm2_;
        f[X10]  = -x10_dot + (y9 - x10) / Tm4_;
        f[BSVC] = -bsvc + Math::clamp(x3 - x5, Bmin_, Bmax_);
        f[VF]   = -vf + Math::leadlag(y1, x2, T3_, T4_);
        f[IR]   = -this->toComponentBase(ir) + vi * bsvc;
        f[II]   = -this->toComponentBase(ii) - vr * bsvc;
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
      __attribute__((always_inline)) inline int Chsvct<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(ChsvctInternalVariables::IR);
        const auto II = static_cast<size_t>(ChsvctInternalVariables::II);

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
      void Chsvct<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Chsvct");
        const Model::ParameterReader    reader(data, "Chsvct");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        ismf_    = initial_values.readReal(InitialValue::ismf).value_or(ismf_);

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Switch_ = reader.readBool(Params::Switch).value_or(Switch_);
        Xc_     = reader.readReal(Params::Xc).value_or(Xc_);
        V1_     = reader.readNonNegative(Params::V1).value_or(V1_);
        V2_     = reader.readNonNegative(Params::V2).value_or(V2_);
        Td2_    = reader.readNonNegative(Params::Td2).value_or(Td2_);
        T1_     = reader.readNonNegative(Params::T1).value_or(T1_);
        T2_     = reader.readNonNegative(Params::T2).value_or(T2_);
        T3_     = reader.readNonNegative(Params::T3).value_or(T3_);
        T4_     = reader.readNonNegative(Params::T4).value_or(T4_);
        K_      = reader.readReal(Params::K).value_or(K_);
        Bfmax_  = reader.readReal(Params::Bfmax).value_or(Bfmax_);
        Bfmin_  = reader.readReal(Params::Bfmin).value_or(Bfmin_);
        Td1_    = reader.readNonNegative(Params::Td1).value_or(Td1_);
        Bmax_   = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bmin_   = reader.readReal(Params::Bmin).value_or(Bmin_);
        Km_     = reader.readReal(Params::Km).value_or(Km_);
        Tw_     = reader.readNonNegative(Params::Tw).value_or(Tw_);
        Td3_    = reader.readNonNegative(Params::Td3).value_or(Td3_);
        Tm1_    = reader.readNonNegative(Params::Tm1).value_or(Tm1_);
        Tm2_    = reader.readNonNegative(Params::Tm2).value_or(Tm2_);
        Tm3_    = reader.readNonNegative(Params::Tm3).value_or(Tm3_);
        Tm4_    = reader.readNonNegative(Params::Tm4).value_or(Tm4_);
        Vsmax_  = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_  = reader.readReal(Params::Vsmin).value_or(Vsmin_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(ChsvctInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(ChsvctInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(ChsvctInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(ChsvctInternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(ChsvctInternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(ChsvctInternalVariables::BSVC)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Chsvct: T2, T4, Td1, Tw, Td3, Tm2, and Tm4 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Chsvct<scalar_type, index_type>::setDerivedParameters()
      {
        if (T2_ < TIME_CONSTANT_MINIMUM || T4_ < TIME_CONSTANT_MINIMUM || Td1_ < TIME_CONSTANT_MINIMUM || Tw_ < TIME_CONSTANT_MINIMUM || Td3_ < TIME_CONSTANT_MINIMUM || Tm2_ < TIME_CONSTANT_MINIMUM || Tm4_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        T2_  = std::max(T2_, TIME_CONSTANT_MINIMUM);
        T4_  = std::max(T4_, TIME_CONSTANT_MINIMUM);
        Td1_ = std::max(Td1_, TIME_CONSTANT_MINIMUM);
        Tw_  = std::max(Tw_, TIME_CONSTANT_MINIMUM);
        Td3_ = std::max(Td3_, TIME_CONSTANT_MINIMUM);
        Tm2_ = std::max(Tm2_, TIME_CONSTANT_MINIMUM);
        Tm4_ = std::max(Tm4_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        mod_on_   = static_cast<RealT>(Switch_);
        pade0_    = static_cast<RealT>(12.0);
        pade1_    = static_cast<RealT>(6.0);
        clamp_on_ = static_cast<RealT>(V1_ > ZERO<RealT>);
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Chsvct<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Chsvct<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Chsvct<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Chsvct<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
