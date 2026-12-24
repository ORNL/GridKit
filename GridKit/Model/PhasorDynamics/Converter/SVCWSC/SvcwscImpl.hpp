/**
 * @file SvcwscImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the SVCWSC converter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/Svcwsc.hpp>
#include <GridKit/Model/PhasorDynamics/Converter/SVCWSC/SvcwscData.hpp>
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
       * @brief Construct a SVCWSC converter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Svcwsc<scalar_type, index_type>::Svcwsc(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<SvcwscInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Svcwsc<scalar_type, index_type>::~Svcwsc()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::allocate()
      {
        const auto IR  = static_cast<size_t>(SvcwscInternalVariables::IR);
        const auto II  = static_cast<size_t>(SvcwscInternalVariables::II);
        const auto QBR = static_cast<size_t>(SvcwscInternalVariables::QBR);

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

        const auto signal_size = Utilities::enum_size<SvcwscExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<SvcwscSignalOutputs::ir>())
        {
          port.link(&y[IR], &(this->getVariableIndex(static_cast<IdxT>(IR))));
        }
        if (auto port = ports_.out.template get<SvcwscSignalOutputs::ii>())
        {
          port.link(&y[II], &(this->getVariableIndex(static_cast<IdxT>(II))));
        }
        if (auto port = ports_.out.template get<SvcwscSignalOutputs::qbranch>())
        {
          port.link(&y[QBR], &(this->getVariableIndex(static_cast<IdxT>(QBR))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the SVCWSC configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Svcwsc<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Svcwsc");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ksvs_ > ZERO<RealT>, "Ksvs must be positive");
        checks.check(Vemin_ < Vemax_, "Vemin must be less than Vemax");
        checks.check(V1min_ < V1max_, "V1min must be less than V1max");
        checks.check(V2min_ < V2max_, "V2min must be less than V2max");
        checks.check(Bpmin_ < Bpmax_, "Bpmin must be less than Bpmax");
        checks.check(Bmin_ < Bmax_, "Bmin must be less than Bmax");
        checks.check(b_ == 0 || b_ == 1, "b must be 0 or 1");
        checks.check(b_ != 0 || (Vemin_ < ZERO<RealT> && Vemax_ > ZERO<RealT> && V1min_ < ZERO<RealT> && V1max_ > ZERO<RealT>), "integral control needs negative Vemin and V1min and positive Vemax and V1max");
        checks.check(Bshunt_ == ZERO<RealT>, "Bshunt must be zero; the switched shunt is not modeled");
        checks.check(V2vcl_ == V1vcl_ && Tdvcl_ == ZERO<RealT>, "V2vcl must equal V1vcl and Tdvcl must be zero; the voltage clamp release logic is not modeled");

        auto check_attached_signal = [&]<SvcwscSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<SvcwscSignalInputs::vref>("vref");
        check_attached_signal.template operator()<SvcwscSignalInputs::vs>("vs");
        check_attached_signal.template operator()<SvcwscSignalInputs::vsi1>("vsi1");
        check_attached_signal.template operator()<SvcwscSignalInputs::vsi2>("vsi2");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::initialize()
      {
        const auto X1   = static_cast<size_t>(SvcwscInternalVariables::X1);
        const auto X2   = static_cast<size_t>(SvcwscInternalVariables::X2);
        const auto X3   = static_cast<size_t>(SvcwscInternalVariables::X3);
        const auto X4   = static_cast<size_t>(SvcwscInternalVariables::X4);
        const auto X5   = static_cast<size_t>(SvcwscInternalVariables::X5);
        const auto X6   = static_cast<size_t>(SvcwscInternalVariables::X6);
        const auto X7   = static_cast<size_t>(SvcwscInternalVariables::X7);
        const auto X8   = static_cast<size_t>(SvcwscInternalVariables::X8);
        const auto X9   = static_cast<size_t>(SvcwscInternalVariables::X9);
        const auto VERR = static_cast<size_t>(SvcwscInternalVariables::VERR);
        const auto VSCS = static_cast<size_t>(SvcwscInternalVariables::VSCS);
        const auto BR   = static_cast<size_t>(SvcwscInternalVariables::BR);
        const auto BSVS = static_cast<size_t>(SvcwscInternalVariables::BSVS);
        const auto IR   = static_cast<size_t>(SvcwscInternalVariables::IR);
        const auto II   = static_cast<size_t>(SvcwscInternalVariables::II);
        const auto QBR  = static_cast<size_t>(SvcwscInternalVariables::QBR);

        if (!this->verifyAndLog())
        {
          Log::error() << "Svcwsc: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT qbr{qbranch_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vsi1{vsi1_};
        const ScalarT vsi2{vsi2_};

        const ScalarT bsvs = this->toComponentBase(qbr) / (ec * ec) - Bias_;
        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT x5   = Ks1_ * vsi1;
        const ScalarT x7   = Ks2_ * vsi2;
        const ScalarT vst  = x5 + x7;
        const ScalarT verr = vref - vin;
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vs), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::clamp(ve, Ksvs_ * V1min_, Ksvs_ * V1max_);

        ScalarT x3 = bsvs;
        if (b_ == 1)
        {
          x3 = v1;
        }

        const ScalarT kvc = Math::above(ec, V1vcl_);

        y[X1]   = vin;
        y[X2]   = ve;
        y[X3]   = x3;
        y[X4]   = bsvs;
        y[X5]   = x5;
        y[X6]   = x5;
        y[X7]   = x7;
        y[X8]   = x7;
        y[X9]   = vst;
        y[VERR] = verr;
        y[VSCS] = ZERO<RealT>;
        y[BR]   = Math::clamp(x3, kvc * Ksvs_ * V2min_, kvc * Ksvs_ * V2max_);
        y[BSVS] = bsvs;
        y[IR]   = ir_;
        y[II]   = ii_;
        y[QBR]  = qbranch_;

        ports_.in.template get<SvcwscSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<SvcwscSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<SvcwscSignalInputs::vsi1>().writeValue(ScalarT{vsi1_});
        ports_.in.template get<SvcwscSignalInputs::vsi2>().writeValue(ScalarT{vsi2_});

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
      int Svcwsc<scalar_type, index_type>::tagDifferentiable()
      {
        const auto X1 = static_cast<size_t>(SvcwscInternalVariables::X1);
        const auto X2 = static_cast<size_t>(SvcwscInternalVariables::X2);
        const auto X3 = static_cast<size_t>(SvcwscInternalVariables::X3);
        const auto X4 = static_cast<size_t>(SvcwscInternalVariables::X4);
        const auto X5 = static_cast<size_t>(SvcwscInternalVariables::X5);
        const auto X6 = static_cast<size_t>(SvcwscInternalVariables::X6);
        const auto X7 = static_cast<size_t>(SvcwscInternalVariables::X7);
        const auto X8 = static_cast<size_t>(SvcwscInternalVariables::X8);
        const auto X9 = static_cast<size_t>(SvcwscInternalVariables::X9);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[X1] = true;
        tag_[X2] = true;
        tag_[X3] = true;
        tag_[X4] = true;
        tag_[X5] = true;
        tag_[X6] = true;
        tag_[X7] = true;
        tag_[X8] = true;
        tag_[X9] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::setSignalIndices()
      {
        const auto VREF = static_cast<size_t>(SvcwscExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SvcwscExternalVariables::VS);
        const auto VSI1 = static_cast<size_t>(SvcwscExternalVariables::VSI1);
        const auto VSI2 = static_cast<size_t>(SvcwscExternalVariables::VSI2);

        ws_indices_[VREF] = ports_.in.template get<SvcwscSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<SvcwscSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VSI1] = ports_.in.template get<SvcwscSignalInputs::vsi1>().signalVariableIndex();
        ws_indices_[VSI2] = ports_.in.template get<SvcwscSignalInputs::vsi2>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Svcwsc<scalar_type, index_type>::evaluateResidual()
      {
        const auto VREF = static_cast<size_t>(SvcwscExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SvcwscExternalVariables::VS);
        const auto VSI1 = static_cast<size_t>(SvcwscExternalVariables::VSI1);
        const auto VSI2 = static_cast<size_t>(SvcwscExternalVariables::VSI2);

        auto* ws = ws_.getData();

        ws[VREF] = ports_.in.template get<SvcwscSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<SvcwscSignalInputs::vs>().readSignal();
        ws[VSI1] = ports_.in.template get<SvcwscSignalInputs::vsi1>().readSignal();
        ws[VSI2] = ports_.in.template get<SvcwscSignalInputs::vsi2>().readSignal();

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
      const Model::VariableMonitorBase* Svcwsc<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Svcwsc<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto X1   = static_cast<size_t>(SvcwscInternalVariables::X1);
        const auto X2   = static_cast<size_t>(SvcwscInternalVariables::X2);
        const auto X3   = static_cast<size_t>(SvcwscInternalVariables::X3);
        const auto X4   = static_cast<size_t>(SvcwscInternalVariables::X4);
        const auto X5   = static_cast<size_t>(SvcwscInternalVariables::X5);
        const auto X6   = static_cast<size_t>(SvcwscInternalVariables::X6);
        const auto X7   = static_cast<size_t>(SvcwscInternalVariables::X7);
        const auto X8   = static_cast<size_t>(SvcwscInternalVariables::X8);
        const auto X9   = static_cast<size_t>(SvcwscInternalVariables::X9);
        const auto VERR = static_cast<size_t>(SvcwscInternalVariables::VERR);
        const auto VSCS = static_cast<size_t>(SvcwscInternalVariables::VSCS);
        const auto BR   = static_cast<size_t>(SvcwscInternalVariables::BR);
        const auto BSVS = static_cast<size_t>(SvcwscInternalVariables::BSVS);
        const auto IR   = static_cast<size_t>(SvcwscInternalVariables::IR);
        const auto II   = static_cast<size_t>(SvcwscInternalVariables::II);
        const auto QBR  = static_cast<size_t>(SvcwscInternalVariables::QBR);

        const auto VREF = static_cast<size_t>(SvcwscExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(SvcwscExternalVariables::VS);
        const auto VSI1 = static_cast<size_t>(SvcwscExternalVariables::VSI1);
        const auto VSI2 = static_cast<size_t>(SvcwscExternalVariables::VSI2);

        const ScalarT x1   = y[X1];
        const ScalarT x2   = y[X2];
        const ScalarT x3   = y[X3];
        const ScalarT x4   = y[X4];
        const ScalarT x5   = y[X5];
        const ScalarT x6   = y[X6];
        const ScalarT x7   = y[X7];
        const ScalarT x8   = y[X8];
        const ScalarT x9   = y[X9];
        const ScalarT verr = y[VERR];
        const ScalarT vscs = y[VSCS];
        const ScalarT br   = y[BR];
        const ScalarT bsvs = y[BSVS];
        const ScalarT ir   = y[IR];
        const ScalarT ii   = y[II];
        const ScalarT qbr  = y[QBR];

        const ScalarT x1_dot = yp[X1];
        const ScalarT x2_dot = yp[X2];
        const ScalarT x3_dot = yp[X3];
        const ScalarT x4_dot = yp[X4];
        const ScalarT x5_dot = yp[X5];
        const ScalarT x6_dot = yp[X6];
        const ScalarT x7_dot = yp[X7];
        const ScalarT x8_dot = yp[X8];
        const ScalarT x9_dot = yp[X9];

        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vsi1 = ws[VSI1];
        const ScalarT vsi2 = ws[VSI2];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);
        const ScalarT vr = wb[0];
        const ScalarT vi = wb[1];

        const ScalarT vin  = ec - Xc_ * ec * bsvs;
        const ScalarT vst  = Math::leadlag(x5, x6, Ts8_, Ts9_) + Math::leadlag(x7, x8, Ts11_, Ts12_);
        const ScalarT ve   = Math::clamp(Ksvs_ * (verr + vscs + vs), Ksvs_ * Vemin_, Ksvs_ * Vemax_);
        const ScalarT v1   = Math::clamp(Math::leadlag(ve, x2, Ts2_, Ts3_), Ksvs_ * V1min_, Ksvs_ * V1max_);
        const ScalarT kvc  = Math::above(ec, V1vcl_);
        const ScalarT f3   = (v1 - prop_ * x3) / Ts5_;
        const ScalarT smax = Math::sigmoid(Ksvs_ * (verr - dvhi_));
        const ScalarT smin = Math::sigmoid(Ksvs_ * (dvlo_ - verr));
        const ScalarT bo   = br + smax * (Bpmax_ + Ksd_ * (verr - dvhi_) - br) + smin * (Bpmin_ - br);

        f[X1]   = -x1_dot + (vin - x1) / Ts1_;
        f[X2]   = -x2_dot + (ve - x2) / Ts3_;
        f[X3]   = -x3_dot + Math::min(Math::max(f3, (kvc * Ksvs_ * V2min_ - x3) / TIME_CONSTANT_MINIMUM), (kvc * Ksvs_ * V2max_ - x3) / TIME_CONSTANT_MINIMUM);
        f[X4]   = -x4_dot + Math::antiwindup(x4, (bo - x4) / Ts6_, Bmin_, Bmax_);
        f[X5]   = -x5_dot + (Ks1_ * vsi1 - x5) / Ts7_;
        f[X6]   = -x6_dot + (x5 - x6) / Ts9_;
        f[X7]   = -x7_dot + (Ks2_ * vsi2 - x7) / Ts10_;
        f[X8]   = -x8_dot + (x7 - x8) / Ts12_;
        f[X9]   = -x9_dot + (vst - x9) / Ts14_;
        f[VERR] = -verr + vref - Math::leadlag(vin, x1, Tc_, Ts1_);
        f[VSCS] = -vscs + Math::clamp(Ksvs_ * Ks3_ * Ts13_ / Ts14_ * (vst - x9), -Ksvs_ * Vscsmax_, Ksvs_ * Vscsmax_) / Ksvs_;
        f[BR]   = -br + Math::clamp(x3 + Ts4_ * f3, kvc * Ksvs_ * V2min_, kvc * Ksvs_ * V2max_);
        f[BSVS] = -bsvs + Math::clamp(x4, Bmin_, Bmax_);
        f[IR]   = -this->toComponentBase(ir) + vi * (bsvs + Bias_);
        f[II]   = -this->toComponentBase(ii) - vr * (bsvs + Bias_);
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
      __attribute__((always_inline)) inline int Svcwsc<scalar_type, index_type>::evaluateBusResidual(
          const ScalarT*                  y,
          [[maybe_unused]] const ScalarT* yp,
          [[maybe_unused]] const ScalarT* wb,
          ScalarT*                        h)
      {
        const auto IR = static_cast<size_t>(SvcwscInternalVariables::IR);
        const auto II = static_cast<size_t>(SvcwscInternalVariables::II);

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
      void Svcwsc<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Svcwsc");
        const Model::ParameterReader    reader(data, "Svcwsc");

        ir_      = initial_values.readReal(InitialValue::ir).value_or(ir_);
        ii_      = initial_values.readReal(InitialValue::ii).value_or(ii_);
        qbranch_ = initial_values.readReal(InitialValue::qbranch).value_or(qbranch_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vsi1_    = initial_values.readReal(InitialValue::vsi1).value_or(vsi1_);
        vsi2_    = initial_values.readReal(InitialValue::vsi2).value_or(vsi2_);

        mva_     = reader.readReal(Params::mva).value_or(mva_);
        Ts1_     = reader.readNonNegative(Params::Ts1).value_or(Ts1_);
        Vemax_   = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_   = reader.readReal(Params::Vemin).value_or(Vemin_);
        Ts2_     = reader.readNonNegative(Params::Ts2).value_or(Ts2_);
        Ts3_     = reader.readNonNegative(Params::Ts3).value_or(Ts3_);
        Ts4_     = reader.readNonNegative(Params::Ts4).value_or(Ts4_);
        Ts5_     = reader.readNonNegative(Params::Ts5).value_or(Ts5_);
        Ksvs_    = reader.readReal(Params::Ksvs).value_or(Ksvs_);
        Ksd_     = reader.readReal(Params::Ksd).value_or(Ksd_);
        Bmax_    = reader.readReal(Params::Bmax).value_or(Bmax_);
        Bpmax_   = reader.readReal(Params::Bpmax).value_or(Bpmax_);
        Bpmin_   = reader.readReal(Params::Bpmin).value_or(Bpmin_);
        Bmin_    = reader.readReal(Params::Bmin).value_or(Bmin_);
        Ts6_     = reader.readNonNegative(Params::Ts6).value_or(Ts6_);
        Dv_      = reader.readNonNegative(Params::Dv).value_or(Dv_);
        V1max_   = reader.readReal(Params::V1max).value_or(V1max_);
        V1min_   = reader.readReal(Params::V1min).value_or(V1min_);
        V2max_   = reader.readReal(Params::V2max).value_or(V2max_);
        V2min_   = reader.readReal(Params::V2min).value_or(V2min_);
        Xc_      = reader.readReal(Params::Xc).value_or(Xc_);
        Tc_      = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Bshunt_  = reader.readReal(Params::Bshunt).value_or(Bshunt_);
        Bias_    = reader.readReal(Params::Bias).value_or(Bias_);
        Ks1_     = reader.readReal(Params::Ks1).value_or(Ks1_);
        Ts7_     = reader.readNonNegative(Params::Ts7).value_or(Ts7_);
        Ts8_     = reader.readNonNegative(Params::Ts8).value_or(Ts8_);
        Ts9_     = reader.readNonNegative(Params::Ts9).value_or(Ts9_);
        Ts13_    = reader.readNonNegative(Params::Ts13).value_or(Ts13_);
        Ts14_    = reader.readNonNegative(Params::Ts14).value_or(Ts14_);
        Ks3_     = reader.readReal(Params::Ks3).value_or(Ks3_);
        Vscsmax_ = reader.readNonNegative(Params::Vscsmax).value_or(Vscsmax_);
        Ks2_     = reader.readReal(Params::Ks2).value_or(Ks2_);
        Ts10_    = reader.readNonNegative(Params::Ts10).value_or(Ts10_);
        Ts11_    = reader.readNonNegative(Params::Ts11).value_or(Ts11_);
        Ts12_    = reader.readNonNegative(Params::Ts12).value_or(Ts12_);
        b_       = reader.readInteger(Params::b).value_or(b_);
        V1vcl_   = reader.readNonNegative(Params::V1vcl).value_or(V1vcl_);
        V2vcl_   = reader.readNonNegative(Params::V2vcl).value_or(V2vcl_);
        Tdvcl_   = reader.readNonNegative(Params::Tdvcl).value_or(Tdvcl_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Svcwsc<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::ir, [this]
                      { return y_.getData()[static_cast<size_t>(SvcwscInternalVariables::IR)]; });
        monitor_->set(Variable::ii, [this]
                      { return y_.getData()[static_cast<size_t>(SvcwscInternalVariables::II)]; });
        monitor_->set(Variable::p, [this]
                      { return Vr() * y_.getData()[static_cast<size_t>(SvcwscInternalVariables::IR)] + Vi() * y_.getData()[static_cast<size_t>(SvcwscInternalVariables::II)]; });
        monitor_->set(Variable::q, [this]
                      { return y_.getData()[static_cast<size_t>(SvcwscInternalVariables::QBR)]; });
        monitor_->set(Variable::b, [this]
                      { return y_.getData()[static_cast<size_t>(SvcwscInternalVariables::BSVS)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Svcwsc<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Svcwsc: Ts1, Ts3, Ts5, Ts6, Ts7, Ts9, Ts14, Ts10, and Ts12 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Svcwsc<scalar_type, index_type>::setDerivedParameters()
      {
        if (Ts1_ < TIME_CONSTANT_MINIMUM || Ts3_ < TIME_CONSTANT_MINIMUM || Ts5_ < TIME_CONSTANT_MINIMUM || Ts6_ < TIME_CONSTANT_MINIMUM || Ts7_ < TIME_CONSTANT_MINIMUM || Ts9_ < TIME_CONSTANT_MINIMUM || Ts14_ < TIME_CONSTANT_MINIMUM || Ts10_ < TIME_CONSTANT_MINIMUM || Ts12_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Ts1_  = std::max(Ts1_, TIME_CONSTANT_MINIMUM);
        Ts3_  = std::max(Ts3_, TIME_CONSTANT_MINIMUM);
        Ts5_  = std::max(Ts5_, TIME_CONSTANT_MINIMUM);
        Ts6_  = std::max(Ts6_, TIME_CONSTANT_MINIMUM);
        Ts7_  = std::max(Ts7_, TIME_CONSTANT_MINIMUM);
        Ts9_  = std::max(Ts9_, TIME_CONSTANT_MINIMUM);
        Ts14_ = std::max(Ts14_, TIME_CONSTANT_MINIMUM);
        Ts10_ = std::max(Ts10_, TIME_CONSTANT_MINIMUM);
        Ts12_ = std::max(Ts12_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

        dvhi_ = Dv_;
        dvlo_ = -Dv_;
        if (Dv_ == ZERO<RealT>)
        {
          dvhi_ = Bpmax_ / Ksvs_;
          dvlo_ = Bpmin_ / Ksvs_;
        }
        if (b_ == 1)
        {
          prop_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svcwsc<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svcwsc<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svcwsc<scalar_type, index_type>::Ir()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ir();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Svcwsc<scalar_type, index_type>::Ii()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Ii();
      }
    } // namespace Converter
  } // namespace PhasorDynamics
} // namespace GridKit
