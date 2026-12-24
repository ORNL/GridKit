/**
 * @file St1cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST1C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST1C/St1cData.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Enum.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Construct a ST1C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::St1c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St1cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St1c<scalar_type, index_type>::~St1c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St1cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St1cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St1cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST1C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St1c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St1c");

        bus_ports_.verify(checks);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(3), "OEL must be 0, 1, 2, or 3");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(3), "SCL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<St1cSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Klr is nonzero");
        checks.check(ports_.out.template get<St1cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St1cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St1cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St1cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St1cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St1cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St1cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St1cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St1cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St1cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::initialize()
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);
        const auto VI   = static_cast<size_t>(St1cInternalVariables::VI);
        const auto VHV2 = static_cast<size_t>(St1cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St1cInternalVariables::VLV2);
        const auto VHV3 = static_cast<size_t>(St1cInternalVariables::VHV3);
        const auto VLV3 = static_cast<size_t>(St1cInternalVariables::VLV3);
        const auto EFD  = static_cast<size_t>(St1cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "St1c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<St1cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St1cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT vi   = Math::clamp(vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec, ViMin_, ViMax_);
        const ScalarT vh2  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vhv2 = vh2 + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh2, Ka_ * vscluel) / Ka_ - vh2);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Ka_ * vhv2, Ka_ * voel) / Ka_ - vhv2);
        const ScalarT vlv2 = vl2 + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl2, Ka_ * vscloel) / Ka_ - vl2);
        const ScalarT va{std::clamp(static_cast<RealT>(Ka_ * vlv2), VaMin_, VaMax_)};
        const ScalarT vsum = va + vos2_ * vs - Klr_ * Math::ramp(ifd - Ilr_);
        const ScalarT vh3  = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);

        y[VA]   = va;
        y[VC]   = ec;
        y[XLL]  = vlv2;
        y[XLL1] = vlv2;
        y[XF]   = efd;
        y[VI]   = vi;
        y[VHV2] = vhv2;
        y[VLV2] = vlv2;
        y[VHV3] = vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        y[VLV3] = efd;
        y[EFD]  = efd_;

        ports_.in.template get<St1cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<St1cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<St1cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<St1cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<St1cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<St1cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<St1cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<St1cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int St1c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VA]   = true;
        tag_[VC]   = true;
        tag_[XLL]  = true;
        tag_[XLL1] = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        ws_indices_[IFD]     = ports_.in.template get<St1cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<St1cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<St1cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<St1cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<St1cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<St1cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<St1cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<St1cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St1c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IFD]     = ports_.in.template get<St1cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<St1cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<St1cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<St1cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<St1cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<St1cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<St1cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<St1cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* St1c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St1c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VA   = static_cast<size_t>(St1cInternalVariables::VA);
        const auto VC   = static_cast<size_t>(St1cInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(St1cInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(St1cInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(St1cInternalVariables::XF);
        const auto VI   = static_cast<size_t>(St1cInternalVariables::VI);
        const auto VHV2 = static_cast<size_t>(St1cInternalVariables::VHV2);
        const auto VLV2 = static_cast<size_t>(St1cInternalVariables::VLV2);
        const auto VHV3 = static_cast<size_t>(St1cInternalVariables::VHV3);
        const auto VLV3 = static_cast<size_t>(St1cInternalVariables::VLV3);
        const auto EFD  = static_cast<size_t>(St1cInternalVariables::EFD);

        const auto IFD     = static_cast<size_t>(St1cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St1cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St1cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St1cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St1cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St1cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St1cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St1cExternalVariables::VSCLOEL);

        const ScalarT va   = y[VA];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xll1 = y[XLL1];
        const ScalarT xf   = y[XF];
        const ScalarT vi   = y[VI];
        const ScalarT vhv2 = y[VHV2];
        const ScalarT vlv2 = y[VLV2];
        const ScalarT vhv3 = y[VHV3];
        const ScalarT vlv3 = y[VLV3];
        const ScalarT efd  = y[EFD];

        const ScalarT va_dot   = yp[VA];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xll1_dot = yp[XLL1];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf   = Kf_ / Tf_ * (vlv3 - xf);
        const ScalarT vh2  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vl2  = vhv2 + oel2_ * voel_on_ * (Math::min(Ka_ * vhv2, Ka_ * voel) / Ka_ - vhv2);
        const ScalarT vll  = Math::leadlag(vlv2, xll, Tc_, Tb_);
        const ScalarT vsum = va + vos2_ * vs - Klr_ * Math::ramp(ifd - Ilr_);
        const ScalarT vh3  = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);
        const ScalarT vl3  = vhv3 + oel3_ * voel_on_ * (Math::min(vhv3, voel) - vhv3);

        f[VA]   = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va) / Ta_, VaMin_, VaMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (vlv2 - xll) / Tb_;
        f[XLL1] = -xll1_dot + (vll - xll1) / Tb1_;
        f[XF]   = -xf_dot + (vlv3 - xf) / Tf_;
        f[VI]   = -vi + Math::clamp(vref + vos1_ * vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf, ViMin_, ViMax_);
        f[VHV2] = -vhv2 + vh2 + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh2, Ka_ * vscluel) / Ka_ - vh2);
        f[VLV2] = -vlv2 + vl2 + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl2, Ka_ * vscloel) / Ka_ - vl2);
        f[VHV3] = -vhv3 + vh3 + scl3_ * vscluel_on_ * (Math::max(vh3, vscluel) - vh3);
        f[VLV3] = -vlv3 + vl3 + scl3_ * vscloel_on_ * (Math::min(vl3, vscloel) - vl3);
        f[EFD]  = -efd + Math::max(Math::min(vlv3, ec * Vrmax_ - Kc_ * ifd), ec * Vrmin_);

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
      void St1c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St1c");
        const Model::ParameterReader    reader(data, "St1c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_     = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_   = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_   = reader.readInteger(Params::SCL).value_or(SCL_);
        VOS_   = reader.readInteger(Params::VOS).value_or(VOS_);
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        ViMax_ = reader.readReal(Params::ViMax).value_or(ViMax_);
        ViMin_ = reader.readReal(Params::ViMin).value_or(ViMin_);
        Tc_    = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Tb_    = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Ka_    = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_    = reader.readNonNegative(Params::Ta).value_or(Ta_);
        VaMax_ = reader.readReal(Params::VaMax).value_or(VaMax_);
        VaMin_ = reader.readReal(Params::VaMin).value_or(VaMin_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Kf_    = reader.readReal(Params::Kf).value_or(Kf_);
        Tf_    = reader.readNonNegative(Params::Tf).value_or(Tf_);
        Klr_   = reader.readNonNegative(Params::Klr).value_or(Klr_);
        Ilr_   = reader.readReal(Params::Ilr).value_or(Ilr_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VA)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VI)]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[static_cast<size_t>(St1cInternalVariables::VLV3)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St1c: Tr, Tb, Tb1, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St1c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Tb1_ = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tf_  = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(3))
        {
          oel3_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(3))
        {
          uel3_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(3))
        {
          scl3_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(1))
        {
          vos1_ = ONE<RealT>;
        }
        if (VOS_ == static_cast<IdxT>(2))
        {
          vos2_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St1c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St1c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
