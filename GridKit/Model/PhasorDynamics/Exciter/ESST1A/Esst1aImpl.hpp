/**
 * @file Esst1aImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ESST1A exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST1A/Esst1a.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ESST1A/Esst1aData.hpp>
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
       * @brief Construct a ESST1A exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Esst1a<scalar_type, index_type>::Esst1a(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Esst1aInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Esst1a<scalar_type, index_type>::~Esst1a()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Esst1a<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Esst1a<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Esst1aInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Esst1aExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Esst1aSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ESST1A configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Esst1a<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Esst1a");

        bus_ports_.verify(checks);

        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(3), "UEL must be 0, 1, 2, or 3");
        checks.check(VOS_ >= static_cast<IdxT>(0) && VOS_ <= static_cast<IdxT>(2), "VOS must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(ViMin_ < ViMax_, "ViMin must be less than ViMax");
        checks.check(VaMin_ < VaMax_, "VaMin must be less than VaMax");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check((Kc_ == ZERO<RealT> && Klr_ == ZERO<RealT>) || ports_.in.template get<Esst1aSignalInputs::ifd>().connected(), "ifd signal is required when Kc or Klr is nonzero");
        checks.check(ports_.out.template get<Esst1aSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Esst1aSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Esst1aSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<Esst1aSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Esst1aSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Esst1aSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Esst1aSignalInputs::voel>("voel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Esst1a<scalar_type, index_type>::initialize()
      {
        const auto VA   = static_cast<size_t>(Esst1aInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Esst1aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Esst1aInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(Esst1aInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(Esst1aInternalVariables::XF);
        const auto VI   = static_cast<size_t>(Esst1aInternalVariables::VI);
        const auto VLV  = static_cast<size_t>(Esst1aInternalVariables::VLV);
        const auto EFD  = static_cast<size_t>(Esst1aInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Esst1a: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};

        if (ports_.in.template get<Esst1aSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Esst1aSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        const ScalarT vi  = Math::clamp(vref + vos1_ * vs + uel1_ * vuel - ec, ViMin_, ViMax_);
        const ScalarT vhv = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);

        y[VA]   = std::clamp(static_cast<RealT>(Ka_ * vhv), VaMin_, VaMax_);
        y[VC]   = ec;
        y[XLL]  = vhv;
        y[XLL1] = vhv;
        y[XF]   = efd;
        y[VI]   = vi;
        y[VLV]  = efd;
        y[EFD]  = efd_;

        ports_.in.template get<Esst1aSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<Esst1aSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Esst1aSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Esst1aSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Esst1aSignalInputs::voel>().writeValue(ScalarT{voel_});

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
      int Esst1a<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VA   = static_cast<size_t>(Esst1aInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Esst1aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Esst1aInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(Esst1aInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(Esst1aInternalVariables::XF);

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
      int Esst1a<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Esst1a<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD  = static_cast<size_t>(Esst1aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst1aExternalVariables::VOEL);

        ws_indices_[IFD]  = ports_.in.template get<Esst1aSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF] = ports_.in.template get<Esst1aSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]   = ports_.in.template get<Esst1aSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL] = ports_.in.template get<Esst1aSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL] = ports_.in.template get<Esst1aSignalInputs::voel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Esst1a<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD  = static_cast<size_t>(Esst1aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst1aExternalVariables::VOEL);

        auto* ws = ws_.getData();

        ws[IFD]  = ports_.in.template get<Esst1aSignalInputs::ifd>().readSignal();
        ws[VREF] = ports_.in.template get<Esst1aSignalInputs::vref>().readSignal();
        ws[VS]   = ports_.in.template get<Esst1aSignalInputs::vs>().readSignal();
        ws[VUEL] = ports_.in.template get<Esst1aSignalInputs::vuel>().readSignal();
        ws[VOEL] = ports_.in.template get<Esst1aSignalInputs::voel>().readSignal();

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
      const Model::VariableMonitorBase* Esst1a<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Esst1a<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VA   = static_cast<size_t>(Esst1aInternalVariables::VA);
        const auto VC   = static_cast<size_t>(Esst1aInternalVariables::VC);
        const auto XLL  = static_cast<size_t>(Esst1aInternalVariables::XLL);
        const auto XLL1 = static_cast<size_t>(Esst1aInternalVariables::XLL1);
        const auto XF   = static_cast<size_t>(Esst1aInternalVariables::XF);
        const auto VI   = static_cast<size_t>(Esst1aInternalVariables::VI);
        const auto VLV  = static_cast<size_t>(Esst1aInternalVariables::VLV);
        const auto EFD  = static_cast<size_t>(Esst1aInternalVariables::EFD);

        const auto IFD  = static_cast<size_t>(Esst1aExternalVariables::IFD);
        const auto VREF = static_cast<size_t>(Esst1aExternalVariables::VREF);
        const auto VS   = static_cast<size_t>(Esst1aExternalVariables::VS);
        const auto VUEL = static_cast<size_t>(Esst1aExternalVariables::VUEL);
        const auto VOEL = static_cast<size_t>(Esst1aExternalVariables::VOEL);

        const ScalarT va   = y[VA];
        const ScalarT vc   = y[VC];
        const ScalarT xll  = y[XLL];
        const ScalarT xll1 = y[XLL1];
        const ScalarT xf   = y[XF];
        const ScalarT vi   = y[VI];
        const ScalarT vlv  = y[VLV];
        const ScalarT efd  = y[EFD];

        const ScalarT va_dot   = yp[VA];
        const ScalarT vc_dot   = yp[VC];
        const ScalarT xll_dot  = yp[XLL];
        const ScalarT xll1_dot = yp[XLL1];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ifd  = ws[IFD];
        const ScalarT vref = ws[VREF];
        const ScalarT vs   = ws[VS];
        const ScalarT vuel = ws[VUEL];
        const ScalarT voel = ws[VOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf   = Kf_ / Tf_ * (vlv - xf);
        const ScalarT vhv  = vi + uel2_ * vuel_on_ * (Math::max(Ka_ * vi, Ka_ * vuel) / Ka_ - vi);
        const ScalarT vll  = Math::leadlag(vhv, xll, Tc_, Tb_);
        const ScalarT vsum = va + vos2_ * vs - Math::ramp(Klr_ * (ifd - Ilr_));
        const ScalarT vhv2 = vsum + uel3_ * vuel_on_ * (Math::max(vsum, vuel) - vsum);

        f[VA]   = -va_dot + Math::antiwindup(va, (Ka_ * Math::leadlag(vll, xll1, Tc1_, Tb1_) - va) / Ta_, VaMin_, VaMax_);
        f[VC]   = -vc_dot + (ec - vc) / Tr_;
        f[XLL]  = -xll_dot + (vhv - xll) / Tb_;
        f[XLL1] = -xll1_dot + (vll - xll1) / Tb1_;
        f[XF]   = -xf_dot + (vlv - xf) / Tf_;
        f[VI]   = -vi + Math::clamp(vref + vos1_ * vs + uel1_ * vuel - vc - vf, ViMin_, ViMax_);
        f[VLV]  = -vlv + vhv2 + voel_on_ * (Math::min(vhv2, voel) - vhv2);
        f[EFD]  = -efd + Math::max(Math::min(vlv, ec * Vrmax_ - Kc_ * ifd), ec * Vrmin_);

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
      void Esst1a<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Esst1a");
        const Model::ParameterReader    reader(data, "Esst1a");

        efd_  = initial_values.readReal(InitialValue::efd).value_or(efd_);
        ifd_  = initial_values.readReal(InitialValue::ifd).value_or(ifd_);
        vref_ = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_   = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_ = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_ = initial_values.readReal(InitialValue::voel).value_or(voel_);

        UEL_   = reader.readInteger(Params::UEL).value_or(UEL_);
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
      void Esst1a<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Esst1aInternalVariables::EFD)]; });
        monitor_->set(Variable::va, [this]
                      { return y_.getData()[static_cast<size_t>(Esst1aInternalVariables::VA)]; });
        monitor_->set(Variable::vi, [this]
                      { return y_.getData()[static_cast<size_t>(Esst1aInternalVariables::VI)]; });
        monitor_->set(Variable::vlv, [this]
                      { return y_.getData()[static_cast<size_t>(Esst1aInternalVariables::VLV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Esst1a<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Esst1a: Tr, Tb, Tb1, Ta, and Tf below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Esst1a<scalar_type, index_type>::setDerivedParameters()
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
      scalar_type& Esst1a<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Esst1a<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
