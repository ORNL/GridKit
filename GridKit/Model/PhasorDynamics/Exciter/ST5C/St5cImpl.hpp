/**
 * @file St5cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the ST5C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST5C/St5c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/ST5C/St5cData.hpp>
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
       * @brief Construct a ST5C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      St5c<scalar_type, index_type>::St5c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<St5cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      St5c<scalar_type, index_type>::~St5c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(St5cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<St5cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<St5cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the ST5C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks St5c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("St5c");

        bus_ports_.verify(checks);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Kr_ > ZERO<RealT>, "Kr must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Kc_ == ZERO<RealT> || ports_.in.template get<St5cSignalInputs::ifd>().connected(), "ifd signal is required when Kc is nonzero");
        checks.check(ports_.out.template get<St5cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<St5cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<St5cSignalInputs::ifd>("ifd");
        check_attached_signal.template operator()<St5cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<St5cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<St5cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<St5cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<St5cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<St5cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<St5cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::initialize()
      {
        const auto XE  = static_cast<size_t>(St5cInternalVariables::XE);
        const auto VC  = static_cast<size_t>(St5cInternalVariables::VC);
        const auto X1  = static_cast<size_t>(St5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(St5cInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(St5cInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(St5cInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(St5cInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(St5cInternalVariables::XO2);
        const auto VHV = static_cast<size_t>(St5cInternalVariables::VHV);
        const auto VLV = static_cast<size_t>(St5cInternalVariables::VLV);
        const auto VR  = static_cast<size_t>(St5cInternalVariables::VR);
        const auto EFD = static_cast<size_t>(St5cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "St5c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT ifd{ifd_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<St5cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St5cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St5cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<St5cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT ev  = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(Kr_ * ev, Kr_ * vuel) / Kr_ - ev);
        const ScalarT vhv = vh + scl2_ * vscluel_on_ * (Math::max(Kr_ * vh, Kr_ * vscluel) / Kr_ - vh);
        const ScalarT so  = oel2_ * voel_on_ * Math::sigmoid(Kr_ * (vhv - voel));
        const ScalarT su  = (ONE<RealT> - so) * uel2_ * vuel_on_ * Math::sigmoid(Kr_ * (vuel - ev));
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Kr_ * vhv, Kr_ * voel) / Kr_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(Kr_ * vl, Kr_ * vscloel) / Kr_ - vl);
        const ScalarT er  = Kr_ * (vlv + vs);
        const ScalarT x1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT v1 = Math::leadlag(er, x1, Tc1_, Tb1_);
        const ScalarT xo1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT vo1 = Math::leadlag(er, xo1, Toc1_, Tob1_);
        const ScalarT xu1{std::clamp(static_cast<RealT>(er), Vrmin_, Vrmax_)};
        const ScalarT vu1 = Math::leadlag(er, xu1, Tuc1_, Tub1_);
        const ScalarT vr  = Math::clamp(v1 + so * (vo1 - v1) + su * (vu1 - v1), Vrmin_, Vrmax_);

        y[XE]  = std::clamp(static_cast<RealT>(vr - Kc_ * ifd), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_));
        y[VC]  = ec;
        y[X1]  = x1;
        y[X2]  = er;
        y[XU1] = xu1;
        y[XU2] = er;
        y[XO1] = xo1;
        y[XO2] = er;
        y[VHV] = vhv;
        y[VLV] = vlv;
        y[VR]  = vr;
        y[EFD] = efd_;

        ports_.in.template get<St5cSignalInputs::ifd>().writeValue(ScalarT{ifd_});
        ports_.in.template get<St5cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<St5cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<St5cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<St5cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<St5cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<St5cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<St5cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int St5c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto XE  = static_cast<size_t>(St5cInternalVariables::XE);
        const auto VC  = static_cast<size_t>(St5cInternalVariables::VC);
        const auto X1  = static_cast<size_t>(St5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(St5cInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(St5cInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(St5cInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(St5cInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(St5cInternalVariables::XO2);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[XE]  = true;
        tag_[VC]  = true;
        tag_[X1]  = true;
        tag_[X2]  = true;
        tag_[XU1] = true;
        tag_[XU2] = true;
        tag_[XO1] = true;
        tag_[XO2] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::setSignalIndices()
      {
        const auto IFD     = static_cast<size_t>(St5cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St5cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St5cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St5cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St5cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St5cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St5cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St5cExternalVariables::VSCLOEL);

        ws_indices_[IFD]     = ports_.in.template get<St5cSignalInputs::ifd>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<St5cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<St5cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<St5cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<St5cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<St5cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<St5cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<St5cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int St5c<scalar_type, index_type>::evaluateResidual()
      {
        const auto IFD     = static_cast<size_t>(St5cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St5cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St5cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St5cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St5cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St5cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St5cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St5cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[IFD]     = ports_.in.template get<St5cSignalInputs::ifd>().readSignal();
        ws[VREF]    = ports_.in.template get<St5cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<St5cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<St5cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<St5cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<St5cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<St5cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<St5cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* St5c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int St5c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto XE  = static_cast<size_t>(St5cInternalVariables::XE);
        const auto VC  = static_cast<size_t>(St5cInternalVariables::VC);
        const auto X1  = static_cast<size_t>(St5cInternalVariables::X1);
        const auto X2  = static_cast<size_t>(St5cInternalVariables::X2);
        const auto XU1 = static_cast<size_t>(St5cInternalVariables::XU1);
        const auto XU2 = static_cast<size_t>(St5cInternalVariables::XU2);
        const auto XO1 = static_cast<size_t>(St5cInternalVariables::XO1);
        const auto XO2 = static_cast<size_t>(St5cInternalVariables::XO2);
        const auto VHV = static_cast<size_t>(St5cInternalVariables::VHV);
        const auto VLV = static_cast<size_t>(St5cInternalVariables::VLV);
        const auto VR  = static_cast<size_t>(St5cInternalVariables::VR);
        const auto EFD = static_cast<size_t>(St5cInternalVariables::EFD);

        const auto IFD     = static_cast<size_t>(St5cExternalVariables::IFD);
        const auto VREF    = static_cast<size_t>(St5cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(St5cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(St5cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(St5cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(St5cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(St5cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(St5cExternalVariables::VSCLOEL);

        const ScalarT xe  = y[XE];
        const ScalarT vc  = y[VC];
        const ScalarT x1  = y[X1];
        const ScalarT x2  = y[X2];
        const ScalarT xu1 = y[XU1];
        const ScalarT xu2 = y[XU2];
        const ScalarT xo1 = y[XO1];
        const ScalarT xo2 = y[XO2];
        const ScalarT vhv = y[VHV];
        const ScalarT vlv = y[VLV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT xe_dot  = yp[XE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT x1_dot  = yp[X1];
        const ScalarT x2_dot  = yp[X2];
        const ScalarT xu1_dot = yp[XU1];
        const ScalarT xu2_dot = yp[XU2];
        const ScalarT xo1_dot = yp[XO1];
        const ScalarT xo2_dot = yp[XO2];

        const ScalarT ifd     = ws[IFD];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT ev  = vref + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(Kr_ * ev, Kr_ * vuel) / Kr_ - ev);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Kr_ * vhv, Kr_ * voel) / Kr_ - vhv);
        const ScalarT er  = Kr_ * (vlv + vs);
        const ScalarT so  = oel2_ * voel_on_ * Math::sigmoid(Kr_ * (vhv - voel));
        const ScalarT su  = (ONE<RealT> - so) * uel2_ * vuel_on_ * Math::sigmoid(Kr_ * (vuel - ev));
        const ScalarT v2  = Math::leadlag(er, x2, Tc2_, Tb2_);
        const ScalarT v1  = Math::leadlag(v2, x1, Tc1_, Tb1_);
        const ScalarT vu2 = Math::leadlag(er, xu2, Tuc2_, Tub2_);
        const ScalarT vu1 = Math::leadlag(vu2, xu1, Tuc1_, Tub1_);
        const ScalarT vo2 = Math::leadlag(er, xo2, Toc2_, Tob2_);
        const ScalarT vo1 = Math::leadlag(vo2, xo1, Toc1_, Tob1_);

        f[XE]  = -xe_dot + awmoving(xe, (vr - Kc_ * ifd - xe) / T1_, ec * Vrmin_, ec * Vrmax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[X1]  = -x1_dot + Math::antiwindup(x1, (v2 - x1) / Tb1_, Vrmin_, Vrmax_);
        f[X2]  = -x2_dot + (er - x2) / Tb2_;
        f[XU1] = -xu1_dot + Math::antiwindup(xu1, (vu2 - xu1) / Tub1_, Vrmin_, Vrmax_);
        f[XU2] = -xu2_dot + (er - xu2) / Tub2_;
        f[XO1] = -xo1_dot + Math::antiwindup(xo1, (vo2 - xo1) / Tob1_, Vrmin_, Vrmax_);
        f[XO2] = -xo2_dot + (er - xo2) / Tob2_;
        f[VHV] = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(Kr_ * vh, Kr_ * vscluel) / Kr_ - vh);
        f[VLV] = -vlv + vl + scl2_ * vscloel_on_ * (Math::min(Kr_ * vl, Kr_ * vscloel) / Kr_ - vl);
        f[VR]  = -vr + Math::clamp(v1 + so * (vo1 - v1) + su * (vu1 - v1), Vrmin_, Vrmax_);
        f[EFD] = -efd + Math::clamp(xe, ec * Vrmin_, ec * Vrmax_);

        return 0;
      }

      //
      //  Private methods
      //

      /**
       * @brief Smooth anti-windup derivative between moving limits
       *
       * @param[in] x Limited state.
       * @param[in] f Unconstrained derivative of @p x.
       * @param[in] lower Lower limit.
       * @param[in] upper Upper limit.
       * @return Anti-windup-limited derivative.
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline scalar_type St5c<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
      {
        const ScalarT above = Math::above(x - lower, ZERO<RealT>);
        const ScalarT below = Math::below(x - upper, ZERO<RealT>);
        return (above * below + (ONE<RealT> - below) * Math::sigmoid(-f) + (ONE<RealT> - above) * Math::sigmoid(f)) * f;
      }

      /**
       * @brief Read the parameters and initial values out of the model data
       *
       * Omitted parameters keep their defaults. Invalid values throw std::invalid_argument.
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      void St5c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "St5c");
        const Model::ParameterReader    reader(data, "St5c");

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
        Tr_    = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Tc1_   = reader.readNonNegative(Params::Tc1).value_or(Tc1_);
        Tb1_   = reader.readNonNegative(Params::Tb1).value_or(Tb1_);
        Tc2_   = reader.readNonNegative(Params::Tc2).value_or(Tc2_);
        Tb2_   = reader.readNonNegative(Params::Tb2).value_or(Tb2_);
        Kr_    = reader.readReal(Params::Kr).value_or(Kr_);
        Vrmax_ = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_ = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        T1_    = reader.readNonNegative(Params::T1).value_or(T1_);
        Kc_    = reader.readNonNegative(Params::Kc).value_or(Kc_);
        Tuc1_  = reader.readNonNegative(Params::Tuc1).value_or(Tuc1_);
        Tub1_  = reader.readNonNegative(Params::Tub1).value_or(Tub1_);
        Tuc2_  = reader.readNonNegative(Params::Tuc2).value_or(Tuc2_);
        Tub2_  = reader.readNonNegative(Params::Tub2).value_or(Tub2_);
        Toc1_  = reader.readNonNegative(Params::Toc1).value_or(Toc1_);
        Tob1_  = reader.readNonNegative(Params::Tob1).value_or(Tob1_);
        Toc2_  = reader.readNonNegative(Params::Toc2).value_or(Toc2_);
        Tob2_  = reader.readNonNegative(Params::Tob2).value_or(Tob2_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void St5c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(St5cInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(St5cInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void St5c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "St5c: Tr, Tb1, Tb2, T1, Tub1, Tub2, Tob1, and Tob2 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void St5c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Tb1_ < TIME_CONSTANT_MINIMUM || Tb2_ < TIME_CONSTANT_MINIMUM || T1_ < TIME_CONSTANT_MINIMUM || Tub1_ < TIME_CONSTANT_MINIMUM || Tub2_ < TIME_CONSTANT_MINIMUM || Tob1_ < TIME_CONSTANT_MINIMUM || Tob2_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_   = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Tb1_  = std::max(Tb1_, TIME_CONSTANT_MINIMUM);
        Tb2_  = std::max(Tb2_, TIME_CONSTANT_MINIMUM);
        T1_   = std::max(T1_, TIME_CONSTANT_MINIMUM);
        Tub1_ = std::max(Tub1_, TIME_CONSTANT_MINIMUM);
        Tub2_ = std::max(Tub2_, TIME_CONSTANT_MINIMUM);
        Tob1_ = std::max(Tob1_, TIME_CONSTANT_MINIMUM);
        Tob2_ = std::max(Tob2_, TIME_CONSTANT_MINIMUM);

        if (OEL_ == static_cast<IdxT>(1))
        {
          oel1_ = ONE<RealT>;
        }
        if (OEL_ == static_cast<IdxT>(2))
        {
          oel2_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(1))
        {
          uel1_ = ONE<RealT>;
        }
        if (UEL_ == static_cast<IdxT>(2))
        {
          uel2_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(1))
        {
          scl1_ = ONE<RealT>;
        }
        if (SCL_ == static_cast<IdxT>(2))
        {
          scl2_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St5c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& St5c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
