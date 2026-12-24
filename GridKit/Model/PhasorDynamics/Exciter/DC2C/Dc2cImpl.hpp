/**
 * @file Dc2cImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the DC2C exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC2C/Dc2c.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/DC2C/Dc2cData.hpp>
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
       * @brief Construct a DC2C exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Dc2c<scalar_type, index_type>::Dc2c(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Dc2cInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Dc2c<scalar_type, index_type>::~Dc2c()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Dc2cInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Dc2cExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Dc2cSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the DC2C configuration
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Dc2c<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Dc2c");

        bus_ports_.verify(checks);

        checks.check(OEL_ >= static_cast<IdxT>(0) && OEL_ <= static_cast<IdxT>(2), "OEL must be 0, 1, or 2");
        checks.check(UEL_ >= static_cast<IdxT>(0) && UEL_ <= static_cast<IdxT>(2), "UEL must be 0, 1, or 2");
        checks.check(SCL_ >= static_cast<IdxT>(0) && SCL_ <= static_cast<IdxT>(2), "SCL must be 0, 1, or 2");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vemin_ < Vemax_, "Vemin must be less than Vemax");
        checks.check(!Spdmlt_ || ports_.in.template get<Dc2cSignalInputs::speed>().connected(), "speed signal is required when Spdmlt is enabled");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Dc2cSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Dc2cSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Dc2cSignalInputs::speed>("speed");
        check_attached_signal.template operator()<Dc2cSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Dc2cSignalInputs::vs>("vs");
        check_attached_signal.template operator()<Dc2cSignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Dc2cSignalInputs::voel>("voel");
        check_attached_signal.template operator()<Dc2cSignalInputs::vscl>("vscl");
        check_attached_signal.template operator()<Dc2cSignalInputs::vscluel>("vscluel");
        check_attached_signal.template operator()<Dc2cSignalInputs::vscloel>("vscloel");

        return checks;
      }

      /**
       * @brief Initialize from the values of the state file
       *
       * @return Zero on success; nonzero when the configuration is invalid.
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::initialize()
      {
        const auto VE  = static_cast<size_t>(Dc2cInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Dc2cInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Dc2cInternalVariables::XA);
        const auto XF  = static_cast<size_t>(Dc2cInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Dc2cInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Dc2cInternalVariables::EV);
        const auto VHV = static_cast<size_t>(Dc2cInternalVariables::VHV);
        const auto VLV = static_cast<size_t>(Dc2cInternalVariables::VLV);
        const auto VR  = static_cast<size_t>(Dc2cInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Dc2cInternalVariables::EFD);

        if (!this->verifyAndLog())
        {
          Log::error() << "Dc2c: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const ScalarT ec = std::sqrt(Vr() * Vr() + Vi() * Vi());
        const ScalarT efd{efd_};
        const ScalarT omega{speed_};
        const ScalarT vref{vref_};
        const ScalarT vs{vs_};
        const ScalarT vuel{vuel_};
        const ScalarT voel{voel_};
        const ScalarT vscl{vscl_};
        const ScalarT vscluel{vscluel_};
        const ScalarT vscloel{vscloel_};

        if (ports_.in.template get<Dc2cSignalInputs::vuel>().connected())
        {
          vuel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::voel>().connected())
        {
          voel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::vscluel>().connected())
        {
          vscluel_on_ = ONE<RealT>;
        }

        if (ports_.in.template get<Dc2cSignalInputs::vscloel>().connected())
        {
          vscloel_on_ = ONE<RealT>;
        }

        const ScalarT ve  = efd / (ONE<RealT> + spd_on_ * omega);
        const ScalarT ev  = vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - ec;
        const ScalarT vh  = ev + uel2_ * vuel_on_ * (Math::max(Ka_ * ev, Ka_ * vuel) / Ka_ - ev);
        const ScalarT vhv = vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);
        const ScalarT vlv = vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        const ScalarT xa{std::clamp(static_cast<RealT>(Ka_ * vlv), static_cast<RealT>(ec * Vrmin_), static_cast<RealT>(ec * Vrmax_))};

        y[VE]  = ve;
        y[VC]  = ec;
        y[XA]  = xa;
        y[XF]  = ve;
        y[XLL] = ev;
        y[EV]  = ev;
        y[VHV] = vhv;
        y[VLV] = vlv;
        y[VR]  = Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        y[EFD] = efd_;

        ports_.in.template get<Dc2cSignalInputs::speed>().writeValue(ScalarT{speed_});
        ports_.in.template get<Dc2cSignalInputs::vref>().writeValue(ScalarT{vref_});
        ports_.in.template get<Dc2cSignalInputs::vs>().writeValue(ScalarT{vs_});
        ports_.in.template get<Dc2cSignalInputs::vuel>().writeValue(ScalarT{vuel_});
        ports_.in.template get<Dc2cSignalInputs::voel>().writeValue(ScalarT{voel_});
        ports_.in.template get<Dc2cSignalInputs::vscl>().writeValue(ScalarT{vscl_});
        ports_.in.template get<Dc2cSignalInputs::vscluel>().writeValue(ScalarT{vscluel_});
        ports_.in.template get<Dc2cSignalInputs::vscloel>().writeValue(ScalarT{vscloel_});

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
      int Dc2c<scalar_type, index_type>::tagDifferentiable()
      {
        const auto VE  = static_cast<size_t>(Dc2cInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Dc2cInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Dc2cInternalVariables::XA);
        const auto XF  = static_cast<size_t>(Dc2cInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Dc2cInternalVariables::XLL);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[VE]  = true;
        tag_[VC]  = true;
        tag_[XA]  = true;
        tag_[XF]  = true;
        tag_[XLL] = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA   = static_cast<size_t>(Dc2cExternalVariables::OMEGA);
        const auto VREF    = static_cast<size_t>(Dc2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc2cExternalVariables::VSCLOEL);

        ws_indices_[OMEGA]   = ports_.in.template get<Dc2cSignalInputs::speed>().signalVariableIndex();
        ws_indices_[VREF]    = ports_.in.template get<Dc2cSignalInputs::vref>().signalVariableIndex();
        ws_indices_[VS]      = ports_.in.template get<Dc2cSignalInputs::vs>().signalVariableIndex();
        ws_indices_[VUEL]    = ports_.in.template get<Dc2cSignalInputs::vuel>().signalVariableIndex();
        ws_indices_[VOEL]    = ports_.in.template get<Dc2cSignalInputs::voel>().signalVariableIndex();
        ws_indices_[VSCL]    = ports_.in.template get<Dc2cSignalInputs::vscl>().signalVariableIndex();
        ws_indices_[VSCLUEL] = ports_.in.template get<Dc2cSignalInputs::vscluel>().signalVariableIndex();
        ws_indices_[VSCLOEL] = ports_.in.template get<Dc2cSignalInputs::vscloel>().signalVariableIndex();

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Dc2c<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA   = static_cast<size_t>(Dc2cExternalVariables::OMEGA);
        const auto VREF    = static_cast<size_t>(Dc2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc2cExternalVariables::VSCLOEL);

        auto* ws = ws_.getData();

        ws[OMEGA]   = ports_.in.template get<Dc2cSignalInputs::speed>().readSignal();
        ws[VREF]    = ports_.in.template get<Dc2cSignalInputs::vref>().readSignal();
        ws[VS]      = ports_.in.template get<Dc2cSignalInputs::vs>().readSignal();
        ws[VUEL]    = ports_.in.template get<Dc2cSignalInputs::vuel>().readSignal();
        ws[VOEL]    = ports_.in.template get<Dc2cSignalInputs::voel>().readSignal();
        ws[VSCL]    = ports_.in.template get<Dc2cSignalInputs::vscl>().readSignal();
        ws[VSCLUEL] = ports_.in.template get<Dc2cSignalInputs::vscluel>().readSignal();
        ws[VSCLOEL] = ports_.in.template get<Dc2cSignalInputs::vscloel>().readSignal();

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
      const Model::VariableMonitorBase* Dc2c<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Dc2c<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto VE  = static_cast<size_t>(Dc2cInternalVariables::VE);
        const auto VC  = static_cast<size_t>(Dc2cInternalVariables::VC);
        const auto XA  = static_cast<size_t>(Dc2cInternalVariables::XA);
        const auto XF  = static_cast<size_t>(Dc2cInternalVariables::XF);
        const auto XLL = static_cast<size_t>(Dc2cInternalVariables::XLL);
        const auto EV  = static_cast<size_t>(Dc2cInternalVariables::EV);
        const auto VHV = static_cast<size_t>(Dc2cInternalVariables::VHV);
        const auto VLV = static_cast<size_t>(Dc2cInternalVariables::VLV);
        const auto VR  = static_cast<size_t>(Dc2cInternalVariables::VR);
        const auto EFD = static_cast<size_t>(Dc2cInternalVariables::EFD);

        const auto OMEGA   = static_cast<size_t>(Dc2cExternalVariables::OMEGA);
        const auto VREF    = static_cast<size_t>(Dc2cExternalVariables::VREF);
        const auto VS      = static_cast<size_t>(Dc2cExternalVariables::VS);
        const auto VUEL    = static_cast<size_t>(Dc2cExternalVariables::VUEL);
        const auto VOEL    = static_cast<size_t>(Dc2cExternalVariables::VOEL);
        const auto VSCL    = static_cast<size_t>(Dc2cExternalVariables::VSCL);
        const auto VSCLUEL = static_cast<size_t>(Dc2cExternalVariables::VSCLUEL);
        const auto VSCLOEL = static_cast<size_t>(Dc2cExternalVariables::VSCLOEL);

        const ScalarT ve  = y[VE];
        const ScalarT vc  = y[VC];
        const ScalarT xa  = y[XA];
        const ScalarT xf  = y[XF];
        const ScalarT xll = y[XLL];
        const ScalarT ev  = y[EV];
        const ScalarT vhv = y[VHV];
        const ScalarT vlv = y[VLV];
        const ScalarT vr  = y[VR];
        const ScalarT efd = y[EFD];

        const ScalarT ve_dot  = yp[VE];
        const ScalarT vc_dot  = yp[VC];
        const ScalarT xa_dot  = yp[XA];
        const ScalarT xf_dot  = yp[XF];
        const ScalarT xll_dot = yp[XLL];

        const ScalarT omega   = ws[OMEGA];
        const ScalarT vref    = ws[VREF];
        const ScalarT vs      = ws[VS];
        const ScalarT vuel    = ws[VUEL];
        const ScalarT voel    = ws[VOEL];
        const ScalarT vscl    = ws[VSCL];
        const ScalarT vscluel = ws[VSCLUEL];
        const ScalarT vscloel = ws[VSCLOEL];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT vf  = Kf_ / Tf1_ * (ve - xf);
        const ScalarT vll = Math::leadlag(ev, xll, Tc_, Tb_);
        const ScalarT vh  = vll + uel2_ * vuel_on_ * (Math::max(Ka_ * vll, Ka_ * vuel) / Ka_ - vll);
        const ScalarT vl  = vhv + oel2_ * voel_on_ * (Math::min(Ka_ * vhv, Ka_ * voel) / Ka_ - vhv);

        f[VE]  = -ve_dot + Math::antiwindup(ve, (vr - Ke_ * ve - SB_ * Math::qramp(ve - SA_)) / Te_, Vemin_, Vemax_);
        f[VC]  = -vc_dot + (ec - vc) / Tr_;
        f[XA]  = -xa_dot + awmoving(xa, (Ka_ * vlv - xa) / Ta_, ec * Vrmin_, ec * Vrmax_);
        f[XF]  = -xf_dot + (ve - xf) / Tf1_;
        f[XLL] = -xll_dot + (ev - xll) / Tb_;
        f[EV]  = -ev + vref + vs + uel1_ * vuel + oel1_ * voel + scl1_ * vscl - vc - vf;
        f[VHV] = -vhv + vh + scl2_ * vscluel_on_ * (Math::max(Ka_ * vh, Ka_ * vscluel) / Ka_ - vh);
        f[VLV] = -vlv + vl + scl2_ * vscloel_on_ * (Math::min(Ka_ * vl, Ka_ * vscloel) / Ka_ - vl);
        f[VR]  = -vr + Math::clamp(xa, ec * Vrmin_, ec * Vrmax_);
        f[EFD] = -efd + (ONE<RealT> + spd_on_ * omega) * ve;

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
      __attribute__((always_inline)) inline scalar_type Dc2c<scalar_type, index_type>::awmoving(ScalarT x, ScalarT f, ScalarT lower, ScalarT upper)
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
      void Dc2c<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params       = typename ModelDataT::Parameters;
        using InitialValue = typename ModelDataT::InitialValues;

        const Model::InitialValueReader initial_values(data, "Dc2c");
        const Model::ParameterReader    reader(data, "Dc2c");

        efd_     = initial_values.readReal(InitialValue::efd).value_or(efd_);
        speed_   = initial_values.readReal(InitialValue::speed).value_or(speed_);
        vref_    = initial_values.readReal(InitialValue::vref).value_or(vref_);
        vs_      = initial_values.readReal(InitialValue::vs).value_or(vs_);
        vuel_    = initial_values.readReal(InitialValue::vuel).value_or(vuel_);
        voel_    = initial_values.readReal(InitialValue::voel).value_or(voel_);
        vscl_    = initial_values.readReal(InitialValue::vscl).value_or(vscl_);
        vscluel_ = initial_values.readReal(InitialValue::vscluel).value_or(vscluel_);
        vscloel_ = initial_values.readReal(InitialValue::vscloel).value_or(vscloel_);

        OEL_    = reader.readInteger(Params::OEL).value_or(OEL_);
        UEL_    = reader.readInteger(Params::UEL).value_or(UEL_);
        SCL_    = reader.readInteger(Params::SCL).value_or(SCL_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta_     = reader.readNonNegative(Params::Ta).value_or(Ta_);
        Tb_     = reader.readNonNegative(Params::Tb).value_or(Tb_);
        Tc_     = reader.readNonNegative(Params::Tc).value_or(Tc_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        Kf_     = reader.readReal(Params::Kf).value_or(Kf_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Vemax_  = reader.readReal(Params::Vemax).value_or(Vemax_);
        Vemin_  = reader.readReal(Params::Vemin).value_or(Vemin_);
        Spdmlt_ = reader.readBool(Params::Spdmlt).value_or(Spdmlt_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Dc2cInternalVariables::EFD)]; });
        monitor_->set(Variable::ve, [this]
                      { return y_.getData()[static_cast<size_t>(Dc2cInternalVariables::VE)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Dc2cInternalVariables::VR)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Dc2c: Tr, Ta, Tb, Te, and Tf1 below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Dc2c<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM || Tb_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_  = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Tb_  = std::max(Tb_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);

        // E S(E) = SB qramp(E - SA) through both points; zero when disabled or rejected by verify()
        if (SE1_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E1_;
          SB_ = SE2_ * E2_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE2_ == ZERO<RealT> && E2_ != E1_)
        {
          SA_ = E2_;
          SB_ = SE1_ * E1_ / ((E2_ - E1_) * (E2_ - E1_));
        }
        else if (SE1_ * E1_ > ZERO<RealT> && SE2_ * E2_ > ZERO<RealT> && SE1_ * E1_ != SE2_ * E2_)
        {
          const RealT ratio = std::sqrt(SE2_ * E2_ / (SE1_ * E1_));
          SA_               = (ratio * E1_ - E2_) / (ratio - ONE<RealT>);
          SB_               = SE1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
        }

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
        if (Spdmlt_)
        {
          spd_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dc2c<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Dc2c<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
