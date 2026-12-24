/**
 * @file Ieet1bImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of the IEET1B exciter model.
 */

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <format>
#include <limits>

#include <GridKit/Model/ConfigurationChecks.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/BusBase.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1b.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEET1B/Ieet1bData.hpp>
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
       * @brief Construct a IEET1B exciter from model data
       *
       * @param[in] data Parameters and monitored-variable selections.
       */
      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::Ieet1b(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        initializeParameters(data);
        initializeMonitor();
        size_ = static_cast<IdxT>(Utilities::enum_size<Ieet1bInternalVariables>());
      }

      template <typename scalar_type, typename index_type>
      Ieet1b<scalar_type, index_type>::~Ieet1b()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate the model vectors and link the output signals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::allocate()
      {
        const auto EFD = static_cast<size_t>(Ieet1bInternalVariables::EFD);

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

        const auto signal_size = Utilities::enum_size<Ieet1bExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        auto* y = y_.getData();

        if (auto port = ports_.out.template get<Ieet1bSignalOutputs::efd>())
        {
          port.link(&y[EFD], &(this->getVariableIndex(static_cast<IdxT>(EFD))));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Validate the IEET1B configuration
       *
       * Operating-point feasibility is checked by initialize().
       *
       * @return The configuration checks; passed() when valid.
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieet1b<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieet1b");

        bus_ports_.verify(checks);

        checks.check(va_component_base_ > ZERO<RealT>, "mva must be positive");
        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ < Vrmax_, "Vrmin must be less than Vrmax");
        checks.check(Vsmin_ < ZERO<RealT> && Vsmax_ > ZERO<RealT>, "Vsmin must be negative and Vsmax positive");
        checks.check(Switch_ == static_cast<IdxT>(0) || Switch_ == static_cast<IdxT>(1), "Switch must be 0 or 1");
        checks.check(Xe_ == ZERO<RealT> || (ports_.in.template get<Ieet1bSignalInputs::ir>().connected() && ports_.in.template get<Ieet1bSignalInputs::ii>().connected()), "ir and ii signals are required when Xe is nonzero");

        const bool sb_disabled = SE1_ == ZERO<RealT> && SE2_ == ZERO<RealT>;
        const bool sb_ordered  = (E2_ > E1_ && SE2_ > SE1_) || (E2_ < E1_ && SE2_ < SE1_);
        checks.check(SE1_ >= ZERO<RealT> && SE2_ >= ZERO<RealT>, "SE1 and SE2 must be non-negative");
        checks.check(sb_disabled || (E1_ > ZERO<RealT> && E2_ > ZERO<RealT> && sb_ordered), "E1/E2 must be positive and ordered consistently with SE1/SE2");
        checks.check(ports_.out.template get<Ieet1bSignalOutputs::efd>().connected(), "efd output signal must be assigned");

        auto check_attached_signal = [&]<Ieet1bSignalInputs variable>(const char* name)
        {
          if (ports_.in.template get<variable>().connected() && !ports_.in.template get<variable>().linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieet1bSignalInputs::ir>("ir");
        check_attached_signal.template operator()<Ieet1bSignalInputs::ii>("ii");
        check_attached_signal.template operator()<Ieet1bSignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieet1bSignalInputs::bias>("bias");
        check_attached_signal.template operator()<Ieet1bSignalInputs::vs>("vs");

        return checks;
      }

      /**
       * @brief Initialize the steady state from the seeded output
       *
       * @return Zero on success; nonzero when the configuration or operating point is rejected.
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::initialize()
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1bInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1bInternalVariables::VFE);

        bool ret = this->verifyAndLog();
        if (!ret)
        {
          Log::error() << "Ieet1b: cannot initialize with invalid configuration\n";
          return 1;
        }

        auto* y = y_.getData();

        const RealT efd = static_cast<RealT>(y[EFD]);
        const RealT ec  = static_cast<RealT>(std::sqrt(Vr() * Vr() + Vi() * Vi()));

        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ir>())
        {
          ir_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ii>())
        {
          ii_set_ = static_cast<RealT>(port.readSignal());
        }

        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vs>())
        {
          vs_set_ = static_cast<RealT>(port.readSignal());
        }

        const RealT ir = this->toComponentBase(static_cast<RealT>(ir_set_));
        const RealT ii = this->toComponentBase(static_cast<RealT>(ii_set_));
        const RealT vs = static_cast<RealT>(vs_set_);

        ret = std::isfinite(efd) && std::isfinite(ec) && std::isfinite(ir) && std::isfinite(ii) && std::isfinite(vs);
        if (!ret)
        {
          Log::error() << "Ieet1b: initial values must be finite\n";
          return 1;
        }

        ret = ec > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieet1b: initial bus voltage must be nonzero\n";
          return 1;
        }

        const RealT imag = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());

        ret = Ke_ != ZERO<RealT> || efd > ZERO<RealT>;
        if (!ret)
        {
          Log::error() << "Ieet1b: initial field voltage must be positive when Ke is zero\n";
          return 1;
        }

        const RealT saturation = SB_ * Math::qramp(efd - SA_);
        Keff_                  = Ke_;
        if (Ke_ == ZERO<RealT>)
        {
          Keff_ = (Vrmax_ / static_cast<RealT>(10.0) - saturation) / efd;
        }
        const RealT vfe = Keff_ * efd + saturation;
        const RealT vr  = vfe;

        ret = vr >= Vrmin_ && vr <= Vrmax_;
        if (!ret)
        {
          Log::error() << "Ieet1b: initial voltage-regulator output is outside the limits\n";
          return 1;
        }

        const RealT vreg = vr;
        const RealT xf   = efd + (ONE<RealT> - sw_on_) * (vreg - efd);
        const RealT ev   = ZERO<RealT>;
        const RealT vt   = ec + Xe_ * imag;

        y[VT]   = vt;
        y[VR]   = vr;
        y[VREG] = vreg;
        y[XF]   = xf;
        y[EV]   = ev;
        y[VFE]  = vfe;

        vref_set_ = inverseClamp(ev, Vsmin_, Vsmax_) + vt;
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vref>())
        {
          port.writeValue(vref_set_);
        }
        bias_set_ = vr / Ka_ - vs;
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::bias>())
        {
          port.writeValue(bias_set_);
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
      int Ieet1b<scalar_type, index_type>::tagDifferentiable()
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);

        std::fill(tag_.begin(), tag_.end(), false);
        tag_[EFD]  = true;
        tag_[VT]   = true;
        tag_[VR]   = true;
        tag_[VREG] = true;
        tag_[XF]   = true;
        return 0;
      }

      /**
       * @brief Set every absolute tolerance to the solver relative tolerance
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::setSignalIndices()
      {
        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ir>())
        {
          ws_indices_[IR] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ii>())
        {
          ws_indices_[II] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vref>())
        {
          ws_indices_[VREF] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::bias>())
        {
          ws_indices_[BIAS] = port.signalVariableIndex();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vs>())
        {
          ws_indices_[VS] = port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Refresh the interface values and evaluate the residuals
       */
      template <typename scalar_type, typename index_type>
      int Ieet1b<scalar_type, index_type>::evaluateResidual()
      {
        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        auto* ws = ws_.getData();

        ws[IR]   = ir_set_;
        ws[II]   = ii_set_;
        ws[VREF] = vref_set_;
        ws[BIAS] = bias_set_;
        ws[VS]   = vs_set_;

        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ir>())
        {
          ws[IR] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::ii>())
        {
          ws[II] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vref>())
        {
          ws[VREF] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::bias>())
        {
          ws[BIAS] = port.readSignal();
        }
        if (auto port = ports_.in.template get<Ieet1bSignalInputs::vs>())
        {
          ws[VS] = port.readSignal();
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
      const Model::VariableMonitorBase* Ieet1b<scalar_type, index_type>::getMonitor() const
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
      __attribute__((always_inline)) inline int Ieet1b<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto EFD  = static_cast<size_t>(Ieet1bInternalVariables::EFD);
        const auto VT   = static_cast<size_t>(Ieet1bInternalVariables::VT);
        const auto VR   = static_cast<size_t>(Ieet1bInternalVariables::VR);
        const auto VREG = static_cast<size_t>(Ieet1bInternalVariables::VREG);
        const auto XF   = static_cast<size_t>(Ieet1bInternalVariables::XF);
        const auto EV   = static_cast<size_t>(Ieet1bInternalVariables::EV);
        const auto VFE  = static_cast<size_t>(Ieet1bInternalVariables::VFE);

        const auto IR   = static_cast<size_t>(Ieet1bExternalVariables::IR);
        const auto II   = static_cast<size_t>(Ieet1bExternalVariables::II);
        const auto VREF = static_cast<size_t>(Ieet1bExternalVariables::VREF);
        const auto BIAS = static_cast<size_t>(Ieet1bExternalVariables::BIAS);
        const auto VS   = static_cast<size_t>(Ieet1bExternalVariables::VS);

        const ScalarT efd  = y[EFD];
        const ScalarT vt   = y[VT];
        const ScalarT vr   = y[VR];
        const ScalarT vreg = y[VREG];
        const ScalarT xf   = y[XF];
        const ScalarT ev   = y[EV];
        const ScalarT vfe  = y[VFE];

        const ScalarT efd_dot  = yp[EFD];
        const ScalarT vt_dot   = yp[VT];
        const ScalarT vr_dot   = yp[VR];
        const ScalarT vreg_dot = yp[VREG];
        const ScalarT xf_dot   = yp[XF];

        const ScalarT ir   = this->toComponentBase(ws[IR]);
        const ScalarT ii   = this->toComponentBase(ws[II]);
        const ScalarT vref = ws[VREF];
        const ScalarT bias = ws[BIAS];
        const ScalarT vs   = ws[VS];

        const ScalarT ec = std::sqrt(wb[0] * wb[0] + wb[1] * wb[1]);

        const ScalarT imag   = std::sqrt(ir * ir + ii * ii + std::numeric_limits<RealT>::epsilon());
        const ScalarT source = vreg + sw_on_ * (efd - vreg);
        const ScalarT vf     = KF1_ / Tf1_ * (source - xf);

        f[EFD]  = -efd_dot + (vreg - vfe) / Te_;
        f[VT]   = -vt_dot + (ec + Xe_ * imag - vt) / Tr_;
        f[VR]   = -vr_dot + Math::antiwindup(vr, (Ka_ * (ev + bias + vs - vf) - vr) / Ta1_, Vrmin_, Vrmax_);
        f[VREG] = -vreg_dot + (vr - vreg) / Ta2_;
        f[XF]   = -xf_dot + (source - xf) / Tf1_;
        f[EV]   = -ev + Math::clamp(vref - vt, Vsmin_, Vsmax_);
        f[VFE]  = -vfe + Keff_ * efd + SB_ * Math::qramp(efd - SA_);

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
      typename Ieet1b<scalar_type, index_type>::RealT Ieet1b<scalar_type, index_type>::inverseClamp(RealT value, RealT lower, RealT upper) const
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
      void Ieet1b<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
      {
        using Params = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieet1b");

        mva_    = reader.readReal(Params::mva).value_or(mva_);
        Tr_     = reader.readNonNegative(Params::Tr).value_or(Tr_);
        Vsmax_  = reader.readReal(Params::Vsmax).value_or(Vsmax_);
        Vsmin_  = reader.readReal(Params::Vsmin).value_or(Vsmin_);
        Ka_     = reader.readReal(Params::Ka).value_or(Ka_);
        Ta1_    = reader.readNonNegative(Params::Ta1).value_or(Ta1_);
        Vrmax_  = reader.readReal(Params::Vrmax).value_or(Vrmax_);
        Vrmin_  = reader.readReal(Params::Vrmin).value_or(Vrmin_);
        Ta2_    = reader.readNonNegative(Params::Ta2).value_or(Ta2_);
        KF1_    = reader.readReal(Params::KF1).value_or(KF1_);
        Tf1_    = reader.readNonNegative(Params::Tf1).value_or(Tf1_);
        Ke_     = reader.readReal(Params::Ke).value_or(Ke_);
        Te_     = reader.readNonNegative(Params::Te).value_or(Te_);
        E1_     = reader.readReal(Params::E1).value_or(E1_);
        SE1_    = reader.readReal(Params::SE1).value_or(SE1_);
        E2_     = reader.readReal(Params::E2).value_or(E2_);
        SE2_    = reader.readReal(Params::SE2).value_or(SE2_);
        Switch_ = reader.readInteger(Params::Switch).value_or(Switch_);
        Xe_     = reader.readNonNegative(Params::Xe).value_or(Xe_);

        setDerivedParameters();
      }

      /**
       * @brief Bind the monitorable variables
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = typename ModelDataT::MonitorableVariables;

        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::EFD)]; });
        monitor_->set(Variable::vr, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::VR)]; });
        monitor_->set(Variable::ev, [this]
                      { return y_.getData()[static_cast<size_t>(Ieet1bInternalVariables::EV)]; });
      }

      /**
       * @brief Log the time constant warning
       *
       * @note Printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieet1b: Tr, Ta1, Ta2, Tf1, and Te below " << TIME_CONSTANT_MINIMUM << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieet1b<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta1_ < TIME_CONSTANT_MINIMUM || Ta2_ < TIME_CONSTANT_MINIMUM || Tf1_ < TIME_CONSTANT_MINIMUM || Te_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_  = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta1_ = std::max(Ta1_, TIME_CONSTANT_MINIMUM);
        Ta2_ = std::max(Ta2_, TIME_CONSTANT_MINIMUM);
        Tf1_ = std::max(Tf1_, TIME_CONSTANT_MINIMUM);
        Te_  = std::max(Te_, TIME_CONSTANT_MINIMUM);

        this->setComponentBase(mva_ * static_cast<RealT>(1.0e6));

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

        if (Switch_ == static_cast<IdxT>(1))
        {
          sw_on_ = ONE<RealT>;
        }
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1b<scalar_type, index_type>::Vr()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vr();
      }

      template <typename scalar_type, typename index_type>
      scalar_type& Ieet1b<scalar_type, index_type>::Vi()
      {
        return bus_ports_.template get<ModelDataT::Buses::bus>()->Vi();
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
