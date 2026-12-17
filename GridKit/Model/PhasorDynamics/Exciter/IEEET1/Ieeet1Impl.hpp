/**
 * @file Ieeet1Impl.cpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @author Adam Birchfield (abirchfield@tamu.edu)
 *
 * @brief Definition of a IEEET1 Exciter.
 *
 */

#include <algorithm>
#include <atomic>
#include <format>
#include <iostream>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/PhasorDynamics/Bus/Bus.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1.hpp>
#include <GridKit/Model/PhasorDynamics/Exciter/IEEET1/Ieeet1Data.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNode.hpp>
#include <GridKit/Model/PhasorDynamics/SignalNode/SignalNodeSet.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace PhasorDynamics
  {
    namespace Exciter
    {
      using Log = ::GridKit::Utilities::Logger;

      /**
       * @brief Constructor for IEEET1 Exciter
       *
       * @param data  Data object to store parameters
       */
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::Ieeet1(const ModelDataT& data)
        : monitor_(std::make_unique<MonitorT>(data))
      {
        if (!data.initial_values.empty())
        {
          setInitialValues(data);
        }
        // Parse data struct into model
        this->initModelParams(data);

        initializeMonitor();

        // 9 Internal Variables
        size_ = 9;
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
      {
        using InitialValue = typename ModelDataT::InitialValues;
        const Model::InitialValueReader initial_values(data, "Ieeet1");

        this->has_initial_values_ = false;
        efd_                      = initial_values.requireReal(InitialValue::efd);
        speed_                    = initial_values.requireReal(InitialValue::speed);
        vs_                       = initial_values.requireReal(InitialValue::vs);
        vuel_                     = initial_values.requireReal(InitialValue::vuel);
        voel_                     = initial_values.requireReal(InitialValue::voel);
        vref_                     = initial_values.requireReal(InitialValue::vref);
        this->has_initial_values_ = true;
      }

      /**
       * @brief Destructor for IEEET1 Exciter
       */
      template <typename scalar_type, typename index_type>
      Ieeet1<scalar_type, index_type>::~Ieeet1()
      {
      }

      /**
       * @brief Set the component ID
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setGridKitComponentID(IdxT component_id)
      {
        gridkit_component_id_ = component_id;
        return 0;
      }

      /**
       * @brief Allocate memory for model
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::allocate()
      {
        if (!allocated_)
        {
          this->allocateVectors(size_);
        }
        auto size = static_cast<size_t>(size_); // avoid compiler warnings

        tag_.resize(size);

        variable_indices_.resize(size);
        residual_indices_.resize(size);

        // Default variable and residual index mapping to local index
        for (IdxT j = 0; j < size_; ++j)
        {
          this->setVariableIndex(j, j);
          this->setResidualIndex(j, j);
        }

        // Resize bus data
        wb_.resize(2);

        // Resize signal variable data
        const auto signal_size = Utilities::enum_size<Ieeet1ExternalVariables>();
        ws_.resize(static_cast<IdxT>(signal_size));
        ws_.setToZero();
        ws_indices_.assign(signal_size, INVALID_INDEX<IdxT>);

        // Set output signals
        if (auto efd_port = ports_.out.template get<Ieeet1SignalOutputs::efd>())
        {
          efd_port.link(&y_.getData()[7], &(this->getVariableIndex(7)));
        }

        allocated_ = true;
        return 0;
      }

      /**
       * @brief Verify parameter values and attached signal links
       */
      template <typename scalar_type, typename index_type>
      Model::ConfigurationChecks Ieeet1<scalar_type, index_type>::verify() const
      {
        Model::ConfigurationChecks checks("Ieeet1");

        bus_ports_.verify(checks);

        checks.check(Ka_ > ZERO<RealT>, "Ka must be positive");
        checks.check(Vrmin_ <= Vrmax_, "Vrmin must be less than or equal to Vrmax");
        checks.check(Ispdlim_ == ZERO<RealT> || Ispdlim_ == ONE<RealT>,
                     "Ispdlim must be 0 or 1");

        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (!saturation_disabled)
        {
          checks.check(E1_ > ZERO<RealT>, "E1 must be positive when saturation is enabled");
          checks.check(E2_ > ZERO<RealT>, "E2 must be positive when saturation is enabled");
          checks.check(Se1_ >= ZERO<RealT>, "Se1 must be non-negative when saturation is enabled");
          checks.check(Se2_ >= ZERO<RealT>, "Se2 must be non-negative when saturation is enabled");

          const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
          checks.check(sat_ordered, "E1/E2 and Se1/Se2 must be ordered consistently");
        }

        auto check_attached_signal =
            [&]<Ieeet1SignalInputs input>(const char* name)
        {
          auto port = ports_.in.template get<input>();
          if (port.connected() && !port.linked())
          {
            checks.fail(std::format("{} signal attached with no linked source", name));
          }
        };

        check_attached_signal.template operator()<Ieeet1SignalInputs::speed>("speed");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vref>("vref");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vs>("vs");
        check_attached_signal.template operator()<Ieeet1SignalInputs::vuel>("vuel");
        check_attached_signal.template operator()<Ieeet1SignalInputs::voel>("voel");

        return checks;
      }

      /// Solve the internal steady state at the supplied boundary values.
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::initialize()
      {
        if (!this->allocated_ || !this->verifyAndLog())
        {
          return 1;
        }
        if (!this->has_initial_values_)
        {
          Log::error() << "Ieeet1: missing initial values\n";
          return 1;
        }

        const auto    bus  = bus_ports_.template get<ModelDataT::Buses::bus>();
        const ScalarT vr   = bus->initialVr();
        const ScalarT vi   = bus->initialVi();
        const ScalarT wb[] = {vr, vi};
        using External     = Ieeet1ExternalVariables;
        ScalarT ws[Utilities::enum_size<External>()]{};
        ws[static_cast<size_t>(External::OMEGA)] = speed_;
        ws[static_cast<size_t>(External::VREAL)] = vr;
        ws[static_cast<size_t>(External::VIMAG)] = vi;
        ws[static_cast<size_t>(External::VREF)]  = vref_;
        ws[static_cast<size_t>(External::VS)]    = vs_;
        ws[static_cast<size_t>(External::VUEL)]  = vuel_;
        ws[static_cast<size_t>(External::VOEL)]  = voel_;

        uel_on_ = ports_.in.template get<Ieeet1SignalInputs::vuel>().connected() || vuel_ != ZERO<RealT> ? ONE<RealT> : ZERO<RealT>;
        oel_on_ = ports_.in.template get<Ieeet1SignalInputs::voel>().connected() || voel_ != ZERO<RealT> ? ONE<RealT> : ZERO<RealT>;

        const ScalarT ec = std::sqrt(vr * vr + vi * vi);

        const RealT multiplier = ONE<RealT> + speed_ * Ispdlim_;
        if (!(ec > ZERO<RealT>) || !(multiplier > ZERO<RealT>) )
        {
          Log::error() << "Ieeet1: invalid voltage or speed multiplier\n";
          return 1;
        }
        const RealT efdp       = efd_ / multiplier;
        const RealT saturation = SB_ * Math::qramp(efdp - SA_);
        if (Ke_ == ZERO<RealT> && efdp == ZERO<RealT>)
        {
          Log::error() << "Ieeet1: automatic Ke requires nonzero field voltage\n";
          return 1;
        }
        Ke_eff_               = Ke_ == ZERO<RealT> ? (Vrmax_ / RealT{10} - saturation) / efdp : Ke_;
        const RealT regulator = regulatorVoltage(efdp);
        if (!std::isfinite(regulator) || regulator < Vrmin_ || regulator > Vrmax_)
        {
          Log::error() << "Ieeet1: regulator voltage outside [Vrmin, Vrmax]\n";
          return 1;
        }

        const RealT vfx = (Kf_ / Tf_) * efdp;
        using Internal  = Ieeet1InternalVariables;
        ScalarT y[Utilities::enum_size<Internal>()]{};
        y[static_cast<size_t>(Internal::VTS)]  = ec;
        y[static_cast<size_t>(Internal::VR)]   = regulator;
        y[static_cast<size_t>(Internal::EFDP)] = efdp;
        y[static_cast<size_t>(Internal::VFX)]  = vfx;
        y[static_cast<size_t>(Internal::VTR)]  = regulator / Ka_;
        y[static_cast<size_t>(Internal::VF)]   = 0;
        y[static_cast<size_t>(Internal::VE)]   = saturation;
        y[static_cast<size_t>(Internal::EFD)]  = efd_;
        y[static_cast<size_t>(Internal::KSAT)] = saturation;

        return this->finishInitialization(*this, y, wb, ws);
      }

      template <typename scalar_type, typename index_type>
      auto Ieeet1<scalar_type, index_type>::regulatorVoltage(RealT field) const -> RealT
      {
        return Ke_ == ZERO<RealT> ? Vrmax_ / RealT{10} : Ke_ * field + SB_ * Math::qramp(field - SA_);
      }

      template <typename scalar_type, typename index_type>
      template <class State>
      void Ieeet1<scalar_type, index_type>::steadyState(State& state) const
      {
        using V             = typename ModelDataT::InitialValues;
        const auto [vr, vi] = state.voltage();
        state.defaultInput(V::vs, 0.0);
        state.defaultInput(V::vuel, 0.0);
        state.defaultInput(V::speed, 0.0);
        state.defaultInput(V::voel, 0.0);
        const auto reference = [this](double vref, double vr, double vi, double efd, double speed, double vs, double vuel, double voel)
        {
          const auto field = efd / (1.0 + Ispdlim_ * speed);
          return vref + vs + vuel + voel - std::sqrt(vr * vr + vi * vi) - regulatorVoltage(field) / Ka_;
        };
        state.add("reference", reference, V::vref, vr, vi, V::efd, V::speed, V::vs, V::vuel, V::voel);
      }

      /**
       * @brief  Identify differential variables.
       *
       * @return int 0
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::tagDifferentiable()
      {
        tag_[0] = true;  // y0 - vts  - Sensed term volt
        tag_[1] = true;  // y1 - vr   - Voltage reg
        tag_[2] = true;  // y2 - efdp - Efd pre mult
        tag_[3] = true;  // y3 - vfx  - Exciter feedback
        tag_[4] = false; // y4 - vtr  - Term Volt Err
        tag_[5] = false; // y5 - vf   - Feedback volt
        tag_[6] = false; // y6 - ve   - Excit. Cntrl Volt
        tag_[7] = false; // y7 - efd  - Efd
        tag_[8] = false; // y8 - ksat - Saturation

        return 0;
      }

      /**
       * @brief Compute the absolute tolerance for each variable in the model
       *
       * @param rel_tol The relative tolerance which can be used to pick the
       *        absolute tolerance.
       * @tparam scalar_type Scalar data type
       * @tparam index_type Index data type
       * @return int 0 if successful, non-zero otherwise.
       *
       * This represents a "noise" level close to zero for which pure relative
       * error cannot be used.
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
      {
        abs_tol_.setToConst(static_cast<ScalarT>(rel_tol));
        return 0;
      }

      /**
       * @brief Internal Residual
       *
       */
      template <typename scalar_type, typename index_type>
      __attribute__((always_inline)) inline int Ieeet1<scalar_type, index_type>::evaluateInternalResidual(
          const ScalarT* y,
          const ScalarT* yp,
          const ScalarT* wb,
          const ScalarT* ws,
          ScalarT*       f)
      {
        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        // Read bus voltage components
        ScalarT vreal = wb[0];
        ScalarT vimag = wb[1];
        ScalarT Ec    = std::sqrt(vreal * vreal + vimag * vimag);

        // Read Internal Variables
        ScalarT vts  = y[0]; // y0 - Sensed term volt
        ScalarT vr   = y[1]; // y1 - Voltage reg
        ScalarT efdp = y[2]; // y2 - Efd pre mult
        ScalarT vfx  = y[3]; // y3 - Exciter feedback
        ScalarT vtr  = y[4]; // y4 - Term Volt Err
        ScalarT vf   = y[5]; // y5 - Feedback volt
        ScalarT ve   = y[6]; // y6 - Excit. Cntrl Volt
        ScalarT efd  = y[7]; // y7 - Efd
        ScalarT ksat = y[8]; // y8 - Saturation

        // Read Internal Derivatives
        ScalarT vts_dot  = yp[0];
        ScalarT vr_dot   = yp[1];
        ScalarT efdp_dot = yp[2];
        ScalarT vfx_dot  = yp[3];

        // Set signal variable aliases
        ScalarT omega = ws[OMEGA];
        ScalarT vref  = ws[VREF];
        ScalarT vs    = ws[VS];
        ScalarT vuel  = ws[VUEL];
        ScalarT voel  = ws[VOEL];

        // The 'pre-limit' derivative of Vr.
        ScalarT func = (-vr + Ka_ * vtr) / Ta_;

        // Internal Differential Equations
        f[0] = -vts_dot + (Ec - vts) / Tr_;
        f[1] = -vr_dot + Math::antiwindup(vr, func, Vrmin_, Vrmax_);
        f[2] = -efdp_dot + (vr - ve - Ke_eff_ * efdp) / Te_;
        f[3] = -vfx_dot + vf / Tf_;

        // Internal Algebraic Equations
        f[4] = -vts + vref + vs + uel_on_ * vuel + oel_on_ * voel - vtr - vf;
        f[5] = -Tf_ * (vf + vfx) + Kf_ * efdp;
        f[6] = -ve + ksat;
        f[7] = -efd + efdp + omega * efdp * Ispdlim_;
        f[8] = -ksat + SB_ * Math::qramp(efdp - SA_);

        return 0;
      }

      /**
       * @brief Set the system variable indices of the connected signal inputs
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::setSignalIndices()
      {
        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        std::fill(ws_indices_.begin(), ws_indices_.end(), INVALID_INDEX<IdxT>);
        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          ws_indices_[OMEGA] = speed_port.signalVariableIndex();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          ws_indices_[VREF] = vref_port.signalVariableIndex();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          ws_indices_[VS] = vs_port.signalVariableIndex();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          ws_indices_[VUEL] = vuel_port.signalVariableIndex();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          ws_indices_[VOEL] = voel_port.signalVariableIndex();
        }

        return 0;
      }

      /**
       * @brief Residual evaluation
       *
       */
      template <typename scalar_type, typename index_type>
      int Ieeet1<scalar_type, index_type>::evaluateResidual()
      {
        const auto OMEGA = static_cast<size_t>(Ieeet1ExternalVariables::OMEGA);
        const auto VREF  = static_cast<size_t>(Ieeet1ExternalVariables::VREF);
        const auto VS    = static_cast<size_t>(Ieeet1ExternalVariables::VS);
        const auto VUEL  = static_cast<size_t>(Ieeet1ExternalVariables::VUEL);
        const auto VOEL  = static_cast<size_t>(Ieeet1ExternalVariables::VOEL);

        auto* ws = ws_.getData();

        // Connected signals override the supplied values during simulation.
        ws[OMEGA] = speed_;
        ws[VREF]  = vref_;
        ws[VS]    = vs_;
        ws[VUEL]  = vuel_;
        ws[VOEL]  = voel_;

        if (auto speed_port = ports_.in.template get<Ieeet1SignalInputs::speed>())
        {
          ws[OMEGA] = speed_port.readSignal();
        }
        if (auto vref_port = ports_.in.template get<Ieeet1SignalInputs::vref>())
        {
          ws[VREF] = vref_port.readSignal();
        }
        if (auto vs_port = ports_.in.template get<Ieeet1SignalInputs::vs>())
        {
          ws[VS] = vs_port.readSignal();
        }
        if (auto vuel_port = ports_.in.template get<Ieeet1SignalInputs::vuel>())
        {
          ws[VUEL] = vuel_port.readSignal();
        }
        if (auto voel_port = ports_.in.template get<Ieeet1SignalInputs::voel>())
        {
          ws[VOEL] = voel_port.readSignal();
        }

        // Bus voltages
        auto* wb  = wb_.getData();
        auto  bus = bus_ports_.template get<ModelDataT::Buses::bus>();
        wb[0]     = bus->Vr();
        wb[1]     = bus->Vi();

        // Residual evaluation
        const auto* y  = y_.getData();
        const auto* yp = yp_.getData();
        auto*       f  = f_.getData();
        evaluateInternalResidual(y, yp, wb, ws, f);

        f_.setDataUpdated();

        return 0;
      }

      /**
       * @brief Initialization Exciter Parameters from data structure
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initModelParams(const ModelDataT& data)
      {
        using Parameter = typename ModelDataT::Parameters;

        const Model::ParameterReader reader(data, "Ieeet1");

        Tr_      = reader.readNonNegative(Parameter::Tr).value_or(Tr_);
        Ka_      = reader.readReal(Parameter::Ka).value_or(Ka_);
        Ta_      = reader.readNonNegative(Parameter::Ta).value_or(Ta_);
        Ke_      = reader.readReal(Parameter::Ke).value_or(Ke_);
        Te_      = reader.readNonNegative(Parameter::Te).value_or(Te_);
        Kf_      = reader.readReal(Parameter::Kf).value_or(Kf_);
        Tf_      = reader.readNonNegative(Parameter::Tf).value_or(Tf_);
        Vrmin_   = reader.readReal(Parameter::Vrmin).value_or(Vrmin_);
        Vrmax_   = reader.readReal(Parameter::Vrmax).value_or(Vrmax_);
        E1_      = reader.readReal(Parameter::E1).value_or(E1_);
        E2_      = reader.readReal(Parameter::E2).value_or(E2_);
        Se1_     = reader.readReal(Parameter::Se1).value_or(Se1_);
        Se2_     = reader.readReal(Parameter::Se2).value_or(Se2_);
        Ispdlim_ = reader.readReal(Parameter::Ispdlim).value_or(Ispdlim_);

        setDerivedParameters();
      }

      /**
       * @brief Static method to log time constant warnings
       *
       * @note Guarded by a static std::atomic<bool> flag so the warning is
       *       printed at most once per model type.
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::logTimeConstantWarning()
      {
        Log::warning() << "Ieeet1: Tr, Ta, Te, and Tf below "
                       << TIME_CONSTANT_MINIMUM
                       << " s are raised to that floor\n";
      }

      /**
       * @brief Resolve the parameter-derived constants
       */
      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::setDerivedParameters()
      {
        if (Tr_ < TIME_CONSTANT_MINIMUM || Ta_ < TIME_CONSTANT_MINIMUM
            || Te_ < TIME_CONSTANT_MINIMUM || Tf_ < TIME_CONSTANT_MINIMUM)
        {
          static std::atomic<bool> time_constant_warning_flag_{false};
          if (!time_constant_warning_flag_.exchange(true))
          {
            logTimeConstantWarning();
          }
        }

        Tr_ = std::max(Tr_, TIME_CONSTANT_MINIMUM);
        Ta_ = std::max(Ta_, TIME_CONSTANT_MINIMUM);
        Te_ = std::max(Te_, TIME_CONSTANT_MINIMUM);
        Tf_ = std::max(Tf_, TIME_CONSTANT_MINIMUM);

        SA_ = ZERO<RealT>;
        SB_ = ZERO<RealT>;

        const bool saturation_disabled =
            Se1_ == ZERO<RealT> && Se2_ == ZERO<RealT>;

        if (saturation_disabled)
        {
          return;
        }

        const bool sat_ordered = (E2_ > E1_ && Se2_ > Se1_) || (E2_ < E1_ && Se2_ < Se1_);
        if (E1_ <= ZERO<RealT> || E2_ <= ZERO<RealT>
            || Se1_ < ZERO<RealT> || Se2_ < ZERO<RealT>
            || !sat_ordered)
        {
          return;
        }

        if (Se1_ == ZERO<RealT>)
        {
          const RealT dE = E2_ - E1_;
          SA_            = E1_;
          SB_            = Se2_ * E2_ / (dE * dE);
          return;
        }

        if (Se2_ == ZERO<RealT>)
        {
          const RealT dE = E1_ - E2_;
          SA_            = E2_;
          SB_            = Se1_ * E1_ / (dE * dE);
          return;
        }

        const RealT C = std::sqrt(Se2_ * E2_ / (Se1_ * E1_));

        // Solution 1 (Aligned with PW)
        SA_ = (C * E1_ - E2_) / (C - ONE<RealT>);
        SB_ = Se1_ * E1_ / ((E1_ - SA_) * (E1_ - SA_));
      }

      template <typename scalar_type, typename index_type>
      const Model::VariableMonitorBase* Ieeet1<scalar_type, index_type>::getMonitor() const
      {
        return monitor_.get();
      }

      template <typename scalar_type, typename index_type>
      void Ieeet1<scalar_type, index_type>::initializeMonitor()
      {
        using Variable = ModelDataT::MonitorableVariables;
        monitor_->set(Variable::efd, [this]
                      { return y_.getData()[7]; });
        monitor_->set(Variable::ksat, [this]
                      { return SB_ * Math::qramp(y_.getData()[2] - SA_); });
      }
    } // namespace Exciter
  } // namespace PhasorDynamics
} // namespace GridKit
