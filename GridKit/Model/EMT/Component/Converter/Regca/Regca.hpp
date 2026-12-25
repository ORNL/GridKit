/**
 * @file Regca.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT renewable energy generator/converter model.
 */

#pragma once

#include <array>
#include <cstddef>
#include <numbers>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/Regca/RegcaData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Regca`
    enum class RegcaInternalVariables : size_t
    {
      il, ///< Recovering active-current ceiling on the system base [p.u.]
      ip, ///< Active current on the system base [p.u.]
      iq, ///< Reactive current on the system base [p.u.]
      i,  ///< Currents into the bus, size 3 [A]
    };

    /// Converter as a current source that follows limited current orders
    template <typename scalar_type, typename index_type>
    class Regca final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = RegcaData<RealT, IdxT>;
      using InternalVariablesT    = RegcaInternalVariables;
      using BusesT                = RegcaBuses;
      using SignalInputsT         = RegcaSignalInputs;
      using SignalOutputsT        = RegcaSignalOutputs;
      using MonitorableVariablesT = RegcaMonitorableVariables;

      static constexpr const auto&      MANIFEST   = REGCA_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i};

      static constexpr size_t PHASES{ModelDataT::PHASES};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{1, 1, 1, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1, 1, 1, 1};

      explicit Regca(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      RealT               vt_{ZERO<RealT>};
      RealT               theta_{ZERO<RealT>};
      InitialValue<RealT> i_;

      // Local indices of the internal variables, in RegcaInternalVariables order
      static constexpr IdxT IL = static_cast<IdxT>(InternalVariablesT::il);
      static constexpr IdxT IP = static_cast<IdxT>(InternalVariablesT::ip);
      static constexpr IdxT IQ = static_cast<IdxT>(InternalVariablesT::iq);
      static constexpr IdxT I  = static_cast<IdxT>(InternalVariablesT::i);

      // Offsets of the external values: bus `bus`, then the signal inputs in RegcaSignalInputs order
      static constexpr IdxT BUS    = 0;
      static constexpr IdxT VT     = BUS + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::bus)];
      static constexpr IdxT THETA  = VT + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::vt)];
      static constexpr IdxT IP_CMD = THETA + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::theta)];
      static constexpr IdxT IQ_CMD = IP_CMD + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::ipcmd)];

      /// Angle of each phase from the angle of the terminal voltage [rad]
      static constexpr std::array<RealT, PHASES> GAMMA{ZERO<RealT>,
                                                       -TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>,
                                                       TWO<RealT>*  std::numbers::pi_v<RealT> / THREE<RealT>};

      RealT V_{ZERO<RealT>};      ///< Rated line-to-line RMS voltage [V]
      RealT mva_{ZERO<RealT>};    ///< Three-phase rating [MVA]
      RealT Tg_{ZERO<RealT>};     ///< Time constant of the currents [s]
      RealT TM_{ZERO<RealT>};     ///< Time constant of the current ceiling [s]
      RealT Rqmax_{ZERO<RealT>};  ///< Upper rate limit of the reactive current, none when zero [p.u./s]
      RealT Rqmin_{ZERO<RealT>};  ///< Lower rate limit of the reactive current, none when zero [p.u./s]
      RealT Rpmax_{ZERO<RealT>};  ///< Maximum recovery rate of the ceiling [p.u./s]
      RealT IL1_{ZERO<RealT>};    ///< Full ceiling target [p.u.]
      RealT VL0_{ZERO<RealT>};    ///< Voltage at which the ceiling target is zero [p.u.]
      RealT VL1_{ZERO<RealT>};    ///< Voltage at which the ceiling target is full [p.u.]
      RealT VA0_{ZERO<RealT>};    ///< Voltage at which no current is available [p.u.]
      RealT VA1_{ZERO<RealT>};    ///< Voltage at which the whole ceiling is available [p.u.]
      RealT Vhvmax_{ZERO<RealT>}; ///< Voltage above which reactive current is absorbed [p.u.]
      RealT Khv_{ZERO<RealT>};    ///< Gain of the voltage response [p.u.]
      RealT Qmin_{ZERO<RealT>};   ///< Lower bound of the reduced order [p.u.]

      RealT rq_max_on_{ZERO<RealT>}; ///< One with an upper rate limit of the reactive current
      RealT rq_min_on_{ZERO<RealT>}; ///< One with a lower rate limit of the reactive current
    };
  } // namespace EMT
} // namespace GridKit
