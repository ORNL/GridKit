/**
 * @file MmcAverage.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of the average model of an EMT modular multilevel converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <numbers>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverageData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `MmcAverage`
    enum class MmcAverageInternalVariables : size_t
    {
      i,   ///< Phase currents into the bus, size 3 [A]
      idc, ///< Current that the positive rail supplies [A]
      idq, ///< Phase currents, d then q, size 2 [A]
      vdq, ///< Bus voltages, d then q, size 2 [V]
    };

    /// Modular multilevel converter with constant cell voltages
    template <typename scalar_type, typename index_type>
    class MmcAverage final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

    public:
      using ModelDataT            = MmcAverageData<RealT, IdxT>;
      using InternalVariablesT    = MmcAverageInternalVariables;
      using BusesT                = MmcAverageBuses;
      using SignalInputsT         = MmcAverageSignalInputs;
      using SignalOutputsT        = MmcAverageSignalOutputs;
      using MonitorableVariablesT = MmcAverageMonitorableVariables;

      static constexpr const auto&      MANIFEST   = MMCAVERAGE_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i, InternalVariablesT::idq, InternalVariablesT::vdq};

      static constexpr size_t PHASES{ModelDataT::PHASES};

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{PHASES, 1, 2, 2};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{PHASES, 1, 1};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{1, 2, 1, 1};

      explicit MmcAverage(const ModelDataT& data);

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

      template <typename T>
      [[gnu::always_inline]] void legVoltages(T theta, const T* mdq, T* e) const;

      template <typename T>
      [[gnu::always_inline]] T legPower(const T* i, const T* e, T vdc) const;

      RealT                theta_{ZERO<RealT>};
      std::array<RealT, 2> mdq_{};
      RealT                ppv_{ZERO<RealT>};
      RealT                pess_{ZERO<RealT>};
      InitialValue<RealT>  i_;

      // Local indices of the internal variables, in MmcAverageInternalVariables order
      static constexpr IdxT I   = 0;
      static constexpr IdxT IDC = I + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::i)];
      static constexpr IdxT ID  = IDC + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::idc)];
      static constexpr IdxT IQ  = ID + 1;
      static constexpr IdxT VD  = ID + NUM_INTERNAL_VARIABLES[static_cast<size_t>(InternalVariablesT::idq)];
      static constexpr IdxT VQ  = VD + 1;

      // Offsets of the external values: the buses, then the signal inputs in MmcAverageSignalInputs order
      static constexpr IdxT BUS   = 0;
      static constexpr IdxT VPOS  = BUS + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::bus)];
      static constexpr IdxT VNEG  = VPOS + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::vpos)];
      static constexpr IdxT THETA = VNEG + NUM_BUS_VARIABLES[static_cast<size_t>(BusesT::vneg)];
      static constexpr IdxT MDQ   = THETA + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::theta)];
      static constexpr IdxT PPV   = MDQ + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::mdq)];
      static constexpr IdxT PESS  = PPV + NUM_INPUT_VARIABLES[static_cast<size_t>(SignalInputsT::ppv)];

      /// Angle of each leg from the d axis at `theta` zero [rad]
      static constexpr std::array<RealT, PHASES> GAMMA{ZERO<RealT>,
                                                       -TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>,
                                                       TWO<RealT>*  std::numbers::pi_v<RealT> / THREE<RealT>};

      RealT Varm_{ZERO<RealT>}; ///< Sum of the cell voltages of an arm [V]
      RealT R_{ZERO<RealT>};    ///< Resistance of a phase, with the two arms in parallel [ohm]
      RealT L_{ZERO<RealT>};    ///< Inductance of a phase, with the two arms in parallel [H]
    };
  } // namespace EMT
} // namespace GridKit
