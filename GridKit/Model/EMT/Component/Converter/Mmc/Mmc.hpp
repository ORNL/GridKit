/**
 * @file Mmc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT modular multilevel converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <numbers>
#include <span>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Converter/Mmc/MmcData.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `Mmc`. Arms are ordered upper then lower, phase by phase.
    enum class MmcInternalVariables : size_t
    {
      i,    ///< Phase currents into the bus, size 3 [A]
      idc,  ///< Current that the positive rail supplies [A]
      idq,  ///< Phase currents, d then q [A]
      vdq,  ///< Bus voltages, d then q [V]
      n,    ///< Insertion fraction of each arm, size 6
      ic,   ///< Circulating current of each leg, size 3 [A]
      vavg, ///< Mean cell voltage of each arm, size 6 [V]
      ibal, ///< Amplitude of the circulating current that balances the cells of an arm [A]
      vc,   ///< Cell voltages of each arm, photovoltaic, storage, then the others [V]
      vlow, ///< Input voltage of each cell supply [V]
      il,   ///< Inductor current of each cell supply [A]
      xo,   ///< Integral state of the voltage or power control of each cell supply [A]
      xi,   ///< Integral state of the current control of each cell supply [V]
    };

    /// Modular multilevel converter with photovoltaic and storage cells
    template <typename scalar_type, typename index_type>
    class Mmc final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;

    public:
      using ModelDataT            = MmcData<RealT, IdxT>;
      using InternalVariablesT    = MmcInternalVariables;
      using BusesT                = MmcBuses;
      using SignalInputsT         = MmcSignalInputs;
      using SignalOutputsT        = MmcSignalOutputs;
      using MonitorableVariablesT = MmcMonitorableVariables;

      static constexpr const auto&      MANIFEST   = MMC_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i, InternalVariablesT::idq, InternalVariablesT::vdq};

      static constexpr size_t PHASES{ModelDataT::PHASES};
      static constexpr size_t ARMS{2 * PHASES};
      static constexpr size_t AXES{2}; ///< Entries of a signal on the d and q axes

      explicit Mmc(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;

      int allocate() override;
      int evaluateResidual() override;
      int evaluateJacobian() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      /// Source at the input of a cell supply, and the error of its voltage or power control
      template <typename T>
      struct Input
      {
        T source; ///< Current into the input capacitor [A]
        T error;  ///< Error as a current [A]
      };

      template <typename T>
      T armVoltage(size_t arm, const T& current, const T* y, const T* yp, const T* w, T& spread, T* f) const;

      template <typename T>
      Input<T> photovoltaic(const T& v, const T& ppv) const;

      template <typename T>
      Input<T> storage(const T& v, const T& i, const T& pess) const;

      template <typename T>
      T supplyCurrent(IdxT supply, const Input<T>& input, const T& vc, const T* y, const T* yp, T* f) const;

      RealT                   theta_{ZERO<RealT>};
      std::array<RealT, AXES> mdq_{};
      RealT                   ppv_{ZERO<RealT>};
      RealT                   pess_{ZERO<RealT>};
      InitialValue<RealT>     i_;

      // Local indices of the variables whose sizes are fixed, in MmcInternalVariables order
      static constexpr IdxT I    = 0;
      static constexpr IdxT IDC  = I + PHASES;
      static constexpr IdxT ID   = IDC + 1;
      static constexpr IdxT IQ   = ID + 1;
      static constexpr IdxT VD   = ID + AXES;
      static constexpr IdxT VQ   = VD + 1;
      static constexpr IdxT N    = VD + AXES;
      static constexpr IdxT IC   = N + ARMS;
      static constexpr IdxT VAVG = IC + PHASES;
      static constexpr IdxT IBAL = VAVG + ARMS;
      static constexpr IdxT VC   = IBAL + 1;

      // Offsets of the external values: the buses, then the signal inputs in MmcSignalInputs order
      static constexpr IdxT BUS   = 0;
      static constexpr IdxT VPOS  = BUS + PHASES;
      static constexpr IdxT VNEG  = VPOS + 1;
      static constexpr IdxT THETA = VNEG + 1;
      static constexpr IdxT MDQ   = THETA + 1;
      static constexpr IdxT PPV   = MDQ + AXES;
      static constexpr IdxT PESS  = PPV + 1;

      /// Angle of each leg from the d axis at `theta` zero [rad]
      static constexpr std::array<RealT, PHASES> GAMMA{ZERO<RealT>,
                                                       -TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>,
                                                       TWO<RealT>*  std::numbers::pi_v<RealT> / THREE<RealT>};

      static constexpr RealT V_MIN{1.0};         ///< Lowest cell voltage that divides a control order [V]
      static constexpr RealT SIGN_SLOPE{20.0};   ///< Slope of the smooth sign of an arm current in per unit
      static constexpr RealT SPREAD_MIN{1.0e-3}; ///< Rounding of the spread of the cell voltages at zero, over `Vsm`

      static constexpr RealT FOUR{4.0};

      ModelDataT data_;

      IdxT        num_cells_{0};    ///< Cells of an arm
      IdxT        num_pv_{0};       ///< Photovoltaic cells of an arm with their own variables
      IdxT        num_supplies_{0}; ///< Photovoltaic and storage cells of an arm with their own variables
      RealVectorT copies_;          ///< Equal cells that share each set of variables of an arm

      RealT varm_{ZERO<RealT>};      ///< Rated voltage of an arm [V]
      RealT R_{ZERO<RealT>};         ///< Resistance of a phase, with the two arms in parallel [ohm]
      RealT L_{ZERO<RealT>};         ///< Inductance of a phase, with the two arms in parallel [H]
      RealT pv_share_{ZERO<RealT>};  ///< Share of `ppv` of one cell
      RealT ess_share_{ZERO<RealT>}; ///< Share of `pess` of one cell

      IdxT vlow_offset_{0}; ///< First local index of `vlow`
      IdxT il_offset_{0};   ///< First local index of `il`
      IdxT xo_offset_{0};   ///< First local index of `xo`
      IdxT xi_offset_{0};   ///< First local index of `xi`

      Pwm<RealT, IdxT, 1> pwm_; ///< Pulse-width modulation of the cell supplies
    };
  } // namespace EMT
} // namespace GridKit
