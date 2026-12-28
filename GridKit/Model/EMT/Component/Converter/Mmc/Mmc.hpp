/**
 * @file Mmc.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT modular multilevel converter.
 */

#pragma once

#include <array>
#include <cstddef>
#include <memory>
#include <numbers>
#include <vector>

#include <GridKit/Model/EMT/Component/Converter/Mmc/MmcData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/EMT/Operators/Modulation/PWM/Pwm.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `Mmc`. The arms are ordered upper then lower, leg by leg.
    enum class MmcInternalVariables : size_t
    {
      I,    ///< Current injected into each phase of the bus [A]
      IDC,  ///< Current that the positive rail supplies [A]
      ID,   ///< Phase current on the d axis [A]
      IQ,   ///< Phase current on the q axis [A]
      VD,   ///< Bus voltage on the d axis [V]
      VQ,   ///< Bus voltage on the q axis [V]
      N,    ///< Insertion fraction of each arm
      IC,   ///< Circulating current of each leg [A]
      VAVG, ///< Mean cell voltage of each arm [V]
      IBAL, ///< Amplitude of the circulating current that balances the cells of an arm [A]
      VC,   ///< Cell voltages of each arm, photovoltaic, storage, then the others [V]
      VLOW, ///< Input voltage of each cell supply [V]
      IL,   ///< Inductor current of each cell supply [A]
      XO,   ///< Integral state of the voltage or power control of each cell supply [A]
      XI,   ///< Integral state of the current control of each cell supply [V]
    };

    /// External variables of an `Mmc`
    enum class MmcExternalVariables : size_t
    {
      V,     ///< Voltage of each phase of the bus [V]
      VPOS,  ///< Voltage of the positive rail [V]
      VNEG,  ///< Voltage of the negative rail [V]
      THETA, ///< Angle of the d axis [rad]
      MD,    ///< Modulation signal on the d axis
      MQ,    ///< Modulation signal on the q axis
      PPV,   ///< Photovoltaic power into the cells on the system base [p.u.]
      PESS,  ///< Storage power into the cells on the system base [p.u.]
    };

    /// Coupling terms of an `Mmc`
    enum class MmcCouplingTerms : size_t
    {
      I,    ///< Current injected into each phase of the bus [A]
      IPOS, ///< Current injected into the positive rail [A]
      INEG, ///< Current injected into the negative rail [A]
    };

    /// Modular multilevel converter with photovoltaic and storage cells
    template <typename scalar_type, typename index_type>
    class Mmc final : public Device<scalar_type, index_type, Mmc, MmcData>
    {
      using Component<scalar_type, index_type>::size_;
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::f_;
      using Component<scalar_type, index_type>::abs_tol_;
      using Component<scalar_type, index_type>::time_;

      using Device<scalar_type, index_type, Mmc, MmcData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT = MmcData<RealT, IdxT>;

      static constexpr const auto& MANIFEST = MMC_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Mmc, MmcData>;

      static constexpr IdxT PHASES{3};
      static constexpr IdxT ARMS{2 * PHASES};

      // First entry in `y` and `f` of the variables that do not depend on the cells
      static constexpr IdxT I    = 0;
      static constexpr IdxT IDC  = I + PHASES;
      static constexpr IdxT ID   = IDC + 1;
      static constexpr IdxT IQ   = ID + 1;
      static constexpr IdxT VD   = IQ + 1;
      static constexpr IdxT VQ   = VD + 1;
      static constexpr IdxT N    = VQ + 1;
      static constexpr IdxT IC   = N + ARMS;
      static constexpr IdxT VAVG = IC + PHASES;
      static constexpr IdxT IBAL = VAVG + ARMS;
      static constexpr IdxT VC   = IBAL + 1;

      // First entry in `w`
      static constexpr IdxT V     = 0;
      static constexpr IdxT VPOS  = V + PHASES;
      static constexpr IdxT VNEG  = VPOS + 1;
      static constexpr IdxT THETA = VNEG + 1;
      static constexpr IdxT MD    = THETA + 1;
      static constexpr IdxT MQ    = MD + 1;
      static constexpr IdxT PPV   = MQ + 1;
      static constexpr IdxT PESS  = PPV + 1;

      // First entry in `h`
      static constexpr IdxT H_I  = 0;
      static constexpr IdxT IPOS = H_I + PHASES;
      static constexpr IdxT INEG = IPOS + 1;

      /// Offset of the angle of each leg [rad]
      static constexpr std::array<RealT, PHASES> GAMMA{ZERO<RealT>, -TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>, TWO<RealT>* std::numbers::pi_v<RealT> / THREE<RealT>};

      static constexpr RealT V_MIN{1.0};         ///< Lowest cell voltage that limits an arm or a cell supply [V]
      static constexpr RealT SIGN_SLOPE{20.0};   ///< Slope of the smooth sign of an arm current in per unit
      static constexpr RealT SPREAD_MIN{1.0e-3}; ///< Rounding of the spread of the cell voltages at zero, in per unit of `Vsm`

    public:
      explicit Mmc(const ModelDataT& data);
      ~Mmc() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      IdxT  Nnormal_{0};    ///< Number of cells without a supply in each arm
      IdxT  Npv_{0};        ///< Number of photovoltaic cells in each arm
      IdxT  Ness_{0};       ///< Number of storage cells in each arm
      bool  grouped_{true}; ///< Whether the equal cells of an arm share one set of variables
      RealT Vsm_{0.0};      ///< Rated cell voltage [V]
      RealT Csm_{0.0};      ///< Cell capacitance [F]
      RealT Ls_{0.0};       ///< Inductance between each leg and the bus [H]
      RealT Rs_{0.0};       ///< Resistance between each leg and the bus [ohm]
      RealT Lo_{0.0};       ///< Arm inductance [H]
      RealT Ro_{0.0};       ///< Arm resistance [ohm]
      RealT Kcirc_{0.0};    ///< Circulating current gain [ohm]
      RealT Ke_{0.0};       ///< Arm voltage gain [A/V]
      RealT Kb_{0.0};       ///< Insertion gain that balances the cells of an arm
      RealT Kbal_{0.0};     ///< Gain of the circulating current that balances the cells of an arm [A/V]
      RealT Vpv_{0.0};      ///< Voltage reference of a photovoltaic cell supply [V]
      RealT Vess_{0.0};     ///< Open-circuit voltage of a storage cell supply [V]
      RealT Ress_{0.0};     ///< Resistance of a storage cell supply [ohm]
      RealT Ldc_{0.0};      ///< Inductance of a cell supply [H]
      RealT Cdc_{0.0};      ///< Input capacitance of a cell supply [F]
      RealT Kdc_{0.0};      ///< Current gain of a cell supply [ohm]
      RealT Kpv_{0.0};      ///< Voltage gain of a photovoltaic cell supply [S]
      RealT Ti_{0.0};       ///< Reset time of the current control of a cell supply [s]
      RealT Tv_{0.0};       ///< Reset time of the voltage or power control of a cell supply [s]

      Pwm<RealT, IdxT, 1> pwm_; ///< Pulse-width modulation of the cell supplies

      std::vector<RealT> copies_;          ///< Number of cells that share each set of cell variables of an arm
      IdxT               num_pv_{0};       ///< Sets of variables of the photovoltaic cells of an arm
      IdxT               num_supplies_{0}; ///< Sets of variables of the cell supplies of an arm
      RealT              cells_{0.0};      ///< Number of cells in each arm
      RealT              Varm_{0.0};       ///< Rated voltage of an arm [V]
      RealT              L_{0.0};          ///< Inductance of a phase [H]
      RealT              R_{0.0};          ///< Resistance of a phase [ohm]
      RealT              pv_share_{0.0};   ///< Share of a cell in the photovoltaic power
      RealT              ess_share_{0.0};  ///< Share of a cell in the storage power

      RealT               theta_{0.0};
      InitialValue<RealT> mdq_;
      RealT               ppv_{0.0};
      RealT               pess_{0.0};
      InitialValue<RealT> i_;
      InitialValue<RealT> idq_;
      InitialValue<RealT> vdq_;

      IdxT vlow_offset_{0}; ///< First entry of `VLOW` in `y` and `f`
      IdxT il_offset_{0};   ///< First entry of `IL` in `y` and `f`
      IdxT xo_offset_{0};   ///< First entry of `XO` in `y` and `f`
      IdxT xi_offset_{0};   ///< First entry of `XI` in `y` and `f`

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
