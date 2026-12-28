/**
 * @file MmcAverage.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT modular multilevel converter with constant cell voltages.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Converter/MmcAverage/MmcAverageData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of an `MmcAverage`
    enum class MmcAverageInternalVariables : size_t
    {
      IA,  ///< Current injection into the bus, phase a [A]
      IB,  ///< Current injection into the bus, phase b [A]
      IC,  ///< Current injection into the bus, phase c [A]
      IDC, ///< Current that the positive rail supplies [A]
      ID,  ///< Phase current on the d axis [A]
      IQ,  ///< Phase current on the q axis [A]
      VD,  ///< Bus voltage on the d axis [V]
      VQ,  ///< Bus voltage on the q axis [V]
    };

    /// External variables of an `MmcAverage`
    enum class MmcAverageExternalVariables : size_t
    {
      VA,    ///< Bus voltage, phase a [V]
      VB,    ///< Bus voltage, phase b [V]
      VC,    ///< Bus voltage, phase c [V]
      VPOS,  ///< Voltage of the positive rail [V]
      VNEG,  ///< Voltage of the negative rail [V]
      THETA, ///< Angle of the d axis [rad]
      MD,    ///< Modulation signal on the d axis
      MQ,    ///< Modulation signal on the q axis
      PPV,   ///< Photovoltaic power into the cells on the system base [p.u.]
      PESS,  ///< Storage power into the cells on the system base [p.u.]
    };

    /// Coupling terms of an `MmcAverage`
    enum class MmcAverageCouplingTerms : size_t
    {
      IA,   ///< Current injected into phase a of the bus [A]
      IB,   ///< Current injected into phase b of the bus [A]
      IC,   ///< Current injected into phase c of the bus [A]
      IPOS, ///< Current injected into the positive rail [A]
      INEG, ///< Current injected into the negative rail [A]
    };

    /// Modular multilevel converter with constant cell voltages
    template <typename scalar_type, typename index_type>
    class MmcAverage final : public Device<scalar_type, index_type, MmcAverage, MmcAverageData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::w_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, MmcAverage, MmcAverageData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = MmcAverageData<RealT, IdxT>;
      using InternalVariablesT = MmcAverageInternalVariables;
      using ExternalVariablesT = MmcAverageExternalVariables;
      using CouplingTermsT     = MmcAverageCouplingTerms;

      static constexpr const auto& MANIFEST = MMCAVERAGE_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<MmcAverage, MmcAverageData>;

      static constexpr auto IA  = static_cast<size_t>(MmcAverageInternalVariables::IA);
      static constexpr auto IB  = static_cast<size_t>(MmcAverageInternalVariables::IB);
      static constexpr auto IC  = static_cast<size_t>(MmcAverageInternalVariables::IC);
      static constexpr auto IDC = static_cast<size_t>(MmcAverageInternalVariables::IDC);
      static constexpr auto ID  = static_cast<size_t>(MmcAverageInternalVariables::ID);
      static constexpr auto IQ  = static_cast<size_t>(MmcAverageInternalVariables::IQ);
      static constexpr auto VD  = static_cast<size_t>(MmcAverageInternalVariables::VD);
      static constexpr auto VQ  = static_cast<size_t>(MmcAverageInternalVariables::VQ);

      static constexpr auto VA    = static_cast<size_t>(MmcAverageExternalVariables::VA);
      static constexpr auto VB    = static_cast<size_t>(MmcAverageExternalVariables::VB);
      static constexpr auto VC    = static_cast<size_t>(MmcAverageExternalVariables::VC);
      static constexpr auto VPOS  = static_cast<size_t>(MmcAverageExternalVariables::VPOS);
      static constexpr auto VNEG  = static_cast<size_t>(MmcAverageExternalVariables::VNEG);
      static constexpr auto THETA = static_cast<size_t>(MmcAverageExternalVariables::THETA);
      static constexpr auto MD    = static_cast<size_t>(MmcAverageExternalVariables::MD);
      static constexpr auto MQ    = static_cast<size_t>(MmcAverageExternalVariables::MQ);
      static constexpr auto PPV   = static_cast<size_t>(MmcAverageExternalVariables::PPV);
      static constexpr auto PESS  = static_cast<size_t>(MmcAverageExternalVariables::PESS);

      static constexpr auto H_IA = static_cast<size_t>(MmcAverageCouplingTerms::IA);
      static constexpr auto H_IB = static_cast<size_t>(MmcAverageCouplingTerms::IB);
      static constexpr auto H_IC = static_cast<size_t>(MmcAverageCouplingTerms::IC);
      static constexpr auto IPOS = static_cast<size_t>(MmcAverageCouplingTerms::IPOS);
      static constexpr auto INEG = static_cast<size_t>(MmcAverageCouplingTerms::INEG);

    public:
      explicit MmcAverage(const ModelDataT& data);
      ~MmcAverage() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int setAbsoluteTolerance(RealT rel_tol) override;
      int evaluateJacobian() override;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* f) const;

      template <typename value_type>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const value_type* y, const value_type* yp, const value_type* w, value_type* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT Varm_{0.0}; ///< Sum of the cell voltages of an arm [V]
      RealT Ls_{0.0};   ///< Inductance between each leg and the bus [H]
      RealT Rs_{0.0};   ///< Resistance between each leg and the bus [ohm]
      RealT Lo_{0.0};   ///< Arm inductance [H]
      RealT Ro_{0.0};   ///< Arm resistance [ohm]

      RealT               theta_{0.0};
      InitialValue<RealT> mdq_;
      RealT               ppv_{0.0};
      RealT               pess_{0.0};
      InitialValue<RealT> i_;
      InitialValue<RealT> idq_;
      InitialValue<RealT> vdq_;

      RealT L_{0.0}; ///< Inductance of a phase [H]
      RealT R_{0.0}; ///< Resistance of a phase [ohm]

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
