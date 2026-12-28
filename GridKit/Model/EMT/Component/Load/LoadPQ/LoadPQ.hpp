/**
 * @file LoadPQ.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT constant-power load.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Load/LoadPQ/LoadPQData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LoadPQ`
    enum class LoadPQInternalVariables : size_t
    {
      IA,  ///< Current injection into the bus, phase a [A]
      IB,  ///< Current injection into the bus, phase b [A]
      IC,  ///< Current injection into the bus, phase c [A]
      VMS, ///< Measured square of the voltage over that of `Vmin` [p.u.]
    };

    /// External variables of a `LoadPQ`
    enum class LoadPQExternalVariables : size_t
    {
      VA, ///< Bus voltage, phase a [V]
      VB, ///< Bus voltage, phase b [V]
      VC, ///< Bus voltage, phase c [V]
    };

    /// Coupling terms of a `LoadPQ`
    enum class LoadPQCouplingTerms : size_t
    {
      IA, ///< Current injected into phase a of the bus [A]
      IB, ///< Current injected into phase b of the bus [A]
      IC, ///< Current injected into phase c of the bus [A]
    };

    /// Three-phase constant-power load
    template <typename scalar_type, typename index_type>
    class LoadPQ final : public Device<scalar_type, index_type, LoadPQ, LoadPQData>
    {
      using Component<scalar_type, index_type>::y_;
      using Component<scalar_type, index_type>::yp_;
      using Component<scalar_type, index_type>::abs_tol_;

      using Device<scalar_type, index_type, LoadPQ, LoadPQData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = LoadPQData<RealT, IdxT>;
      using InternalVariablesT = LoadPQInternalVariables;
      using ExternalVariablesT = LoadPQExternalVariables;
      using CouplingTermsT     = LoadPQCouplingTerms;

      static constexpr const auto& MANIFEST = LOADPQ_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<LoadPQ, LoadPQData>;

      static constexpr auto IA  = static_cast<size_t>(LoadPQInternalVariables::IA);
      static constexpr auto IB  = static_cast<size_t>(LoadPQInternalVariables::IB);
      static constexpr auto IC  = static_cast<size_t>(LoadPQInternalVariables::IC);
      static constexpr auto VMS = static_cast<size_t>(LoadPQInternalVariables::VMS);

      static constexpr auto VA = static_cast<size_t>(LoadPQExternalVariables::VA);
      static constexpr auto VB = static_cast<size_t>(LoadPQExternalVariables::VB);
      static constexpr auto VC = static_cast<size_t>(LoadPQExternalVariables::VC);

      static constexpr auto H_IA = static_cast<size_t>(LoadPQCouplingTerms::IA);
      static constexpr auto H_IB = static_cast<size_t>(LoadPQCouplingTerms::IB);
      static constexpr auto H_IC = static_cast<size_t>(LoadPQCouplingTerms::IC);

    public:
      explicit LoadPQ(const ModelDataT& data);
      ~LoadPQ() override;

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
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT P_{0.0};    ///< Active power of the three phases [W]
      RealT Q_{0.0};    ///< Reactive power of the three phases, positive for lagging current [var]
      RealT Vmin_{0.0}; ///< Line-to-line RMS voltage below which the impedance is constant [V]
      RealT Tv_{0.0};   ///< Voltage measurement time constant [s]

      InitialValue<RealT> i_;

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
