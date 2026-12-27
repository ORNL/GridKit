/**
 * @file Transformer.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT transformer.
 */

#pragma once

#include <cstddef>
#include <memory>

#include <GridKit/Model/EMT/Component/Transformer/TransformerData.hpp>
#include <GridKit/Model/EMT/Device.hpp>
#include <GridKit/Model/VariableMonitor.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Transformer`, in per unit of the transformer
    enum class TransformerInternalVariables : size_t
    {
      I12A,  ///< Series current from node 1 to node 2, phase a
      I12B,  ///< Series current from node 1 to node 2, phase b
      I12C,  ///< Series current from node 1 to node 2, phase c
      PSI1A, ///< Magnetizing flux linkage of node 1, phase a
      PSI1B, ///< Magnetizing flux linkage of node 1, phase b
      PSI1C, ///< Magnetizing flux linkage of node 1, phase c
      PSI2A, ///< Magnetizing flux linkage of node 2, phase a
      PSI2B, ///< Magnetizing flux linkage of node 2, phase b
      PSI2C, ///< Magnetizing flux linkage of node 2, phase c
      IW1A,  ///< Current of winding 1, phase a
      IW1B,  ///< Current of winding 1, phase b
      IW1C,  ///< Current of winding 1, phase c
      IW2A,  ///< Current of winding 2, phase a
      IW2B,  ///< Current of winding 2, phase b
      IW2C,  ///< Current of winding 2, phase c
    };

    /// External variables of a `Transformer`
    enum class TransformerExternalVariables : size_t
    {
      V1A, ///< Voltage at terminal 1, phase a [V]
      V1B, ///< Voltage at terminal 1, phase b [V]
      V1C, ///< Voltage at terminal 1, phase c [V]
      V2A, ///< Voltage at terminal 2, phase a [V]
      V2B, ///< Voltage at terminal 2, phase b [V]
      V2C, ///< Voltage at terminal 2, phase c [V]
    };

    /// Coupling terms of a `Transformer`
    enum class TransformerCouplingTerms : size_t
    {
      I1A, ///< Current injected at terminal 1, phase a [A]
      I1B, ///< Current injected at terminal 1, phase b [A]
      I1C, ///< Current injected at terminal 1, phase c [A]
      I2A, ///< Current injected at terminal 2, phase a [A]
      I2B, ///< Current injected at terminal 2, phase b [A]
      I2C, ///< Current injected at terminal 2, phase c [A]
    };

    /// Three-phase bank of two-winding transformers with a saturable pi core
    template <typename scalar_type, typename index_type>
    class Transformer final : public Device<scalar_type, index_type, Transformer, TransformerData>
    {
      using Component<scalar_type, index_type>::y_;
      using Device<scalar_type, index_type, Transformer, TransformerData>::bus_ports_;

      using ScalarT = scalar_type;
      using IdxT    = index_type;
      using RealT   = typename Component<ScalarT, IdxT>::RealT;

    public:
      using ModelDataT         = TransformerData<RealT, IdxT>;
      using InternalVariablesT = TransformerInternalVariables;
      using ExternalVariablesT = TransformerExternalVariables;
      using CouplingTermsT     = TransformerCouplingTerms;

      static constexpr const auto& MANIFEST = TRANSFORMER_MANIFEST;

    private:
      using MonitorT = Model::VariableMonitor<Transformer, TransformerData>;

      // Phase a of each quantity, followed by phases b and c
      static constexpr auto I12A  = static_cast<size_t>(TransformerInternalVariables::I12A);
      static constexpr auto PSI1A = static_cast<size_t>(TransformerInternalVariables::PSI1A);
      static constexpr auto PSI2A = static_cast<size_t>(TransformerInternalVariables::PSI2A);
      static constexpr auto IW1A  = static_cast<size_t>(TransformerInternalVariables::IW1A);
      static constexpr auto IW2A  = static_cast<size_t>(TransformerInternalVariables::IW2A);

      static constexpr auto V1A = static_cast<size_t>(TransformerExternalVariables::V1A);
      static constexpr auto V2A = static_cast<size_t>(TransformerExternalVariables::V2A);

      static constexpr auto I1A = static_cast<size_t>(TransformerCouplingTerms::I1A);
      static constexpr auto I2A = static_cast<size_t>(TransformerCouplingTerms::I2A);

    public:
      explicit Transformer(const ModelDataT& data);
      ~Transformer() override;

      Model::ConfigurationChecks verify() const override;

      int initialize() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] inline int evaluateInternalResidual(const T* y, const T* yp, const T* w, T* f) const;

      template <typename T>
      [[gnu::always_inline]] inline int evaluateCouplingResidual(const T* y, const T* yp, const T* w, T* h) const;

    private:
      void initializeParameters(const ModelDataT& data);
      void setDerivedParameters();
      void initializeMonitor();

      const Model::VariableMonitorBase* getMonitor() const override;

      RealT         S_{0.0};                                                ///< Rated three-phase apparent power [VA]
      RealT         V1_{0.0};                                               ///< Rated line-to-line RMS voltage of winding 1 [V]
      RealT         V2_{0.0};                                               ///< Rated line-to-line RMS voltage of winding 2 [V]
      RealT         f_b_{0.0};                                              ///< Rated frequency [Hz]
      Matrix<RealT> P1_{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}; ///< Connection map of terminal 1
      Matrix<RealT> P2_{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}; ///< Connection map of terminal 2
      RealT         tap_{1.0};                                              ///< Off-nominal ratio on winding 1 [p.u.]
      RealT         R_{0.0};                                                ///< Short-circuit resistance [p.u.]
      RealT         X_{0.0};                                                ///< Short-circuit reactance [p.u.]
      RealT         I0_{0.0};                                               ///< No-load current at rated voltage [p.u.]
      RealT         P0_{0.0};                                               ///< No-load loss at rated voltage [W]
      RealT         knee_{1.2};                                             ///< Knee flux linkage [p.u.]
      RealT         Lsat_{0.0};                                             ///< Saturated magnetizing inductance [p.u.]
      RealT         split_{0.5};                                            ///< Winding 1 share of the magnetizing branch

      InitialValue<RealT> i12_;

      RealT omega_b_{0.0}; ///< Rated angular frequency [rad/s]
      RealT Rw_{0.0};      ///< Resistance of each winding [p.u.]
      RealT Gc_{0.0};      ///< Core-loss conductance [p.u.]
      RealT Lm_{0.0};      ///< Magnetizing inductance [p.u.]
      RealT slope_{0.0};   ///< Reciprocal inductance that saturation adds from the knee [p.u.]
      RealT Vpk1_{0.0};    ///< Peak voltage base of winding 1 [V]
      RealT Vpk2_{0.0};    ///< Peak voltage base of winding 2 [V]
      RealT Ipk1_{0.0};    ///< Peak current base of winding 1 [A]
      RealT Ipk2_{0.0};    ///< Peak current base of winding 2 [A]

      std::unique_ptr<MonitorT> monitor_;
    };
  } // namespace EMT
} // namespace GridKit
