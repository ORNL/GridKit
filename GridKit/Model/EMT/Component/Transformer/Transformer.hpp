/**
 * @file Transformer.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT transformer.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Transformer/TransformerData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `Transformer`, each of size 3 and in per unit
    enum class TransformerInternalVariables : size_t
    {
      i12,  ///< Series leakage current from node 1 to node 2
      psi1, ///< Node 1 magnetizing flux linkage
      psi2, ///< Node 2 magnetizing flux linkage
    };

    /// Three-phase bank of two-winding transformers with a saturable pi core
    template <typename scalar_type, typename index_type>
    class Transformer final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

      static constexpr size_t PHASES{3};

    public:
      using ModelDataT            = TransformerData<RealT, IdxT>;
      using InternalVariablesT    = TransformerInternalVariables;
      using BusesT                = TransformerBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = TransformerMonitorableVariables;

      static constexpr const auto&      MANIFEST   = TRANSFORMER_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<InternalVariablesT>()> NUM_INTERNAL_VARIABLES{PHASES, PHASES, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<BusesT>()>             NUM_BUS_VARIABLES{PHASES, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<SignalInputsT>()>      NUM_INPUT_VARIABLES{};

      explicit Transformer(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;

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

      using MapT = std::array<RealT, PHASES * PHASES>;

      // Local indices of the internal variables, in TransformerInternalVariables order
      enum : size_t
      {
        I12  = 0,
        PSI1 = I12 + NUM_INTERNAL_VARIABLES[static_cast<IdxT>(InternalVariablesT::i12)],
        PSI2 = PSI1 + NUM_INTERNAL_VARIABLES[static_cast<IdxT>(InternalVariablesT::psi1)],
      };

      // Offsets of the buses, in TransformerBuses order
      enum : size_t
      {
        BUS1 = 0,
        BUS2 = BUS1 + NUM_BUS_VARIABLES[static_cast<IdxT>(BusesT::bus1)],
      };

      /// One winding, with its connection map in row-major order
      struct Winding
      {
        MapT  P{};               ///< Connection map of the terminal
        RealT Vpk{ONE<RealT>};   ///< Peak winding voltage base [V]
        RealT Ipk{ZERO<RealT>};  ///< Peak winding current base [A]
        RealT turns{ONE<RealT>}; ///< Turns ratio, 1 for winding 1 and the tap for winding 2
        RealT beta{ZERO<RealT>}; ///< Winding share of the magnetizing branch
        RealT G{ZERO<RealT>};    ///< Winding share of the core-loss conductance
        RealT gain{ZERO<RealT>}; ///< turns / (1 + turns^2 Rw G)

        /// Per-unit voltage of phase `phase` of the winding from the voltages `bus` of its bus
        template <typename T>
        [[gnu::always_inline]] T voltage(const T* bus, size_t phase) const
        {
          return (P[phase] * bus[0] + P[PHASES + phase] * bus[1] + P[2 * PHASES + phase] * bus[2]) / Vpk;
        }

        /// Write the current injections at the bus to `f` from the winding currents `iw`
        template <typename T>
        [[gnu::always_inline]] void inject(const T* iw, T* f) const
        {
#pragma clang loop unroll(full)
          for (size_t phase = 0; phase < PHASES; ++phase)
          {
            f[phase] = -Ipk * (P[PHASES * phase] * iw[0] + P[PHASES * phase + 1] * iw[1] + P[PHASES * phase + 2] * iw[2]);
          }
        }
      };

      /// Node voltage, magnetizing current and winding current of one phase of a winding
      template <typename T>
      struct WindingValues
      {
        T e;
        T im;
        T iw;
      };

      /// Initial values of one winding
      struct InitialWinding
      {
        InitialValue<RealT> e;   ///< Node voltage [p.u.]
        InitialValue<RealT> psi; ///< Magnetizing flux linkage [p.u.]
        InitialValue<RealT> i;   ///< Current injection at the bus [A]
      };

      InitialWinding initialWinding(const Winding& winding, const InitialValue<RealT>& v, const InitialValue<RealT>& i12, RealT sign) const;

      template <typename T>
      [[gnu::always_inline]] T magnetizing(T psi) const;

      template <typename T>
      [[gnu::always_inline]] WindingValues<T> windingValues(const Winding& winding, T u, T psi, T series) const;

      static bool  connectionMap(const Matrix<RealT>& matrix, MapT& map);
      static RealT windingVoltage(const MapT& map, RealT V);

      InitialValue<RealT> i12_;
      InitialWinding      initial1_;
      InitialWinding      initial2_;

      IdxT  num_phases_{PHASES};       ///< Number of phases
      RealT S_{ZERO<RealT>};           ///< Rated three-phase apparent power [VA]
      RealT V1_{ZERO<RealT>};          ///< Rated line-to-line RMS voltage of winding 1 [V]
      RealT V2_{ZERO<RealT>};          ///< Rated line-to-line RMS voltage of winding 2 [V]
      RealT f_b_{ZERO<RealT>};         ///< Rated frequency [Hz]
      bool  connections_valid_{false}; ///< Whether P1 and P2 are valid connection maps
      RealT tap_{ONE<RealT>};          ///< Off-nominal ratio on winding 1 [p.u.]
      RealT R_{ZERO<RealT>};           ///< Short-circuit resistance [p.u.]
      RealT X_{ZERO<RealT>};           ///< Short-circuit reactance [p.u.]
      RealT I0_{ZERO<RealT>};          ///< No-load current at rated voltage [p.u.]
      RealT P0_{ZERO<RealT>};          ///< No-load loss at rated voltage [W]
      RealT knee_{ZERO<RealT>};        ///< Knee flux linkage [p.u.]
      RealT Lsat_{ZERO<RealT>};        ///< Terminal saturation inductance [p.u.]
      RealT split_{HALF<RealT>};       ///< Winding 1 share of the magnetizing branch

      Winding w1_;                   ///< Winding 1
      Winding w2_;                   ///< Winding 2
      RealT   omega_b_{ZERO<RealT>}; ///< Rated angular frequency [rad/s]
      RealT   Rw_{ZERO<RealT>};      ///< Resistance per winding
      RealT   Gc_{ZERO<RealT>};      ///< Core-loss conductance, P0 / S [p.u.]
      RealT   inv_Lm_{ZERO<RealT>};  ///< 1 / magnetizing inductance [p.u.]
      RealT   slope_{ZERO<RealT>};   ///< 1 / Lsat - 1 / Lm
    };
  } // namespace EMT
} // namespace GridKit
