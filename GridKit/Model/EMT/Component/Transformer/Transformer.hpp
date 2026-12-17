/**
 * @file Transformer.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT transformer.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Transformer/TransformerData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Three-phase bank of two-winding transformers with a saturable pi core
    template <typename scalar_type, typename index_type>
    class Transformer final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;

      static constexpr size_t PHASES{3};

    public:
      using ModelDataT         = TransformerData<RealT, IdxT>;
      using InternalVariablesT = TransformerInternalVariables;
      using BusesT             = TransformerBuses;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = TransformerOutputs;

      static constexpr std::string_view CLASS_NAME = TRANSFORMER_MANIFEST.class_name;

      static constexpr std::array<IdxT, Utilities::enum_size<TransformerInternalVariables>()> NUM_INTERNAL_VARIABLES{PHASES, PHASES, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<TransformerBuses>()>             NUM_BUS_VARIABLES{PHASES, PHASES};
      static constexpr std::array<IdxT, Utilities::enum_size<InputsT>()>                      NUM_INPUT_VARIABLES{};
      static constexpr std::array<IdxT, Utilities::enum_size<TransformerOutputs>()>           NUM_OUTPUT_VARIABLES{PHASES, PHASES, PHASES, PHASES, PHASES, PHASES};

      explicit Transformer(const ModelDataT& data);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        tagDifferentiable() override;

      int evaluateResidual() override;
      int evaluateOutputs() override;
      int evaluateJacobian() override;

      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      [[gnu::always_inline]] void output(OutputsT output, const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;

      void setInitialValues(const ModelDataT& data);
      int  initializeSignals(std::span<InitialState> state) override;

      InitialValue<RealT> i1_;
      InitialValue<RealT> i2_;
      InitialValue<RealT> e1_;
      InitialValue<RealT> e2_;
      InitialValue<RealT> im1_;
      InitialValue<RealT> im2_;
      InitialValue<RealT> iw1_;
      InitialValue<RealT> iw2_;
      InitialValue<RealT> current1_, current2_;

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

      template <typename T>
      [[gnu::always_inline]] T magnetizing(T psi) const;

      template <typename T>
      [[gnu::always_inline]] WindingValues<T> windingValues(const Winding& winding, T u, T psi, T series) const;

      static bool  connectionMap(const Matrix<RealT>& matrix, MapT& map);
      static RealT windingVoltage(const MapT& map, RealT V);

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
