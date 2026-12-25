/**
 * @file SexsPti.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT simplified excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/SEXS-PTI`.
 */

#pragma once

#include <array>
#include <cstddef>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/SexsPti/SexsPti.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::SexsPtiInputs;
    using Model::Controller::SexsPtiInternalVariables;
    using Model::Controller::SexsPtiParameters;

    /// Ratings of a `SexsPti`
    enum class SexsPtiRatings : size_t
    {
      V, ///< Rated line-to-line RMS voltage [V]
    };

    /// Signal outputs of a `SexsPti`
    enum class SexsPtiSignalOutputs : size_t
    {
      efd, ///< Field voltage [p.u.]
    };

    /// Initial values of a `SexsPti`
    enum class SexsPtiInitialValues : size_t
    {
      vt,   ///< Terminal voltage
      vref, ///< Voltage reference
      vs,   ///< Stabilizer signal
      vuel, ///< Underexcitation limiter signal
      voel, ///< Overexcitation limiter signal
      efd,  ///< Field voltage
    };

    /// Type of the manifest of a `SexsPti`
    using SexsPtiManifest = ComponentManifest<SexsPtiParameters, Utilities::EmptyEnum, SexsPtiInputs, SexsPtiSignalOutputs, SexsPtiInternalVariables, SexsPtiInitialValues, SexsPtiRatings>;

    /// Units, symbols and descriptions of a `SexsPti`
    inline constexpr SexsPtiManifest SEXSPTI_MANIFEST{
        .class_name     = "SexsPti",
        .description    = "Simplified excitation system",
        .parameters     = {{
            {SexsPtiParameters::Ta, "s", "T_A", "Numerator time constant of lead-lag block"},
            {SexsPtiParameters::Tb, "s", "T_B", "Denominator time constant of lead-lag block"},
            {SexsPtiParameters::Te, "s", "T_E", "Exciter field time constant"},
            {SexsPtiParameters::K, "p.u.", "K", "Voltage regulator gain"},
            {SexsPtiParameters::Efdmax, "p.u.", "E_{\\mathrm{fd}}^{\\max}", "Maximum excitation output"},
            {SexsPtiParameters::Efdmin, "p.u.", "E_{\\mathrm{fd}}^{\\min}", "Minimum excitation output"},
        }},
        .ratings        = {{
            {SexsPtiRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses          = {},
        .inputs         = {{
            {SexsPtiInputs::vt, "Terminal voltage [V]"},
            {SexsPtiInputs::vref, "Voltage reference"},
            {SexsPtiInputs::vs, "Stabilizer signal"},
            {SexsPtiInputs::vuel, "Underexcitation limiter signal"},
            {SexsPtiInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs        = {{
            {SexsPtiSignalOutputs::efd, "Field voltage"},
        }},
        .monitors       = {{
            {SexsPtiInternalVariables::vr, "p.u.", "Lead-lag block state"},
            {SexsPtiInternalVariables::efd, "p.u.", "Field voltage"},
            {SexsPtiInternalVariables::vtr, "p.u.", "Terminal voltage error"},
        }},
        .initial_values = {{
            {SexsPtiInitialValues::vt, "V", "Terminal voltage"},
            {SexsPtiInitialValues::vref, "p.u.", "Voltage reference"},
            {SexsPtiInitialValues::vs, "p.u.", "Stabilizer signal"},
            {SexsPtiInitialValues::vuel, "p.u.", "Underexcitation limiter signal"},
            {SexsPtiInitialValues::voel, "p.u.", "Overexcitation limiter signal"},
            {SexsPtiInitialValues::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(SEXSPTI_MANIFEST.complete());

    /// `SexsPti` with the terminal voltage in volts
    template <typename RealT, typename IdxT>
    struct SexsPtiData : Model::Controller::SexsPti<RealT>
    {
      using ControllerT   = Model::Controller::SexsPti<RealT>;
      using Buses         = Utilities::EmptyEnum;
      using SignalInputs  = SexsPtiInputs;
      using SignalOutputs = SexsPtiSignalOutputs;
      using InitialValues = SexsPtiInitialValues;

      static constexpr const auto& MANIFEST = SEXSPTI_MANIFEST;
      static constexpr std::array  SIGNAL_OUTPUTS{SexsPtiInternalVariables::efd};

      std::map<InitialValues, InitialValue<RealT>> initial_values;

      void validateInitialValues(const decltype(initial_values)& values) const
      {
        requireInitialScalars(values);
      }

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{SexsPtiRatings::V, &SexsPtiData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
      }

      /// Recover the lead-lag state from the voltage error
      int initialize(RealT* y, const RealT* w, RealT, RealT) const
      {
        if (y[ControllerT::EFD] < this->Efdmin - INITIAL_STATE_TOLERANCE<RealT> || y[ControllerT::EFD] > this->Efdmax + INITIAL_STATE_TOLERANCE<RealT>)
        {
          return 1;
        }
        y[ControllerT::VTR] = w[ControllerT::VREF] + w[ControllerT::VS] + w[ControllerT::VUEL] + w[ControllerT::VOEL] - w[ControllerT::VT] / this->V;
        y[ControllerT::VR]  = (this->Ta - this->Tb) * y[ControllerT::VTR];
        return 0;
      }

      /// Tag the differential states of `SexsPti`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VR]  = true;
        tag[ControllerT::EFD] = true;
      }

      /// Residuals of the controller, with the terminal voltage in per unit of `V`
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        const std::array<T, Utilities::enum_size<SexsPtiInputs>()> u{w[ControllerT::VT] / V, w[ControllerT::VREF], w[ControllerT::VS], w[ControllerT::VUEL], w[ControllerT::VOEL]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }
    };

    /// Simplified excitation system
    template <typename scalar_type, typename index_type>
    using SexsPti = Controller<SexsPtiData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
