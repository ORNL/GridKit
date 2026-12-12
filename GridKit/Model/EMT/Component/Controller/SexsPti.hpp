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
#include <string_view>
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
      V, ///< \f$V\f$ Rated line-to-line RMS voltage [V]
    };

    /// Type of the manifest of a `SexsPti`
    using SexsPtiManifest = ComponentManifest<SexsPtiParameters, Utilities::EmptyEnum, SexsPtiInputs, Utilities::EmptyEnum, SexsPtiInternalVariables, SexsPtiRatings>;

    /// Units, symbols and descriptions of a `SexsPti`
    inline constexpr SexsPtiManifest SEXSPTI_MANIFEST{
        .class_name  = "SexsPti",
        .description = "Simplified excitation system",
        .parameters  = {{
            {SexsPtiParameters::Ta, "s", "T_A", "Numerator time constant of lead-lag block"},
            {SexsPtiParameters::Tb, "s", "T_B", "Denominator time constant of lead-lag block"},
            {SexsPtiParameters::Te, "s", "T_E", "Exciter field time constant"},
            {SexsPtiParameters::K, "p.u.", "K", "Voltage regulator gain"},
            {SexsPtiParameters::Efdmax, "p.u.", "E_{\\mathrm{fd}}^{\\max}", "Maximum excitation output"},
            {SexsPtiParameters::Efdmin, "p.u.", "E_{\\mathrm{fd}}^{\\min}", "Minimum excitation output"},
        }},
        .ratings     = {{
            {SexsPtiRatings::V, "V", "V", "Rated line-to-line RMS voltage"},
        }},
        .buses       = {},
        .inputs      = {{
            {SexsPtiInputs::vt, "Terminal voltage [V]"},
            {SexsPtiInputs::vref, "Voltage reference"},
            {SexsPtiInputs::vs, "Stabilizer signal"},
            {SexsPtiInputs::vuel, "Underexcitation limiter signal"},
            {SexsPtiInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs     = {},
        .variables   = {{
            {SexsPtiInternalVariables::vr, "p.u.", "Lead-lag block state"},
            {SexsPtiInternalVariables::efd, "p.u.", "Field voltage"},
            {SexsPtiInternalVariables::vtr, "p.u.", "Terminal voltage error"},
        }},
    };

    static_assert(SEXSPTI_MANIFEST.complete());

    /// `SexsPti` with the terminal voltage in volts
    template <typename RealT, typename IdxT>
    struct SexsPtiData : Model::Controller::SexsPti<RealT>
    {
      using ControllerT = Model::Controller::SexsPti<RealT>;

      static constexpr std::string_view CLASS_NAME = SEXSPTI_MANIFEST.class_name;

      RealT V{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{SexsPtiRatings::V, &SexsPtiData::V}});

      /// Check the controller and the rated voltage
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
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
