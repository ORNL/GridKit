/**
 * @file Esst4b.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief EMT IEEE type ST4B excitation system.
 *
 * The model equations are in the `README.md` of
 * `GridKit/Model/PhasorDynamics/Exciter/ESST4B`.
 */

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string_view>
#include <tuple>
#include <vector>

#include <GridKit/Model/Controller/Esst4b/Esst4b.hpp>
#include <GridKit/Model/EMT/Component/Controller/Controller.hpp>
#include <GridKit/Model/EMT/ComponentData.hpp>
#include <GridKit/Model/EMT/Operators/Reference/ThreePhase.hpp>

namespace GridKit
{
  namespace EMT
  {
    using Model::Controller::Esst4bInternalVariables;
    using Model::Controller::Esst4bParameters;

    /// Inputs of an EMT `Esst4b`
    enum class Esst4bInputs : size_t
    {
      vt,   ///< \f$V_t\f$ Terminal voltage [V]
      v,    ///< \f$\mathbf{v}\f$ Terminal voltage, phases a, b and c [V]
      i,    ///< \f$\mathbf{i}\f$ Terminal current out of the machine, phases a, b and c [A]
      ifd,  ///< \f$I_{\mathrm{fd}}\f$ Field current on the exciter base [p.u.]
      vref, ///< \f$V_{\mathrm{ref}}\f$ Voltage reference [p.u.]
      vs,   ///< \f$V_S\f$ Stabilizer signal [p.u.]
      vuel, ///< \f$V_{\mathrm{uel}}\f$ Underexcitation limiter signal [p.u.]
      voel, ///< \f$V_{\mathrm{oel}}\f$ Overexcitation limiter signal [p.u.]
    };

    /// Ratings of an `Esst4b`
    enum class Esst4bRatings : size_t
    {
      V, ///< \f$V\f$ Rated line-to-line RMS voltage of the machine [V]
      S, ///< \f$S\f$ Rated three-phase apparent power of the machine [VA]
    };

    /// Type of the manifest of an `Esst4b`
    using Esst4bManifest = ComponentManifest<Esst4bParameters, Utilities::EmptyEnum, Esst4bInputs, Utilities::EmptyEnum, Esst4bInternalVariables, Esst4bRatings>;

    /// Units, symbols and descriptions of an `Esst4b`
    inline constexpr Esst4bManifest ESST4B_MANIFEST{
        .class_name  = "Esst4b",
        .description = "IEEE type ST4B excitation system",
        .parameters  = {{
            {Esst4bParameters::Tr, "s", "T_R", "Time constant for voltage sensing"},
            {Esst4bParameters::Kpr, "p.u.", "K_{\\mathrm{pr}}", "Voltage regulator proportional gain"},
            {Esst4bParameters::Kir, "p.u./s", "K_{\\mathrm{ir}}", "Voltage regulator integral gain"},
            {Esst4bParameters::Vrmax, "p.u.", "V_R^{\\max}", "Maximum voltage regulator output"},
            {Esst4bParameters::Vrmin, "p.u.", "V_R^{\\min}", "Minimum voltage regulator output"},
            {Esst4bParameters::Ta, "s", "T_A", "Voltage regulator time constant"},
            {Esst4bParameters::Kpm, "p.u.", "K_{\\mathrm{pm}}", "Field regulator proportional gain"},
            {Esst4bParameters::Kim, "p.u./s", "K_{\\mathrm{im}}", "Field regulator integral gain"},
            {Esst4bParameters::Vmmax, "p.u.", "V_M^{\\max}", "Maximum field regulator output"},
            {Esst4bParameters::Vmmin, "p.u.", "V_M^{\\min}", "Minimum field regulator output"},
            {Esst4bParameters::Kg, "p.u.", "K_G", "Field voltage feedback gain"},
            {Esst4bParameters::Kp, "p.u.", "K_P", "Potential source gain magnitude"},
            {Esst4bParameters::Ki, "p.u.", "K_I", "Current source gain"},
            {Esst4bParameters::Vbmax, "p.u.", "V_B^{\\max}", "Maximum rectifier source voltage"},
            {Esst4bParameters::Kc, "p.u.", "K_C", "Rectifier loading factor"},
            {Esst4bParameters::Xl, "p.u.", "X_L", "Potential source reactance"},
            {Esst4bParameters::ThetaP, "deg", "\\theta_P", "Potential source gain angle"},
            {Esst4bParameters::Vgmax, "p.u.", "V_G^{\\max}", "Maximum field voltage feedback"},
        }},
        .ratings     = {{
            {Esst4bRatings::V, "V", "V", "Rated line-to-line RMS voltage of the machine"},
            {Esst4bRatings::S, "VA", "S", "Rated three-phase apparent power of the machine"},
        }},
        .buses       = {},
        .inputs      = {{
            {Esst4bInputs::vt, "Terminal voltage [V]"},
            {Esst4bInputs::v, "Terminal voltage, phases a, b and c [V]"},
            {Esst4bInputs::i, "Terminal current out of the machine, phases a, b and c [A]"},
            {Esst4bInputs::ifd, "Field current on the exciter base"},
            {Esst4bInputs::vref, "Voltage reference"},
            {Esst4bInputs::vs, "Stabilizer signal"},
            {Esst4bInputs::vuel, "Underexcitation limiter signal"},
            {Esst4bInputs::voel, "Overexcitation limiter signal"},
        }},
        .outputs     = {},
        .variables   = {{
            {Esst4bInternalVariables::vc, "p.u.", "Sensed terminal voltage"},
            {Esst4bInternalVariables::xr, "p.u.", "Voltage regulator integral state"},
            {Esst4bInternalVariables::va, "p.u.", "Voltage regulator output"},
            {Esst4bInternalVariables::xm, "p.u.", "Field regulator integral state"},
            {Esst4bInternalVariables::vb, "p.u.", "Rectifier source voltage"},
            {Esst4bInternalVariables::efd, "p.u.", "Field voltage"},
        }},
    };

    static_assert(ESST4B_MANIFEST.complete());

    /// `Esst4b` with the terminal voltage in volts and the terminal current in amperes
    template <typename RealT, typename IdxT>
    struct Esst4bData : Model::Controller::Esst4b<RealT>
    {
      using ControllerT = Model::Controller::Esst4b<RealT>;
      using Inputs      = Esst4bInputs;

      static constexpr std::string_view CLASS_NAME = ESST4B_MANIFEST.class_name;

      static constexpr size_t PHASES{3};

      static constexpr std::array<IdxT, Utilities::enum_size<Esst4bInputs>()> NUM_INPUT_VARIABLES{1, PHASES, PHASES, 1, 1, 1, 1, 1};

      RealT V{ZERO<RealT>};
      RealT S{ZERO<RealT>};

      static constexpr std::tuple PARAMETERS = std::tuple_cat(ControllerT::PARAMETERS,
                                                              std::tuple{Parameter{Esst4bRatings::V, &Esst4bData::V},
                                                                         Parameter{Esst4bRatings::S, &Esst4bData::S}});

      /// Check the controller and the ratings
      void verify(Model::ConfigurationChecks& checks) const
      {
        ControllerT::verify(checks);
        checks.check(V > ZERO<RealT>, "V must be positive");
        checks.check(S > ZERO<RealT>, "S must be positive");
      }

      /// Tag the differential states of `Esst4b`
      void tagDifferentiable(std::vector<bool>& tag) const
      {
        tag[ControllerT::VC] = true;
        tag[ControllerT::XR] = true;
        tag[ControllerT::VA] = true;
        tag[ControllerT::XM] = true;
      }

      /// Residuals of the controller, with the voltage and the current as space vectors in per unit of the ratings
      template <typename T>
      [[gnu::always_inline]] void internalResidual(const T* y, const T* yp, const T* w, RealT, RealT, T* f) const
      {
        // Peak phase voltage and current of one per unit
        const RealT v_peak = std::sqrt(TWO<RealT> / THREE<RealT>) * V;
        const RealT i_peak = std::numbers::sqrt2_v<RealT> * S / (std::numbers::sqrt3_v<RealT> * V);

        const AlphaBeta<T> v = clarke(w + V_IN);
        const AlphaBeta<T> i = clarke(w + I_IN);

        const std::array<T, Utilities::enum_size<typename ControllerT::Inputs>()> u{w[VT_IN] / V, v.alpha / v_peak, v.beta / v_peak, i.alpha / i_peak, i.beta / i_peak, w[IFD_IN], w[VREF_IN], w[VS_IN], w[VUEL_IN], w[VOEL_IN]};
        ControllerT::internalResidual(y, yp, u.data(), f);
      }

    private:
      // Offsets of the inputs, in Esst4bInputs order
      static constexpr IdxT VT_IN   = 0;
      static constexpr IdxT V_IN    = VT_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::vt)];
      static constexpr IdxT I_IN    = V_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::v)];
      static constexpr IdxT IFD_IN  = I_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::i)];
      static constexpr IdxT VREF_IN = IFD_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::ifd)];
      static constexpr IdxT VS_IN   = VREF_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::vref)];
      static constexpr IdxT VUEL_IN = VS_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::vs)];
      static constexpr IdxT VOEL_IN = VUEL_IN + NUM_INPUT_VARIABLES[static_cast<size_t>(Inputs::vuel)];
    };

    /// IEEE type ST4B excitation system
    template <typename scalar_type, typename index_type>
    using Esst4b = Controller<Esst4bData, scalar_type, index_type>;
  } // namespace EMT
} // namespace GridKit
