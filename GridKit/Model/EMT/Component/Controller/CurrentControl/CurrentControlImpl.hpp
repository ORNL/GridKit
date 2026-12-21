/**
 * @file CurrentControlImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT current control.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Controller/CurrentControl/CurrentControl.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    template <typename scalar_type, typename index_type>
    CurrentControl<scalar_type, index_type>::CurrentControl(const ModelDataT& data)
      : ComponentT(std::type_identity<CurrentControl>{}),
        V_(data.V),
        Kp_(data.Kp),
        Ki_(data.Ki),
        L_(data.L),
        C_(data.C),
        G_(data.G),
        Mmax_(data.Mmax)
    {
      if (!data.initial_values.empty())
      {
        using Values = typename ModelDataT::InitialValues;
        for (auto input : Utilities::enum_values<InputsT>())
        {
          const auto k   = static_cast<IdxT>(input);
          const auto key = Utilities::enum_cast<Values>(Utilities::enum_name(input)).value();
          inputs_[k]     = requireInitialValue(data, key, NUM_INPUT_VARIABLES[k]);
        }
        mdq_ = requireInitialValue(data, Values::mdq, 2);
      }
    }

    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::initialize()
    {
      if (mdq_.omega != 0 || mdq_.initialize(this->y(InternalVariablesT::mdq), this->yp(InternalVariablesT::mdq)))
      {
        return 1;
      }
      std::array<RealT, IQ_CMD + 1> w{};
      for (auto input : Utilities::enum_values<InputsT>())
      {
        const auto& value = inputs_[static_cast<IdxT>(input)];
        if (value.omega != 0)
        {
          return 1;
        }
        for (IdxT k = 0; k < value.values.size(); ++k)
        {
          w[this->inputOffset(input) + k] = value.values[k].real();
        }
      }
      const RealT half_dc = HALF<RealT> * (w[VPOS] - w[VNEG]);
      if (half_dc <= ZERO<RealT>)
      {
        return 1;
      }
      // The initial modulation fixes the PI states at the operating point.
      auto* y = this->y_.getData();
      y[XD]   = half_dc * y[MD] - w[VD] + w[OMEGA] * L_ * w[IQ];
      y[XQ]   = half_dc * y[MQ] - w[VQ] - w[OMEGA] * L_ * w[ID];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < this->size(); ++k)
      {
        auto& row = state[this->variable_indices_[k]];
        row.value = this->y_.getData()[k];
        row.scale = k < MD ? Ki_ * this->va_system_base_ / V_ : ONE<RealT>;
      }
      for (auto input : Utilities::enum_values<InputsT>())
      {
        if (this->initializeInput(state, input, inputs_[static_cast<IdxT>(input)]) != 0)
        {
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      for (auto input : Utilities::enum_values<InputsT>())
      {
        if (this->checkInput(state, input, inputs_[static_cast<IdxT>(input)]) != 0)
        {
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::tagDifferentiable()
    {
      this->tag_[XD] = true;
      this->tag_[XQ] = true;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks CurrentControl<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("CurrentControl");
      checks.check(V_ > ZERO<RealT>, "V must be positive");
      checks.check(Kp_ > ZERO<RealT>, "Kp must be positive");
      checks.check(Ki_ > ZERO<RealT>, "Ki must be positive");
      checks.check(L_ > ZERO<RealT>, "L must be positive");
      checks.check(std::isfinite(C_) && C_ >= ZERO<RealT>, "C must be finite and nonnegative");
      checks.check(std::isfinite(G_) && G_ >= ZERO<RealT>, "G must be finite and nonnegative");
      checks.check(Mmax_ > ZERO<RealT>, "Mmax must be positive");
      return checks;
    }

    /**
     * @brief Set the integrator tolerances to the tolerance of the positive
     *        DC terminal voltage, and the modulation tolerances to `rel_tol`.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre What input `vpos` reads has set its tolerance.
     */
    template <typename scalar_type, typename index_type>
    int CurrentControl<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_tol = this->externalTolerance(this->inputOffset(CurrentControlInputs::vpos));

      std::ranges::fill(this->absoluteTolerance(CurrentControlInternalVariables::xdq), v_tol);
      std::ranges::fill(this->absoluteTolerance(CurrentControlInternalVariables::mdq), rel_tol);
      return 0;
    }

    /**
     * @brief Write the residuals of the integrator states and of the
     *        modulation signals.
     *
     * The indices are constants, since Enzyme needs the layout at compile time.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    CurrentControl<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      const RealT scale = TWO<RealT> / Mmax_;
      const RealT peak  = std::sqrt(TWO<RealT> / THREE<RealT>) * this->va_system_base_ / V_;

      const T id_cmd = peak * (w[AXIS_D] * w[IP_CMD] + w[AXIS_Q] * w[IQ_CMD]);
      const T iq_cmd = peak * (w[AXIS_Q] * w[IP_CMD] - w[AXIS_D] * w[IQ_CMD]);
      const T vdc    = w[VPOS] - w[VNEG];
      const T ed     = id_cmd + G_ * w[VD] - w[OMEGA] * C_ * w[VQ] - w[ID];
      const T eq     = iq_cmd + G_ * w[VQ] + w[OMEGA] * C_ * w[VD] - w[IQ];
      const T ud     = w[VD] - w[OMEGA] * L_ * w[IQ] + Kp_ * ed + y[XD];
      const T uq     = w[VQ] + w[OMEGA] * L_ * w[ID] + Kp_ * eq + y[XQ];

      const T vmod   = std::sqrt(Math::max(vdc * vdc, scale * scale * (ud * ud + uq * uq)));
      const T ud_lim = vdc / vmod * ud;
      const T uq_lim = vdc / vmod * uq;

      f[XD] = -yp[XD] + Ki_ * (ed + (ud_lim - ud) / Kp_);
      f[XQ] = -yp[XQ] + Ki_ * (eq + (uq_lim - uq) / Kp_);
      f[MD] = -y[MD] + TWO<RealT> / vmod * ud;
      f[MQ] = -y[MQ] + TWO<RealT> / vmod * uq;
    }
  } // namespace EMT
} // namespace GridKit
