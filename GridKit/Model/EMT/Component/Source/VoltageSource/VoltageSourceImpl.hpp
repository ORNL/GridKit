/**
 * @file VoltageSourceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT voltage source.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>
#include <numbers>
#include <numeric>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Connect the terminal admittance to the source.
     *
     * The admittance reads the branch voltages `u` and adds its current
     * response to the residual of `i`. Omitted phase offsets are zero.
     *
     * @param[in] data Phases, source voltages, frequency and admittance.
     *
     * @throws std::bad_alloc if the phase parameters cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    VoltageSource<scalar_type, index_type>::VoltageSource(const ModelDataT& data)
      : num_phases_(data.N),
        omega_(data.omega)
    {
      IdxT num_offsets = data.phi.size();
      if (data.phi.empty())
      {
        num_offsets = num_phases_;
      }
      if (E_.resize(data.E.size()) != 0 || phi_.resize(num_offsets) != 0)
      {
        Log::error() << "EMT::VoltageSource: failed to allocate phase parameters\n";
        throw std::bad_alloc{};
      }
      std::ranges::copy(data.E, E_.getData());
      std::ranges::copy(data.phi, phi_.getData());

      this->setLayout({num_phases_, num_phases_}, {num_phases_}, {}, {});
      u_offset_   = this->offset(VoltageSourceInternalVariables::u);
      i_offset_   = this->offset(VoltageSourceInternalVariables::i);
      bus_offset_ = this->busOffset(VoltageSourceBuses::bus);

      std::vector<IdxT> voltage(num_phases_);
      std::vector<IdxT> current(num_phases_);
      std::iota(voltage.begin(), voltage.end(), u_offset_);
      std::iota(current.begin(), current.end(), i_offset_);

      auto& y = this->template addSubmodel<VectorFitT>(VoltageSourceSubmodels::y, data.Y);
      y.connectInput(VectorFitInputs::u, *this, voltage);
      y.connectOutput(VectorFitOutputs::y, *this, current);
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i_                  = requireInitialValue(data, InitialValues::i, num_phases_);
    }

    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::initialize()
    {
      const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus));
      if (!bus)
      {
        return 1;
      }
      const auto& v = bus->voltage();
      u_            = v;
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT peak  = std::numbers::sqrt2_v<RealT> * E_.getData()[phase];
        const RealT angle = phi_.getData()[phase];
        if (peak != ZERO<RealT> && std::abs(omega_ - v.omega) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, omega_))
        {
          Log::error() << this->id() << ": source and bus frequencies disagree\n";
          return 1;
        }
        const auto e     = std::polar(peak, angle);
        u_.values[phase] = (omega_ == ZERO<RealT> ? e.real() : e) - v.values[phase];
      }
      if (submodel(SubmodelsT::y).initialize(u_, current_) != 0 || !current_.matches(i_))
      {
        Log::error() << this->id() << ": source current disagrees with the terminal admittance\n";
        return 1;
      }
      return u_.initialize(this->y(InternalVariablesT::u), this->yp(InternalVariablesT::u)) || current_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i));
    }

    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        auto& u = state[this->variable_indices_[u_offset_ + phase]];
        auto& i = state[this->variable_indices_[i_offset_ + phase]];
        u.value = u_.values[phase];
        u.omega = u_.omega;
        u.scale = std::abs(u.value) + std::abs(state[this->variable_indices_[this->size() + bus_offset_ + phase]].value);
        i.value = current_.values[phase];
        i.omega = current_.omega;
        i.scale = std::abs(i.value);
        state[this->residual_indices_[this->size() + bus_offset_ + phase]].addCurrent(i.value, i.omega);
      }
      return 0;
    }

    /**
     * @brief Submodel `symbol`, the admittance operator.
     *
     * @param[in] symbol Submodel of the source.
     * @return The admittance operator.
     */
    template <typename scalar_type, typename index_type>
    typename VoltageSource<scalar_type, index_type>::VectorFitT& VoltageSource<scalar_type, index_type>::submodel(SubmodelsT symbol)
    {
      return ComponentT::template submodel<VectorFitT>(symbol);
    }

    /**
     * @brief Check the phase count, voltages, frequency and admittance dimensions.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks VoltageSource<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("VoltageSource");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(E_.getSize() == num_phases_ && phi_.getSize() == num_phases_, "E and phi must each have one value per phase");
      checks.check(omega_ >= ZERO<RealT>, "Angular frequency omega must be nonnegative");
      const RealT* E = E_.getData();
      for (IdxT phase = 0; phase < E_.getSize(); ++phase)
      {
        checks.check(E[phase] >= ZERO<RealT>, "RMS source voltages E must be nonnegative");
      }

      const auto& y = ComponentT::template submodel<VectorFitT>(VoltageSourceSubmodels::y);
      checks.check(y.numOutputs() == num_phases_ && y.numInputs() == num_phases_, "Admittance matrix Y must have one row and column per phase");
      return checks;
    }

    /**
     * @brief Set the voltage tolerances to those of the bus, and the current
     *        tolerances to `rel_tol` times the system power base over the bus
     *        base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto u = this->absoluteTolerance(VoltageSourceInternalVariables::u);
      const auto i = this->absoluteTolerance(VoltageSourceInternalVariables::i);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT v_tol  = this->externalTolerance(bus_offset_ + phase);
        const RealT v_base = v_tol / rel_tol;
        u[phase]           = v_tol;
        i[phase]           = rel_tol * this->va_system_base_ / v_base;
      }
      return 0;
    }

    /**
     * @brief Write the residuals of the branch voltage `u` and of the current
     *        `i`, to which the output of the admittance is added.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `u` from `u_offset_` and `i` from `i_offset_`.
     * @param[in] yp,wp Unused.
     * @param[in] w External values, the bus voltage from `bus_offset_`.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VoltageSource<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      const RealT* E     = E_.getData();
      const RealT* phi   = phi_.getData();
      const RealT  angle = omega_ * this->time();
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT source   = std::numbers::sqrt2_v<RealT> * E[phase] * std::cos(angle + phi[phase]);
        f[u_offset_ + phase] = -y[u_offset_ + phase] + source - w[bus_offset_ + phase];
        f[i_offset_ + phase] = -y[i_offset_ + phase];
      }
    }

    /**
     * @brief Write the current injection to the residual of the bus voltage.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i` from `i_offset_`.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, those of the bus from `bus_offset_`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VoltageSource<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[bus_offset_ + phase] = y[i_offset_ + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit
