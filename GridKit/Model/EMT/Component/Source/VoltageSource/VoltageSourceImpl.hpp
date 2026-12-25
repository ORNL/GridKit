/**
 * @file VoltageSourceImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT sinusoidal voltage source.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <new>
#include <numbers>
#include <vector>

#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSource.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Size the branch voltages, the phase currents and the memory
     *        states of the terminal admittance.
     *
     * Omitted phase offsets are zero.
     *
     * @param[in] data Phases, source voltages, frequency and admittance.
     *
     * @throws std::bad_alloc if the phase parameters cannot be allocated.
     */
    template <typename scalar_type, typename index_type>
    VoltageSource<scalar_type, index_type>::VoltageSource(const ModelDataT& data)
      : admittance_(data.Y),
        num_phases_(data.N),
        omega_(data.omega)
    {
      IdxT num_offsets = data.phi.size();
      if (data.phi.empty())
      {
        num_offsets = num_phases_;
      }
      if (E_.resize(data.E.size()) != 0 || phi_.resize(num_offsets) != 0 || phi_.setToZero() != 0)
      {
        Log::error() << "EMT::VoltageSource: failed to allocate phase parameters\n";
        throw std::bad_alloc{};
      }
      std::ranges::copy(data.E, E_.getData());
      std::ranges::copy(data.phi, phi_.getData());

      this->setLayout({num_phases_, num_phases_, admittance_.size()}, {num_phases_}, {});
      u_offset_   = this->offset(InternalVariablesT::u);
      i_offset_   = this->offset(InternalVariablesT::i);
      y_offset_   = this->offset(InternalVariablesT::y);
      bus_offset_ = this->busOffset(BusesT::bus);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::u, InternalVariablesT::u);
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
    }

    template <typename scalar_type, typename index_type>
    void VoltageSource<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i_ = requireInitialValue(data, ModelDataT::InitialValues::i, num_phases_);
    }

    /**
     * @brief Check the phase count, voltages, frequency and admittance.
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

      checks.check(admittance_.numOutputs() == num_phases_ && admittance_.numInputs() == num_phases_, "Admittance matrix Y must have one row and column per phase");
      const auto admittance_checks = admittance_.verify();
      for (const auto& error : admittance_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Initialize the branch voltage and the memory states from the
     *        source and bus voltages, and check the current injection against
     *        the admittance.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::initialize()
    {
      const auto& v = this->connectedBus(BusesT::bus).initialVoltage();
      u_            = v;
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT peak = std::numbers::sqrt2_v<RealT> * E_.getData()[phase];
        if (peak > ZERO<RealT> && std::abs(omega_ - v.omega) > INITIAL_STATE_TOLERANCE<RealT> * std::max(ONE<RealT>, omega_))
        {
          Log::error() << this->id() << ": source and bus frequencies disagree\n";
          return 1;
        }
        std::complex<RealT> e = std::polar(peak, phi_.getData()[phase]);
        if (omega_ == ZERO<RealT>)
        {
          e = e.real();
        }
        u_.values[phase] = e - v.values[phase];
      }

      InitialValue<RealT> y;
      InitialValue<RealT> current;
      if (admittance_.initialize(u_, y, current) != 0
          || u_.initialize(this->y(InternalVariablesT::u), this->yp(InternalVariablesT::u)) != 0
          || i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0
          || y.initialize(this->y(InternalVariablesT::y), this->yp(InternalVariablesT::y)) != 0)
      {
        return 1;
      }
      if (!current.matches(i_))
      {
        Log::error() << this->id() << ": current injection is inconsistent with the bus voltage and admittance\n";
        return 1;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus     = this->connectedBus(BusesT::bus);
      const auto& voltage = bus.initialVoltage();
      const IdxT  u       = this->residualIndex(InternalVariablesT::u);
      const IdxT  i       = this->residualIndex(InternalVariablesT::i);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        state[u + phase].scale = std::abs(u_.values[phase]) + std::abs(voltage.values[phase]);
        state[i + phase].scale = std::abs(i_.values[phase]);
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
      }

      const auto scale = admittance_.residualScale(this->y(InternalVariablesT::y).data(), this->yp(InternalVariablesT::y).data(), u_);
      const IdxT y     = this->residualIndex(InternalVariablesT::y);
      for (IdxT entry = 0; entry < scale.size(); ++entry)
      {
        state[y + entry].scale = scale[entry];
      }
      return 0;
    }

    /**
     * @brief Tag the memory states of the admittance and each branch voltage
     *        whose derivative it uses.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        this->tag_[u_offset_ + phase] = admittance_.usesDerivative(phase);
      }
      for (IdxT entry = 0; entry < admittance_.size(); ++entry)
      {
        this->tag_[y_offset_ + entry] = true;
      }
      return 0;
    }

    /**
     * @brief Set the voltage tolerances to `rel_tol` times the bus base
     *        voltage and the current tolerances to `rel_tol` times the system
     *        power base over it, and scale the memory states of the admittance
     *        by the voltage tolerances.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this source.
     */
    template <typename scalar_type, typename index_type>
    int VoltageSource<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v_base = this->connectedBus(BusesT::bus).baseVoltage();
      const auto  u      = this->absoluteTolerance(InternalVariablesT::u);
      std::ranges::fill(u, rel_tol * v_base);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i), rel_tol * this->va_system_base_ / v_base);
      admittance_.setAbsoluteTolerance(u.data(), this->absoluteTolerance(InternalVariablesT::y).data());
      return 0;
    }

    /**
     * @brief Write the residuals of the branch voltage, of the current through
     *        the admittance and of the memory states.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, `u` from `u_offset_`,
     *                 `i` from `i_offset_` and the memory states from `y_offset_`.
     * @param[in] w External values, the bus voltage from `bus_offset_`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void VoltageSource<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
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
      admittance_.evaluate(y + y_offset_, yp + y_offset_, y + u_offset_, yp + u_offset_, f + y_offset_, f + i_offset_);
    }

    /**
     * @brief Write `i` to the residual of the bus voltage.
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
