/**
 * @file LoadZImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT impedance load.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Size the phase currents and the memory states of the impedance.
     *
     * @param[in] data Number of phases and impedance.
     */
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : z_(data.Z),
        num_phases_(data.N)
    {
      this->setLayout({num_phases_, z_.size()}, {num_phases_}, {});
      i_offset_   = this->offset(InternalVariablesT::i);
      z_offset_   = this->offset(InternalVariablesT::z);
      bus_offset_ = this->busOffset(BusesT::bus);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i_                  = requireInitialValue(data, InitialValues::i, num_phases_);
      if (const auto q = data.initial_values.find(InitialValues::q); q != data.initial_values.end())
      {
        q_ = q->second;
      }
    }

    /**
     * @brief Initialize the memory states from the current and stored charge and check the
     *        impedance voltage against the bus voltage.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      InitialValue<RealT> z;
      InitialValue<RealT> voltage;
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0
          || z_.initialize(i_, z, voltage, q_) != 0
          || z.initialize(this->y(InternalVariablesT::z), this->yp(InternalVariablesT::z)) != 0)
      {
        return 1;
      }
      for (auto& value : voltage.values)
      {
        value = -value;
      }
      if (!voltage.matches(this->connectedBus(BusesT::bus).initialVoltage()))
      {
        Log::error() << this->id() << ": current injection is inconsistent with the bus voltage and impedance\n";
        return 1;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus     = this->connectedBus(BusesT::bus);
      const auto& voltage = bus.initialVoltage();
      const IdxT  i       = this->residualIndex(InternalVariablesT::i);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        state[i + phase].scale = std::abs(voltage.values[phase]);
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
      }

      const auto scale = z_.residualScale(this->y(InternalVariablesT::z).data(), this->yp(InternalVariablesT::z).data(), i_);
      const IdxT z     = this->residualIndex(InternalVariablesT::z);
      for (IdxT entry = 0; entry < scale.size(); ++entry)
      {
        state[z + entry].scale = scale[entry];
      }
      return 0;
    }

    /**
     * @brief Check the phase count and the impedance.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadZ");
      checks.check(num_phases_ > 0, "Number of phases must be positive");

      checks.check(z_.numOutputs() == num_phases_ && z_.numInputs() == num_phases_, "Impedance matrix Z must have one row and column per phase");
      const auto z_checks = z_.verify();
      for (const auto& error : z_checks.errors())
      {
        checks.fail(error);
      }
      return checks;
    }

    /**
     * @brief Tag the memory states of the impedance and each current whose
     *        derivative it uses.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        this->tag_[i_offset_ + phase] = z_.usesDerivative(phase);
      }
      for (IdxT entry = 0; entry < z_.size(); ++entry)
      {
        this->tag_[z_offset_ + entry] = true;
      }
      return 0;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the bus base voltage, and scale the memory states of
     *        the impedance by them.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this load.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto  i   = this->absoluteTolerance(InternalVariablesT::i);
      const auto& bus = this->connectedBus(BusesT::bus);
      std::ranges::fill(i, rel_tol * this->va_system_base_ / bus.baseVoltage());
      z_.setAbsoluteTolerance(i.data(), this->absoluteTolerance(InternalVariablesT::z).data());
      return 0;
    }

    /**
     * @brief Write the sum of the bus voltage and the impedance voltage to
     *        the residual of `i`, and the residuals of the memory states.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, `i` from `i_offset_`
     *                 and the memory states from `z_offset_`.
     * @param[in] w External values, the bus voltage from `bus_offset_`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadZ<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[i_offset_ + phase] = w[bus_offset_ + phase];
      }
      z_.evaluate(y + z_offset_, yp + z_offset_, y + i_offset_, yp + i_offset_, f + z_offset_, f + i_offset_);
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
    void LoadZ<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[bus_offset_ + phase] = y[i_offset_ + phase];
      }
    }
  } // namespace EMT
} // namespace GridKit
