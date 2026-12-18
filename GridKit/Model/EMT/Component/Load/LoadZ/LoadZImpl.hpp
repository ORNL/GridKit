/**
 * @file LoadZImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT impedance load.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <numeric>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Connect the impedance operator to the phase currents.
     *
     * The operator reads the current injections `i` and adds its voltage
     * response to the residual of `i`.
     *
     * @param[in] data Number of phases and impedance.
     */
    template <typename scalar_type, typename index_type>
    LoadZ<scalar_type, index_type>::LoadZ(const ModelDataT& data)
      : num_phases_(data.N)
    {
      this->setLayout({num_phases_}, {num_phases_}, {}, {});
      i_offset_   = this->offset(LoadZInternalVariables::i);
      bus_offset_ = this->busOffset(LoadZBuses::bus);

      std::vector<IdxT> current(num_phases_);
      std::iota(current.begin(), current.end(), i_offset_);

      auto& z = this->template addSubmodel<VectorFitT>(LoadZSubmodels::z, data.Z);
      z.connectInput(VectorFitInputs::u, *this, current);
      z.connectOutput(VectorFitOutputs::y, *this, current);

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void LoadZ<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i_                  = requireInitialValue(data, InitialValues::i, num_phases_);
    }

    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initialize()
    {
      if (i_.initialize(this->y(InternalVariablesT::i), this->yp(InternalVariablesT::i)) != 0)
      {
        return 1;
      }
      InitialValue<RealT> voltage;
      if (submodel(SubmodelsT::z).initialize(i_, voltage) != 0)
      {
        return 1;
      }
      for (auto& value : voltage.values)
      {
        value = -value;
      }
      const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus));
      if (bus == nullptr || !voltage.matches(bus->voltage()))
      {
        Log::error() << this->id() << ": current injection is inconsistent with the bus voltage and impedance\n";
        return 1;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT entry = 0; entry < i_.values.size(); ++entry)
      {
        auto& row = state[this->variable_indices_[entry]];
        row.value = i_.values[entry];
        row.omega = i_.omega;
        row.scale = std::abs(state[this->variable_indices_[num_phases_ + bus_offset_ + entry]].value);
        state[this->residual_indices_[num_phases_ + entry]].addCurrent(row.value, row.omega);
      }
      return 0;
    }

    /**
     * @brief Submodel `symbol`, the impedance operator.
     *
     * @param[in] symbol Submodel of the load.
     * @return The impedance operator.
     */
    template <typename scalar_type, typename index_type>
    typename LoadZ<scalar_type, index_type>::VectorFitT& LoadZ<scalar_type, index_type>::submodel(SubmodelsT symbol)
    {
      return ComponentT::template submodel<VectorFitT>(symbol);
    }

    /**
     * @brief Check the phase count and the dimensions of the impedance matrix.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadZ");
      checks.check(num_phases_ > 0, "Number of phases must be positive");

      const auto& z = ComponentT::template submodel<VectorFitT>(LoadZSubmodels::z);
      checks.check(z.numOutputs() == num_phases_ && z.numInputs() == num_phases_, "Impedance matrix Z must have one row and column per phase");
      return checks;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the bus base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int LoadZ<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto i = this->absoluteTolerance(LoadZInternalVariables::i);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT v_base = this->externalTolerance(bus_offset_ + phase) / rel_tol;
        i[phase]           = rel_tol * this->va_system_base_ / v_base;
      }
      return 0;
    }

    /**
     * @brief Write the bus voltage to the residual of `i`.
     *
     * The output of the impedance submodel is added to the same residual.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp,wp Unused.
     * @param[in] w External values, the bus voltage from `bus_offset_`.
     * @param[out] f Internal residuals, those of `i` from `i_offset_`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadZ<scalar_type, index_type>::internalResidual(const T*, const T*, const T* w, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[i_offset_ + phase] = w[bus_offset_ + phase];
      }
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
