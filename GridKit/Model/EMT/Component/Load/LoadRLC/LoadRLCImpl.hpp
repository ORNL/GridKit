/**
 * @file LoadRLCImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT parallel RLC load.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <new>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Define a current output per phase and one state per inductor.
     */
    template <typename scalar_type, typename index_type>
    LoadRLC<scalar_type, index_type>::LoadRLC(const ModelDataT& data)
      : num_phases_(data.N),
        i_l_(data.N, INVALID_INDEX<IdxT>)
    {
      const auto read = [this](const auto& branches, auto& values)
      {
        if (values.resize(num_phases_) != 0)
        {
          throw std::bad_alloc{};
        }
        if (!branches)
        {
          return;
        }
        sizes_valid_ &= branches->size() == num_phases_;
        for (IdxT phase = 0; phase < branches->size(); ++phase)
        {
          if (const auto value = (*branches)[phase])
          {
            const bool valid  = *value > ZERO<RealT> && std::isfinite(*value) && std::isfinite(ONE<RealT> / *value);
            values_valid_    &= valid;
            if (valid && phase < num_phases_)
            {
              values.getData()[phase] = *value;
            }
          }
        }
      };
      read(data.R, G_);
      read(data.L, L_);
      read(data.C, C_);

      IdxT inductors = 0;
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        auto& resistance = G_.getData()[phase];
        if (resistance > ZERO<RealT>)
        {
          resistance = ONE<RealT> / resistance;
        }
        if (L_.getData()[phase] > ZERO<RealT>)
        {
          i_l_[phase] = inductors++;
        }
      }
      this->setLayout({inductors}, {num_phases_}, {}, {num_phases_});
      bus_offset_ = this->busOffset(BusesT::bus);
      i_l_offset_ = this->offset(InternalVariablesT::i_l);
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void LoadRLC<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i_                  = requireInitialValue(data, InitialValues::i, num_phases_);
    }

    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::initialize()
    {
      const auto* bus = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus));
      if (!bus || i_.values.size() != num_phases_)
      {
        return 1;
      }
      const auto&               v = bus->voltage();
      const std::complex<RealT> s{0, v.omega};
      current_ = v;
      InitialValue<RealT> i_l;
      i_l.omega = v.omega;
      for (IdxT k = 0; k < num_phases_; ++k)
      {
        current_.values[k] = -(G_.getData()[k] + s * C_.getData()[k]) * v.values[k];
        if (i_l_[k] != INVALID_INDEX<IdxT>)
        {
          if (v.omega == ZERO<RealT> && std::abs(v.values[k]) > INITIAL_STATE_TOLERANCE<RealT>)
          {
            return 1;
          }
          const auto inductor = v.omega == ZERO<RealT> ? i_.values[k] : -v.values[k] / (s * L_.getData()[k]);
          i_l.values.push_back(inductor);
          current_.values[k] += inductor;
        }
      }
      return !current_.matches(i_) || i_l.initialize(this->y(InternalVariablesT::i_l), this->yp(InternalVariablesT::i_l));
    }

    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < num_phases_; ++k)
      {
        auto& bus = state[this->residual_indices_[this->size() + bus_offset_ + k]];
        bus.addCurrent(current_.values[k], current_.omega);
        if (i_l_[k] != INVALID_INDEX<IdxT>)
        {
          const auto index = i_l_offset_ + i_l_[k];
          auto&      row   = state[this->variable_indices_[index]];
          row.omega        = current_.omega;
          row.value        = {this->y_.getData()[index], row.omega == ZERO<RealT> ? ZERO<RealT> : -this->yp_.getData()[index] / row.omega};
          row.scale        = std::abs(bus.value);
        }
      }
      this->initializeOutput(state, OutputsT::i, current_);
      return 0;
    }

    /**
     * @brief Current injection of phase `phase` into the bus: the inductor
     *        current, less the resistor and capacitor currents.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    T LoadRLC<scalar_type, index_type>::current(IdxT phase, const T* y, const T* w, const T* wp) const
    {
      const auto bus       = bus_offset_ + phase;
      T          injection = -(G_.getData()[phase] * w[bus] + C_.getData()[phase] * wp[bus]);
      if (i_l_[phase] != INVALID_INDEX<IdxT>)
      {
        injection += y[i_l_offset_ + i_l_[phase]];
      }
      return injection;
    }

    /**
     * @brief Check the phase count and the supplied branch values.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadRLC<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadRLC");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(sizes_valid_, "Each supplied R, L or C array must have one entry per phase");
      checks.check(values_valid_, "Each supplied resistance, inductance and capacitance must be positive and finite");
      return checks;
    }

    /**
     * @brief Tag `i_l`, and the bus voltage of each phase with a capacitor,
     *        as differential.
     *
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::tagDifferentiable()
    {
      std::fill(this->tag_.begin(), this->tag_.end(), true);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        this->external_tag_[bus_offset_ + phase] = C_.getData()[phase] > ZERO<RealT>;
      }
      return 0;
    }

    /**
     * @brief Set the tolerances of the inductor currents and of the load
     *        current to `rel_tol` times the system power base over the bus
     *        base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto i   = this->outputTolerance(LoadRLCOutputs::i);
      const auto i_l = this->absoluteTolerance(InternalVariablesT::i_l);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        const RealT v_base = this->externalTolerance(bus_offset_ + phase) / rel_tol;
        i[phase]           = rel_tol * this->va_system_base_ / v_base;
        if (i_l_[phase] != INVALID_INDEX<IdxT>)
        {
          i_l[i_l_[phase]] = i[phase];
        }
      }
      return 0;
    }

    /**
     * @brief Write the inductor equation of each phase that has an inductor.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadRLC<scalar_type, index_type>::internalResidual(const T*, const T* yp, const T* w, const T*, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        if (i_l_[phase] != INVALID_INDEX<IdxT>)
        {
          const IdxT index = i_l_offset_ + i_l_[phase];
          f[index]         = L_.getData()[phase] * yp[index] + w[bus_offset_ + phase];
        }
      }
    }

    /**
     * @brief Write the load current to the residual of the bus voltage.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadRLC<scalar_type, index_type>::externalResidual(const T* y, const T*, const T* w, const T* wp, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[bus_offset_ + phase] = current(phase, y, w, wp);
      }
    }

    /**
     * @brief Write the load current `i`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadRLC<scalar_type, index_type>::output(OutputsT, const T* y, const T*, const T* w, const T* wp, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[phase] = current(phase, y, w, wp);
      }
    }
  } // namespace EMT
} // namespace GridKit
