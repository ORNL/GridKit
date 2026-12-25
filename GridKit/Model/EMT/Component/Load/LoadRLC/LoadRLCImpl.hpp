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
#include <complex>
#include <new>

#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Size one current per inductor.
     *
     * @param[in] data Number of phases and branch values.
     *
     * @throws std::bad_alloc if the branch values cannot be allocated.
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
      this->setLayout({inductors}, {num_phases_}, {});
      bus_offset_ = this->busOffset(BusesT::bus);
      i_l_offset_ = this->offset(InternalVariablesT::i_l);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void LoadRLC<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i_l, InternalVariablesT::i_l);
      this->setMonitor(MonitorableVariablesT::i, num_phases_, [this](IdxT phase)
                       {
                         const auto& bus = this->connectedBus(BusesT::bus);
                         return current(phase, this->y_.getData(), bus.y().getData(), bus.yp().getData()); });
    }

    template <typename scalar_type, typename index_type>
    void LoadRLC<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i_ = requireInitialValue(data, ModelDataT::InitialValues::i, num_phases_);
    }

    /**
     * @brief Initialize the inductor currents and check the load current
     *        against the branches at the bus voltage.
     *
     * The bus voltage gives the current of an inductor, except at DC, where
     * the load current does.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::initialize()
    {
      const auto&               v = this->connectedBus(BusesT::bus).initialVoltage();
      const std::complex<RealT> s{ZERO<RealT>, v.omega};
      InitialValue<RealT>       i_l;
      InitialValue<RealT>       injection = v;
      i_l.omega                           = v.omega;
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        injection.values[phase] = -(G_.getData()[phase] + s * C_.getData()[phase]) * v.values[phase];
        if (i_l_[phase] != INVALID_INDEX<IdxT>)
        {
          auto inductor = i_.values[phase];
          if (v.omega > ZERO<RealT>)
          {
            inductor = -v.values[phase] / (s * L_.getData()[phase]);
          }
          i_l.values.push_back(inductor);
          injection.values[phase] += inductor;
        }
      }
      if (!injection.matches(i_))
      {
        Log::error() << this->id() << ": current injection is inconsistent with the bus voltage and branches\n";
        return 1;
      }
      return i_l.initialize(this->y(InternalVariablesT::i_l), this->yp(InternalVariablesT::i_l));
    }

    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus     = this->connectedBus(BusesT::bus);
      const auto& voltage = bus.initialVoltage();
      const IdxT  i_l     = this->residualIndex(InternalVariablesT::i_l);
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        state[bus.balance() + phase].addCurrent(i_.values[phase], i_.omega);
        if (i_l_[phase] != INVALID_INDEX<IdxT>)
        {
          state[i_l + i_l_[phase]].scale = std::abs(voltage.values[phase]);
        }
      }
      return 0;
    }

    /**
     * @brief Current injection of phase `phase` into the bus: the inductor
     *        current, less the resistor and capacitor currents.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] phase Phase of the load.
     * @param[in] y Internal values, `i_l` from `i_l_offset_`.
     * @param[in] v,vp Bus voltage and its derivative.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    T LoadRLC<scalar_type, index_type>::current(IdxT phase, const T* y, const T* v, const T* vp) const
    {
      T injection = -(G_.getData()[phase] * v[phase] + C_.getData()[phase] * vp[phase]);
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
     * @brief Set the tolerances of the inductor currents to `rel_tol` times
     *        the system power base over the bus base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this load.
     */
    template <typename scalar_type, typename index_type>
    int LoadRLC<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto& bus = this->connectedBus(BusesT::bus);
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::i_l), rel_tol * this->va_system_base_ / bus.baseVoltage());
      return 0;
    }

    /**
     * @brief Write the inductor equation of each phase that has an inductor.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,wp Unused.
     * @param[in] yp Internal derivatives, `i_l` from `i_l_offset_`.
     * @param[in] w External values, the bus voltage from `bus_offset_`.
     * @param[out] f Internal residuals, at the indices of `yp`.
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
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i_l` from `i_l_offset_`.
     * @param[in] yp Unused.
     * @param[in] w,wp External values and derivatives, the bus voltage from `bus_offset_`.
     * @param[out] f External residuals, those of the bus from `bus_offset_`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LoadRLC<scalar_type, index_type>::externalResidual(const T* y, const T*, const T* w, const T* wp, T* f) const
    {
      for (IdxT phase = 0; phase < num_phases_; ++phase)
      {
        f[bus_offset_ + phase] = current(phase, y, w + bus_offset_, wp + bus_offset_);
      }
    }
  } // namespace EMT
} // namespace GridKit
