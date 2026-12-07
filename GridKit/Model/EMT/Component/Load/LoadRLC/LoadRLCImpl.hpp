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

#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLC.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a parallel RLC load with `N` phases.
     *
     * Layout: internal variable `i_l` with one entry per phase that has an
     * inductor, bus `bus` of size `N`, and output `i` of size `N`.
     * `verify` reports invalid data.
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
     * @brief Check that `N` is positive, that `R`, `L` and `C` each have `N`
     *        entries when given, and that each entry given is positive and
     *        finite.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadRLC<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadRLC");
      checks.check(num_phases_ > 0, "N must be positive");
      checks.check(sizes_valid_, "R, L and C must each have N entries");
      checks.check(values_valid_, "each entry of R, L and C must be positive and finite");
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
