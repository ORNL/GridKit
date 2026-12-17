/**
 * @file LineLumpedImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT lumped line.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <algorithm>
#include <numeric>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Connect the series impedance and optional shunt admittances.
     *
     * The series impedance reads the conductor currents `i12` and adds its
     * voltage response to their residuals. Each shunt reads the voltages at
     * its terminal and adds its currents to the bus balance.
     *
     * @param[in] data Phases, conductors, length and per-unit-length operators.
     */
    template <typename scalar_type, typename index_type>
    LineLumped<scalar_type, index_type>::LineLumped(const ModelDataT& data)
      : num_phases_(data.N),
        num_conductors_(data.K),
        dx_(data.dx),
        shunt_(!omitted(data.Yp))
    {
      for (const IdxT phase : data.conductors)
      {
        c_.push_back(phase - 1);
      }
      this->setLayout({num_conductors_}, {num_phases_, num_phases_}, {}, {});
      i12_offset_  = this->offset(LineLumpedInternalVariables::i12);
      bus1_offset_ = this->busOffset(LineLumpedBuses::bus1);
      bus2_offset_ = this->busOffset(LineLumpedBuses::bus2);

      std::vector<IdxT> i12(num_conductors_);
      std::vector<IdxT> v1;
      std::vector<IdxT> v2;
      std::iota(i12.begin(), i12.end(), i12_offset_);
      for (const IdxT phase : c_)
      {
        v1.push_back(this->local(LineLumpedBuses::bus1, phase));
        v2.push_back(this->local(LineLumpedBuses::bus2, phase));
      }

      auto& z = this->template addSubmodel<VectorFitT>(LineLumpedSubmodels::z, scaled(data.Zp, dx_));
      z.connectInput(VectorFitInputs::u, *this, i12);
      z.connectOutput(VectorFitOutputs::y, *this, i12);

      if (shunt_)
      {
        // Each shunt carries half of the line admittance, and its current leaves the bus
        const auto half = scaled(data.Yp, -dx_ / TWO<RealT>);
        auto&      y1   = this->template addSubmodel<VectorFitT>(LineLumpedSubmodels::y1, half);
        auto&      y2   = this->template addSubmodel<VectorFitT>(LineLumpedSubmodels::y2, half);
        y1.connectInput(VectorFitInputs::u, *this, v1);
        y1.connectOutput(VectorFitOutputs::y, *this, v1);
        y2.connectInput(VectorFitInputs::u, *this, v2);
        y2.connectOutput(VectorFitOutputs::y, *this, v2);
      }
      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      i12_                = requireInitialValue(data, InitialValues::i12, num_conductors_);
    }

    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::initialize()
    {
      const auto* bus1 = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus1));
      const auto* bus2 = modelCast<Bus<scalar_type, index_type>>(&this->connectedBus(BusesT::bus2));
      if (!bus1 || !bus2 || i12_.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12)) != 0)
      {
        return 1;
      }
      const auto&         v1 = bus1->voltage();
      const auto&         v2 = bus2->voltage();
      InitialValue<RealT> drop;
      if (submodel(SubmodelsT::z).initialize(i12_, drop) != 0)
      {
        return 1;
      }
      InitialValue<RealT> u1, u2;
      u1.omega = v1.omega;
      u2.omega = v2.omega;
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        const auto  phase = c_[k];
        const auto  a     = v1.values[phase];
        const auto  b     = v2.values[phase];
        const auto  z     = drop.values[k];
        const RealT scale = std::max({ONE<RealT>, std::abs(a), std::abs(b), std::abs(z)});
        const auto  dc    = (v1.omega == 0 ? a : 0) - (v2.omega == 0 ? b : 0) - (drop.omega == 0 ? z : 0);
        const auto  ac    = (v1.omega != 0 ? a : 0) - (v2.omega != 0 ? b : 0) - (drop.omega != 0 ? z : 0);
        if (!(std::max(std::abs(dc), std::abs(ac)) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
        {
          Log::error() << this->id() << ": inconsistent voltage drop on conductor " << k << '\n';
          return 1;
        }
        u1.values.push_back(a);
        u2.values.push_back(b);
      }
      if (shunt_ && (submodel(SubmodelsT::y1).initialize(u1, shunt1_) != 0 || submodel(SubmodelsT::y2).initialize(u2, shunt2_) != 0))
      {
        return 1;
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::initializeSignals(std::span<InitialState> state)
    {
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        const auto phase = c_[k];
        auto&      i     = state[this->variable_indices_[i12_offset_ + k]];
        auto&      v1    = state[this->residual_indices_[this->size() + bus1_offset_ + phase]];
        auto&      v2    = state[this->residual_indices_[this->size() + bus2_offset_ + phase]];
        i.value          = i12_.values[k];
        i.omega          = i12_.omega;
        i.scale          = std::abs(v1.value) + std::abs(v2.value);
        v1.addCurrent(-i.value, i.omega);
        v2.addCurrent(i.value, i.omega);
        if (shunt_)
        {
          v1.addCurrent(shunt1_.values[k], shunt1_.omega);
          v2.addCurrent(shunt2_.values[k], shunt2_.omega);
        }
      }
      return 0;
    }

    /**
     * @brief Submodel `symbol`, an impedance or admittance operator.
     *
     * @param[in] symbol Submodel of the line.
     * @return The operator.
     *
     * @throws std::invalid_argument for `y1` or `y2` of a line without `Yp`.
     */
    template <typename scalar_type, typename index_type>
    typename LineLumped<scalar_type, index_type>::VectorFitT& LineLumped<scalar_type, index_type>::submodel(SubmodelsT symbol)
    {
      return ComponentT::template submodel<VectorFitT>(symbol);
    }

    /**
     * @brief Check the conductor assignments, length and operator dimensions.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineLumped<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LineLumped");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(num_conductors_ > 0, "Number of conductors must be positive");
      checks.check(c_.size() == num_conductors_, "Specify one phase per conductor");

      bool              named = true;
      std::vector<bool> covered(num_phases_, false);
      for (const IdxT phase : c_)
      {
        if (phase < num_phases_)
        {
          covered[phase] = true;
        }
        else
        {
          named = false;
        }
      }
      checks.check(named, "Each conductor must reference a valid phase, numbered from 1");
      checks.check(std::ranges::all_of(covered, [](bool phase)
                                       { return phase; }),
                   "Every phase must have a conductor");
      checks.check(dx_ > ZERO<RealT>, "Segment length dx must be positive");

      const auto& z = ComponentT::template submodel<VectorFitT>(LineLumpedSubmodels::z);
      checks.check(z.numOutputs() == num_conductors_ && z.numInputs() == num_conductors_, "Series impedance Zp must have one row and column per conductor");
      if (shunt_)
      {
        const auto& y1 = ComponentT::template submodel<VectorFitT>(LineLumpedSubmodels::y1);
        checks.check(y1.numOutputs() == num_conductors_ && y1.numInputs() == num_conductors_, "Shunt admittance Yp must have one row and column per conductor");
      }
      return checks;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage of each conductor's phase at terminal 1.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The bus at `bus1` has set its tolerances with the same `rel_tol`.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const auto i12 = this->absoluteTolerance(LineLumpedInternalVariables::i12);
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const RealT v_base = this->externalTolerance(bus1_offset_ + c_[conductor]) / rel_tol;
        i12[conductor]     = rel_tol * this->va_system_base_ / v_base;
      }
      return 0;
    }

    /**
     * @brief Write the voltage across each conductor to the residual of its
     *        series current, to which the output of the impedance is added.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp,wp Unused.
     * @param[in] w External values, the bus voltages from `bus1_offset_` and `bus2_offset_`.
     * @param[out] f Internal residuals, those of `i12` from `i12_offset_`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineLumped<scalar_type, index_type>::internalResidual(const T*, const T*, const T* w, const T*, T* f) const
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const IdxT phase           = c_[conductor];
        f[i12_offset_ + conductor] = w[bus2_offset_ + phase] - w[bus1_offset_ + phase];
      }
    }

    /**
     * @brief Add the series current of each conductor to the residuals of the
     *        voltages of its phase.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i12` from `i12_offset_`.
     * @param[in] yp,w,wp Unused.
     * @param[in,out] f External residuals, those of the buses from `bus1_offset_` and `bus2_offset_`.
     *
     * @pre The residuals at the buses are zero on entry.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineLumped<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const IdxT phase         = c_[conductor];
        f[bus1_offset_ + phase] -= y[i12_offset_ + conductor];
        f[bus2_offset_ + phase] += y[i12_offset_ + conductor];
      }
    }
  } // namespace EMT
} // namespace GridKit
