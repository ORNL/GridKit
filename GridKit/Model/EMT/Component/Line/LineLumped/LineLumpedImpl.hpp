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
#include <cmath>
#include <complex>
#include <vector>

#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Size the conductor currents and the memory states of the series
     *        impedance and of the shunt admittance at each terminal.
     *
     * @param[in] data Phases, conductors, length and per-unit-length operators.
     */
    template <typename scalar_type, typename index_type>
    LineLumped<scalar_type, index_type>::LineLumped(const ModelDataT& data)
      : checks_(checkData(data)),
        z_(scaled(data.Zp, data.dx)),
        shunt_(phaseShunt(data)),
        num_phases_(data.N),
        num_conductors_(data.K)
    {
      for (const IdxT phase : data.conductors)
      {
        c_.push_back(phase - 1);
      }
      this->setLayout({num_conductors_, z_.size(), shunt_.size(), shunt_.size()}, {num_phases_, num_phases_}, {});
      i12_offset_  = this->offset(InternalVariablesT::i12);
      z_offset_    = this->offset(InternalVariablesT::z);
      y1_offset_   = this->offset(InternalVariablesT::y1);
      y2_offset_   = this->offset(InternalVariablesT::y2);
      bus1_offset_ = this->busOffset(BusesT::bus1);
      bus2_offset_ = this->busOffset(BusesT::bus2);
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /**
     * @brief Check the conductor assignments, length and operator dimensions.
     *
     * @param[in] data Data of the line.
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineLumped<scalar_type, index_type>::checkData(const ModelDataT& data)
    {
      Model::ConfigurationChecks checks("LineLumped");
      checks.check(data.N > 0, "Number of phases must be positive");
      checks.check(data.K > 0, "Number of conductors must be positive");
      checks.check(data.conductors.size() == data.K, "Specify one phase per conductor");

      bool              named = true;
      std::vector<bool> covered(data.N, false);
      for (const IdxT phase : data.conductors)
      {
        if (phase > 0 && phase <= data.N)
        {
          covered[phase - 1] = true;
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
      checks.check(data.dx > ZERO<RealT>, "Segment length dx must be positive");

      const auto check = [&](const VectorFitData<RealT, IdxT>& parameter, std::string_view message)
      {
        const VectorFitT transfer(parameter);
        checks.check(transfer.numOutputs() == data.K && transfer.numInputs() == data.K, message);
        const auto transfer_checks = transfer.verify();
        for (const auto& error : transfer_checks.errors())
        {
          checks.fail(error);
        }
      };
      check(data.Zp, "Series impedance Zp must have one row and column per conductor");
      if (!omitted(data.Yp))
      {
        check(data.Yp, "Shunt admittance Yp must have one row and column per conductor");
      }
      return checks;
    }

    /**
     * @brief Shunt admittance between phases at one terminal.
     *
     * The conductors of a phase share its voltage, so the admittances between
     * them add. Each terminal carries half of the line admittance, and its
     * current leaves the bus.
     *
     * @param[in] data Data of the line.
     * @return `-dx / 2` times `Yp`, summed over the conductors of each phase.
     *         Empty for a line without `Yp`.
     *
     * @pre `checks_` holds the checks of `data`. The admittance is empty if any failed.
     */
    template <typename scalar_type, typename index_type>
    VectorFitData<typename LineLumped<scalar_type, index_type>::RealT, index_type> LineLumped<scalar_type, index_type>::phaseShunt(const ModelDataT& data) const
    {
      VectorFitData<RealT, IdxT> shunt;
      if (omitted(data.Yp) || !checks_.passed())
      {
        return shunt;
      }

      const auto half = scaled(data.Yp, -data.dx / TWO<RealT>);
      shunt.poles     = half.poles;
      shunt.D.assign(data.N, std::vector<RealT>(data.N));
      shunt.E.assign(data.N, std::vector<RealT>(data.N));
      shunt.residues.assign(data.N, std::vector(data.N, std::vector<Pair<RealT>>(half.poles.size())));
      for (IdxT row = 0; row < data.K; ++row)
      {
        for (IdxT column = 0; column < data.K; ++column)
        {
          const IdxT output = data.conductors[row] - 1;
          const IdxT input  = data.conductors[column] - 1;
          if (!half.D.empty())
          {
            shunt.D[output][input] += half.D[row][column];
          }
          if (!half.E.empty())
          {
            shunt.E[output][input] += half.E[row][column];
          }
          for (size_t pole = 0; pole < half.poles.size(); ++pole)
          {
            shunt.residues[output][input][pole][0] += half.residues[row][column][pole][0];
            shunt.residues[output][input][pole][1] += half.residues[row][column][pole][1];
          }
        }
      }
      return shunt;
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i12, InternalVariablesT::i12);
    }

    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      i12_ = requireInitialValue(data, ModelDataT::InitialValues::i12, num_conductors_);
    }

    /// @return The failed checks.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineLumped<scalar_type, index_type>::verify() const
    {
      return checks_;
    }

    /**
     * @brief Initialize the memory states from the series current and the bus
     *        voltages, and check the voltage drop along each conductor.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::initialize()
    {
      const auto&         v1 = this->connectedBus(BusesT::bus1).initialVoltage();
      const auto&         v2 = this->connectedBus(BusesT::bus2).initialVoltage();
      InitialValue<RealT> z;
      InitialValue<RealT> drop;
      if (i12_.initialize(this->y(InternalVariablesT::i12), this->yp(InternalVariablesT::i12)) != 0
          || z_.initialize(i12_, z, drop) != 0
          || z.initialize(this->y(InternalVariablesT::z), this->yp(InternalVariablesT::z)) != 0)
      {
        return 1;
      }

      if (shunt_.numInputs() > 0)
      {
        InitialValue<RealT> y1;
        InitialValue<RealT> y2;
        if (shunt_.initialize(v1, y1, shunt1_) != 0
            || shunt_.initialize(v2, y2, shunt2_) != 0
            || y1.initialize(this->y(InternalVariablesT::y1), this->yp(InternalVariablesT::y1)) != 0
            || y2.initialize(this->y(InternalVariablesT::y2), this->yp(InternalVariablesT::y2)) != 0)
        {
          return 1;
        }
      }

      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        // Constants and sinusoids balance separately
        std::complex<RealT> dc{};
        std::complex<RealT> ac{};
        RealT               scale = ONE<RealT>;
        const auto          add   = [&](std::complex<RealT> value, RealT omega)
        {
          auto* sum = &dc;
          if (omega > ZERO<RealT>)
          {
            sum = &ac;
          }
          *sum  += value;
          scale  = std::max(scale, std::abs(value));
        };
        add(v1.values[c_[conductor]], v1.omega);
        add(-v2.values[c_[conductor]], v2.omega);
        add(-drop.values[conductor], drop.omega);
        if (!(std::max(std::abs(dc), std::abs(ac)) <= INITIAL_STATE_TOLERANCE<RealT> * scale))
        {
          Log::error() << this->id() << ": inconsistent voltage drop on conductor " << conductor + 1 << '\n';
          return 1;
        }
      }
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& bus1 = this->connectedBus(BusesT::bus1);
      const auto& bus2 = this->connectedBus(BusesT::bus2);
      const auto& v1   = bus1.initialVoltage();
      const auto& v2   = bus2.initialVoltage();
      const IdxT  i12  = this->residualIndex(InternalVariablesT::i12);
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const IdxT phase             = c_[conductor];
        state[i12 + conductor].scale = std::abs(v1.values[phase]) + std::abs(v2.values[phase]);
        state[bus1.balance() + phase].addCurrent(-i12_.values[conductor], i12_.omega);
        state[bus2.balance() + phase].addCurrent(i12_.values[conductor], i12_.omega);
      }

      const auto setScale = [&](const VectorFitT& transfer, InternalVariablesT variable, const InitialValue<RealT>& input)
      {
        const auto scale = transfer.residualScale(this->y(variable).data(), this->yp(variable).data(), input);
        const IdxT first = this->residualIndex(variable);
        for (IdxT entry = 0; entry < scale.size(); ++entry)
        {
          state[first + entry].scale = scale[entry];
        }
      };
      setScale(z_, InternalVariablesT::z, i12_);

      if (shunt_.numInputs() > 0)
      {
        setScale(shunt_, InternalVariablesT::y1, v1);
        setScale(shunt_, InternalVariablesT::y2, v2);
        for (IdxT phase = 0; phase < num_phases_; ++phase)
        {
          state[bus1.balance() + phase].addCurrent(shunt1_.values[phase], shunt1_.omega);
          state[bus2.balance() + phase].addCurrent(shunt2_.values[phase], shunt2_.omega);
        }
      }
      return 0;
    }

    /**
     * @brief Tag the memory states, and each current and bus voltage whose
     *        derivative an operator uses.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::tagDifferentiable()
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        this->tag_[i12_offset_ + conductor] = z_.usesDerivative(conductor);
      }
      for (IdxT entry = z_offset_; entry < this->size(); ++entry)
      {
        this->tag_[entry] = true;
      }
      for (IdxT phase = 0; phase < shunt_.numInputs(); ++phase)
      {
        this->external_tag_[bus1_offset_ + phase] = shunt_.usesDerivative(phase);
        this->external_tag_[bus2_offset_ + phase] = shunt_.usesDerivative(phase);
      }
      return 0;
    }

    /**
     * @brief Set the current tolerances to `rel_tol` times the system power
     *        base over the base voltage at terminal 1, and scale the memory
     *        states by the tolerances of their currents and bus voltages.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this line.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v1_base = this->connectedBus(BusesT::bus1).baseVoltage();
      const RealT v2_base = this->connectedBus(BusesT::bus2).baseVoltage();
      const auto  i12     = this->absoluteTolerance(InternalVariablesT::i12);
      std::ranges::fill(i12, rel_tol * this->va_system_base_ / v1_base);
      z_.setAbsoluteTolerance(i12.data(), this->absoluteTolerance(InternalVariablesT::z).data());

      const std::vector<RealT> v1(num_phases_, rel_tol * v1_base);
      const std::vector<RealT> v2(num_phases_, rel_tol * v2_base);
      shunt_.setAbsoluteTolerance(v1.data(), this->absoluteTolerance(InternalVariablesT::y1).data());
      shunt_.setAbsoluteTolerance(v2.data(), this->absoluteTolerance(InternalVariablesT::y2).data());
      return 0;
    }

    /**
     * @brief Write the sum of the voltage across each conductor and its
     *        impedance voltage to the residual of its series current, and the
     *        residuals of the memory states.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y,yp Internal values and derivatives, `i12` from
     *                 `i12_offset_` and the memory states from `z_offset_`,
     *                 `y1_offset_` and `y2_offset_`.
     * @param[in] w External values, the bus voltages from `bus1_offset_` and `bus2_offset_`.
     * @param[in] wp Unused.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineLumped<scalar_type, index_type>::internalResidual(const T* y, const T* yp, const T* w, const T*, T* f) const
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const IdxT phase           = c_[conductor];
        f[i12_offset_ + conductor] = w[bus2_offset_ + phase] - w[bus1_offset_ + phase];
      }
      z_.evaluate(y + z_offset_, yp + z_offset_, y + i12_offset_, yp + i12_offset_, f + z_offset_, f + i12_offset_);
      shunt_.stateResidual(y + y1_offset_, yp + y1_offset_, w + bus1_offset_, f + y1_offset_);
      shunt_.stateResidual(y + y2_offset_, yp + y2_offset_, w + bus2_offset_, f + y2_offset_);
    }

    /**
     * @brief Add the series current of each conductor and the shunt currents
     *        to the residuals of the bus voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, `i12` from `i12_offset_` and the memory
     *              states from `y1_offset_` and `y2_offset_`.
     * @param[in] yp Unused.
     * @param[in] w,wp External values and derivatives, the bus voltages from
     *                 `bus1_offset_` and `bus2_offset_`.
     * @param[in,out] f External residuals, those of the buses from `bus1_offset_` and `bus2_offset_`.
     *
     * @pre The residuals at the buses are zero on entry.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    void LineLumped<scalar_type, index_type>::externalResidual(const T* y, const T*, const T* w, const T* wp, T* f) const
    {
      for (IdxT conductor = 0; conductor < num_conductors_; ++conductor)
      {
        const IdxT phase         = c_[conductor];
        f[bus1_offset_ + phase] -= y[i12_offset_ + conductor];
        f[bus2_offset_ + phase] += y[i12_offset_ + conductor];
      }
      shunt_.output(y + y1_offset_, w + bus1_offset_, wp + bus1_offset_, f + bus1_offset_);
      shunt_.output(y + y2_offset_, w + bus2_offset_, wp + bus2_offset_, f + bus2_offset_);
    }
  } // namespace EMT
} // namespace GridKit
