/**
 * @file LineLumpedImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT lumped line.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <format>

#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Line/LineLumped/LineLumped.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFitImpl.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct a polyphase lumped line.
     * @param[in] data Model parameters and identity.
     * @post The two shunts have separate memory and share their coefficients.
     */
    template <typename scalar_type, typename index_type>
    LineLumped<scalar_type, index_type>::LineLumped(const ModelDataT& data)
      : dx_(Model::ParameterReader(data, "LineLumped")
                .readReal(ModelDataT::Parameters::dx)
                .value_or(ZERO<RealT>)),
        z_(Model::ParameterReader(data, "LineLumped")
               .template read<VectorFitData<RealT, IdxT>>(ModelDataT::Parameters::Zp)
               .value_or(VectorFitData<RealT, IdxT>{}),
           -dx_),
        monitor_(std::make_unique<MonitorT>(data))
    {
      initializeParameters(data);

      const IdxT k          = num_conductors_;
      const IdxT shunt_size = shunt_ ? shunt_->size() : 0;
      z_offset_             = k;
      y1_offset_            = z_offset_ + z_.size();
      y2_offset_            = y1_offset_ + shunt_size;
      size_                 = y2_offset_ + shunt_size;

      // Each terminal reads one voltage per conductor and injects one current.
      this->w_size_ = 2 * k;
      this->h_size_ = 2 * k;
      auto& bus1    = this->buses_[LineLumpedBuses::bus1];
      auto& bus2    = this->buses_[LineLumpedBuses::bus2];
      bus1          = {.voltage = 0, .current = 0, .phases = conductors_};
      bus2          = {.voltage = k, .current = k, .phases = conductors_};
      if (shunt_)
      {
        bus1.derivative = 2 * k;
        bus2.derivative = 3 * k;
        this->w_size_   = 4 * k;
      }
      this->outputs_[LineLumpedSignalOutputs::i12] = {0, k};

      initializeMonitor();
    }

    template <typename scalar_type, typename index_type>
    LineLumped<scalar_type, index_type>::~LineLumped() = default;

    /**
     * @brief Read the case parameters.
     * @param[in] data Model data in local order.
     */
    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT = typename ModelDataT::Parameters;

      const Model::ParameterReader reader(data, "LineLumped");

      num_phases_     = reader.readInteger(ParameterT::num_phases).value_or(num_phases_);
      num_conductors_ = reader.readInteger(ParameterT::num_conductors).value_or(num_conductors_);
      conductors_     = reader.template read<std::vector<IdxT>>(ParameterT::conductors)
                        .value_or(conductors_);

      if (const auto shunt = reader.template read<VectorFitData<RealT, IdxT>>(ParameterT::Yp))
      {
        shunt_.emplace(*shunt, -HALF<RealT> * dx_);
      }
    }

    /// Read the initial current in local order.
    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::setInitialValues(const DeviceState<RealT>& state)
    {
      const Model::InitialValueReader<ModelDataT, DeviceState<RealT>> values(state, MANIFEST);
      i12_ = values.read(ModelDataT::InitialValues::i12).value();
    }

    /// Check terminal widths, conductor assignments and operator dimensions.
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LineLumped<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LineLumped");
      bus_ports_.verify(checks, {num_phases_, num_phases_});
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(num_conductors_ > 0, "Number of conductors must be positive");
      const auto valid = [this](IdxT phase)
      {
        return phase >= 1 && phase <= num_phases_;
      };
      checks.check(conductors_.size() == num_conductors_
                       && std::ranges::all_of(conductors_, valid),
                   "conductors must have one phase, from 1 to N, per conductor");
      for (IdxT phase = 1; phase <= num_phases_; ++phase)
      {
        checks.check(std::ranges::find(conductors_, phase) != conductors_.end(),
                     std::format("Phase {} must have a conductor", phase));
      }
      checks.check(dx_ > ZERO<RealT>, "Segment length dx must be positive");
      checks.check(z_.numOutputs() == num_conductors_ && z_.numInputs() == num_conductors_,
                   "Series impedance Zp must have one row and column per conductor");
      const auto z_checks = z_.verify();
      for (const auto& error : z_checks.errors())
      {
        checks.fail(error);
      }
      if (shunt_)
      {
        checks.check(shunt_->numOutputs() == num_conductors_
                         && shunt_->numInputs() == num_conductors_,
                     "Shunt admittance Yp must have one row and column per conductor");
        const auto shunt_checks = shunt_->verify();
        for (const auto& error : shunt_checks.errors())
        {
          checks.fail(error);
        }
      }
      return checks;
    }

    /**
     * @brief Initialize the series and shunt memory and check each conductor drop.
     * @pre The terminals are connected and the model vectors are bound.
     * @return 0 on success, negative for missing or inconsistent data.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::initialize()
    {
      const auto v1 = bus_ports_[LineLumpedBuses::bus1].initialVoltage(conductors_);
      const auto v2 = bus_ports_[LineLumpedBuses::bus2].initialVoltage(conductors_);
      if (v1.values.size() != num_conductors_ || v2.values.size() != num_conductors_)
      {
        Log::error() << "LineLumped: missing initial terminal voltages\n";
        return -1;
      }

      InitialValue<RealT> z;
      InitialValue<RealT> drop;
      if (const int status = this->initializeVariables(0, num_conductors_, i12_))
      {
        return status;
      }
      if (const int status = z_.initialize(i12_, z, drop))
      {
        return status;
      }
      if (const int status = this->initializeVariables(z_offset_, z_.size(), z))
      {
        return status;
      }

      // The series operator includes -dx. Balance DC and AC voltages independently.
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        const RealT scale = std::max({ONE<RealT>,
                                      magnitude(v1.values[k]),
                                      magnitude(v2.values[k]),
                                      magnitude(drop.values[k])});
        for (const RealT omega : {v1.omega, v2.omega, drop.omega})
        {
          const auto at = [k, omega](const InitialValue<RealT>& voltage)
          {
            return voltage.sameFrequency(omega) ? voltage.values[k] : Pair<RealT>{};
          };
          const auto  a     = at(v1);
          const auto  b     = at(v2);
          const auto  d     = at(drop);
          const RealT error = std::hypot(a[0] - b[0] + d[0], a[1] - b[1] + d[1]);
          if (!std::isfinite(scale) || !std::isfinite(error)
              || error > INITIAL_STATE_TOLERANCE<RealT> * scale)
          {
            Log::error() << "LineLumped: inconsistent voltage drop on conductor "
                         << k + 1 << '\n';
            return -1;
          }
        }
      }

      if (shunt_)
      {
        InitialValue<RealT> y1;
        InitialValue<RealT> y2;
        InitialValue<RealT> current;
        if (const int status = shunt_->initialize(v1, y1, current))
        {
          return status;
        }
        if (const int status = shunt_->initialize(v2, y2, current))
        {
          return status;
        }
        if (const int status = this->initializeVariables(y1_offset_, shunt_->size(), y1))
        {
          return status;
        }
        if (const int status = this->initializeVariables(y2_offset_, shunt_->size(), y2))
        {
          return status;
        }
      }
      return 0;
    }

    /**
     * @brief Scale current and memory tolerances using their respective input bases.
     * @param[in] rel_tol Relative solver tolerance.
     * @return Status of the tolerance vector update.
     */
    template <typename scalar_type, typename index_type>
    int LineLumped<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      const RealT v1_base = bus_ports_[LineLumpedBuses::bus1].baseVoltage();
      auto*       abs_tol = abs_tol_.getData();
      std::fill_n(abs_tol, num_conductors_, rel_tol * this->va_system_base_ / v1_base);
      z_.setAbsoluteTolerance(abs_tol, abs_tol + z_offset_);
      if (shunt_)
      {
        const RealT              v2_base = bus_ports_[LineLumpedBuses::bus2].baseVoltage();
        const std::vector<RealT> v1(num_conductors_, rel_tol * v1_base);
        const std::vector<RealT> v2(num_conductors_, rel_tol * v2_base);
        shunt_->setAbsoluteTolerance(v1.data(), abs_tol + y1_offset_);
        shunt_->setAbsoluteTolerance(v2.data(), abs_tol + y2_offset_);
      }
      return abs_tol_.setDataUpdated();
    }

    /**
     * @brief Evaluate conductor voltage drops and operator memory equations.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Series currents followed by series and shunt memory states.
     * @param[in] yp Time derivatives of y.
     * @param[in] w Terminal voltages in conductor order, then derivatives if shunted.
     * @param[out] f Voltage balances followed by memory residuals.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LineLumped<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y,
        const value_type* yp,
        const value_type* w,
        value_type*       f) const
    {
      const auto* v1 = w;
      const auto* v2 = w + num_conductors_;
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        f[k] = v1[k] - v2[k];
      }
      z_.evaluate(y + z_offset_, yp + z_offset_, y, yp, f + z_offset_, f);
      if (shunt_)
      {
        shunt_->stateResidual(y + y1_offset_, yp + y1_offset_, v1, f + y1_offset_);
        shunt_->stateResidual(y + y2_offset_, yp + y2_offset_, v2, f + y2_offset_);
      }
      return 0;
    }

    /**
     * @brief Inject series and shunt currents at both terminals.
     * @tparam value_type Scalar or dependency-tracking variable.
     * @param[in] y Series currents followed by series and shunt memory states.
     * @param[in] w Terminal voltages and derivatives for shunt currents.
     * @param[out] h Injections at terminal 1, then terminal 2, in conductor order.
     * @return 0 on success.
     */
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    int LineLumped<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y,
        const value_type*,
        const value_type* w,
        value_type*       h) const
    {
      auto* i1 = h;
      auto* i2 = h + num_conductors_;
      for (IdxT k = 0; k < num_conductors_; ++k)
      {
        i1[k] = -y[k];
        i2[k] = y[k];
      }
      if (shunt_)
      {
        const auto* v1  = w;
        const auto* v2  = v1 + num_conductors_;
        const auto* dv1 = v2 + num_conductors_;
        const auto* dv2 = dv1 + num_conductors_;
        shunt_->output(y + y1_offset_, v1, dv1, i1);
        shunt_->output(y + y2_offset_, v2, dv2, i2);
      }
      return 0;
    }

    /// Return the monitor of this device.
    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* LineLumped<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    /// Register the series currents in conductor order.
    template <typename scalar_type, typename index_type>
    void LineLumped<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i12, num_conductors_, [this](IdxT conductor)
                    { return y_.getData()[conductor]; });
    }
  } // namespace EMT
} // namespace GridKit
