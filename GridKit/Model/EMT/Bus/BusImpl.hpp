/**
 * @file BusImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT bus.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Define one voltage variable per phase.
     *
     * Connected devices add their current injections to the residual of `v`.
     *
     * @param[in] data Number of phases and base voltage.
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(const ModelDataT& data)
      : num_phases_(data.N),
        base_voltage_kv_(data.kv)
    {
      this->setLayout({num_phases_}, {}, {});
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /**
     * @brief One phase of a bus, for the devices that connect to it alone.
     *
     * The system gives it the variable and the residual of that phase.
     *
     * @param[in] bus Bus that owns the voltage.
     * @param[in] phase Phase of `bus`, from 0.
     */
    template <typename scalar_type, typename index_type>
    Bus<scalar_type, index_type>::Bus(const Bus& bus, IdxT phase)
      : num_phases_(1),
        base_voltage_kv_(bus.base_voltage_kv_)
    {
      this->setLayout({num_phases_}, {}, {});
      if (!bus.v_.values.empty())
      {
        v_ = {bus.v_.omega, {bus.v_.values[phase]}};
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::v, InternalVariablesT::v);
    }

    template <typename scalar_type, typename index_type>
    void Bus<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      using InitialValues = typename ModelDataT::InitialValues;
      v_                  = requireInitialValue(data, InitialValues::v, num_phases_);
    }

    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::initialize()
    {
      return v_.initialize(this->y(InternalVariablesT::v), this->yp(InternalVariablesT::v));
    }

    /**
     * @brief Check that the number of phases and base voltage in kV are positive.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks Bus<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("Bus");
      checks.check(num_phases_ > 0, "Number of phases must be positive");
      checks.check(base_voltage_kv_ > ZERO<RealT>, "Base voltage in kV must be positive");
      return checks;
    }

    /**
     * @brief Set the tolerances of the voltages to `rel_tol` times the bus
     *        base voltage.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     *
     * @pre The system has bound this bus.
     */
    template <typename scalar_type, typename index_type>
    int Bus<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      std::ranges::fill(this->absoluteTolerance(InternalVariablesT::v), rel_tol * baseVoltage());
      return 0;
    }
  } // namespace EMT
} // namespace GridKit
