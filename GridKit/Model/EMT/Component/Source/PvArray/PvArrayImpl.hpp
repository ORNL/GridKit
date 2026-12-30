/**
 * @file PvArrayImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT photovoltaic array.
 *
 * The model equations are in the `README.md` of this directory.
 */

#pragma once

#include <algorithm>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/DataReader.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>
#include <GridKit/Model/VariableMonitorImpl.hpp>
#include <GridKit/Utilities/Logger/Logger.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Constructor for a photovoltaic array
     *
     * System sizes:
     * - Number of equations = 1
     * - Number of independent variables = 1
     */
    template <typename scalar_type, typename index_type>
    PvArray<scalar_type, index_type>::PvArray(const ModelDataT& data)
    {
      this->size_   = Utilities::enum_size<InternalVariablesT>();
      this->w_size_ = Utilities::enum_size<ExternalVariablesT>();
      this->h_size_ = Utilities::enum_size<CouplingTermsT>();

      this->buses_[PvArrayBuses::vpos]               = {.voltage = VPOS, .current = IPOS};
      this->buses_[PvArrayBuses::vneg]               = {.voltage = VNEG, .current = INEG};
      this->inputs_[PvArraySignalInputs::irradiance] = {IRRADIANCE, 1};
      this->outputs_[PvArraySignalOutputs::i]        = {I, 1};

      initializeParameters(data);
      setDerivedParameters();
      if (!data.monitored_variables.empty())
      {
        monitor_ = std::make_unique<MonitorT>(data);
        initializeMonitor();
      }
    }

    template <typename scalar_type, typename index_type>
    PvArray<scalar_type, index_type>::~PvArray() = default;

    template <typename scalar_type, typename index_type>
    void PvArray<scalar_type, index_type>::initializeParameters(const ModelDataT& data)
    {
      using ParameterT    = typename ModelDataT::Parameters;
      using InitialValueT = typename ModelDataT::InitialValues;

      const Model::ParameterReader reader(data, "PvArray");

      V_ = reader.readReals(ParameterT::V).value_or(V_);
      I_ = reader.readReals(ParameterT::I).value_or(I_);

      if (!data.initial_values.empty())
      {
        irradiance_ = requireInitialReal(data, InitialValueT::irradiance);
        i_          = requireInitialReal(data, InitialValueT::i);
      }
    }

    template <typename scalar_type, typename index_type>
    void PvArray<scalar_type, index_type>::setDerivedParameters()
    {
      if (V_.size() != POINTS || I_.size() != POINTS)
      {
        return;
      }

      for (size_t k = 0; k < m_.size(); ++k)
      {
        m_[k] = (I_[k + 1] - I_[k]) / (V_[k + 1] - V_[k]);
      }
    }

    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks PvArray<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("PvArray");
      bus_ports_.verify(checks, {1, 1});
      checks.check(V_.size() == POINTS && V_.front() == ZERO<RealT> && std::ranges::adjacent_find(V_, std::greater_equal{}) == V_.end(), "V must have five values that increase from zero");
      checks.check(I_.size() == POINTS && I_.front() > ZERO<RealT> && I_.back() == ZERO<RealT> && std::ranges::is_sorted(I_, std::greater{}), "I must have five values that do not increase, from a positive one to zero");
      return checks;
    }

    /// Initialize the current, which is constant at a constant irradiance.
    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::initialize()
    {
      if (irradiance_ < ZERO<RealT>)
      {
        Log::error() << "PvArray: irradiance must be nonnegative\n";
        return 1;
      }

      yp_.setToZero();
      w_.getData()[IRRADIANCE] = irradiance_;
      y_.getData()[I]          = i_;

      return 0;
    }

    /// Set the tolerance from the short-circuit current.
    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      return abs_tol_.setToConst(rel_tol * I_.front());
    }

    /// Internal residual
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int PvArray<scalar_type, index_type>::evaluateInternalResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, const value_type* w, value_type* f) const
    {
      const value_type v = w[VPOS] - w[VNEG];

      // The segments of the curve meet in smooth corners
      value_type i = I_[0] + m_[0] * v;
#pragma clang loop unroll(full)
      for (size_t k = 1; k < POINTS - 1; ++k)
      {
        i += (m_[k] - m_[k - 1]) * V_[POINTS - 1] * Math::ramp((v - V_[k]) / V_[POINTS - 1]);
      }

      f[I] = -y[I] + w[IRRADIANCE] * i;

      return 0;
    }

    /// Coupling residual, the terminal currents
    template <typename scalar_type, typename index_type>
    template <typename value_type>
    [[gnu::always_inline]] inline int PvArray<scalar_type, index_type>::evaluateCouplingResidual(
        const value_type* y, [[maybe_unused]] const value_type* yp, [[maybe_unused]] const value_type* w, value_type* h) const
    {
      h[IPOS] = y[I];
      h[INEG] = -y[I];
      return 0;
    }

    template <typename scalar_type, typename index_type>
    const Model::VariableMonitorBase* PvArray<scalar_type, index_type>::getMonitor() const
    {
      return monitor_.get();
    }

    template <typename scalar_type, typename index_type>
    void PvArray<scalar_type, index_type>::initializeMonitor()
    {
      using VariableT = typename ModelDataT::MonitorableVariables;

      monitor_->set(VariableT::i, [this]
                    { return y_.getData()[I]; });
    }
  } // namespace EMT
} // namespace GridKit
