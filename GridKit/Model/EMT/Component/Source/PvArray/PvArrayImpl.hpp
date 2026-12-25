/**
 * @file PvArrayImpl.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Definition of an EMT photovoltaic array.
 *
 * The model equations are in the `README.md` of this directory, and the
 * kernel arguments are defined in `ComponentImpl.hpp`.
 */

#pragma once

#include <cmath>
#include <type_traits>

#include <GridKit/CommonMath.hpp>
#include <GridKit/Model/EMT/Component/Source/PvArray/PvArray.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct an array from the points of its curve.
     *
     * @param[in] data Voltage and current of each point.
     */
    template <typename scalar_type, typename index_type>
    PvArray<scalar_type, index_type>::PvArray(const ModelDataT& data)
      : ComponentT(std::type_identity<PvArray>{}),
        isc_(data.I.front()),
        voc_(data.V.back())
    {
      increasing_ = data.V.front() == ZERO<RealT> && data.I.front() > ZERO<RealT> && data.I.back() == ZERO<RealT>;
      std::array<RealT, ModelDataT::POINTS - 1> slope;
      for (size_t segment = 0; segment < slope.size(); ++segment)
      {
        const RealT dv = data.V[segment + 1] - data.V[segment];
        const RealT di = data.I[segment + 1] - data.I[segment];
        increasing_    = increasing_ && dv > ZERO<RealT> && di <= ZERO<RealT>;
        slope[segment] = di / dv;
      }
      slope_ = slope.front();
      for (size_t corner = 0; corner < CORNERS; ++corner)
      {
        v_[corner]    = data.V[corner + 1];
        bend_[corner] = slope[corner + 1] - slope[corner];
      }
      initializeMonitor();

      if (!data.initial_values.empty())
      {
        setInitialValues(data);
      }
    }

    /// Bind each monitor to its value
    template <typename scalar_type, typename index_type>
    void PvArray<scalar_type, index_type>::initializeMonitor()
    {
      this->setMonitor(MonitorableVariablesT::i, InternalVariablesT::i);
    }

    template <typename scalar_type, typename index_type>
    void PvArray<scalar_type, index_type>::setInitialValues(const ModelDataT& data)
    {
      irradiance_ = requireInitialScalar(data, ModelDataT::InitialValues::irradiance);
      i_          = requireInitialScalar(data, ModelDataT::InitialValues::i);
    }

    /**
     * @brief Check that the curve falls from short circuit to open circuit.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks PvArray<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("PvArray");
      checks.check(increasing_, "V must increase from zero, and I must not increase and must end at zero");
      return checks;
    }

    /**
     * @brief Set the current.
     *
     * @return 0 on success, 1 if the irradiance is negative.
     */
    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::initialize()
    {
      if (irradiance_ < ZERO<RealT>)
      {
        Log::error() << this->id() << ": irradiance must be nonnegative\n";
        return 1;
      }
      this->y(InternalVariablesT::i)[0] = i_;
      return 0;
    }

    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::checkInitialState(std::span<InitialState> state)
    {
      const auto& vpos = this->connectedBus(BusesT::vpos);
      const auto& vneg = this->connectedBus(BusesT::vneg);

      state[this->residualIndex(InternalVariablesT::i)].scale = isc_;
      state[vpos.balance()].addCurrent(i_, ZERO<RealT>);
      state[vneg.balance()].addCurrent(-i_, ZERO<RealT>);
      return 0;
    }

    /**
     * @brief Set the tolerance to `rel_tol` times the short-circuit current.
     *
     * @param[in] rel_tol Relative tolerance of the integrator.
     * @return 0.
     */
    template <typename scalar_type, typename index_type>
    int PvArray<scalar_type, index_type>::setAbsoluteTolerance(RealT rel_tol)
    {
      this->absoluteTolerance(InternalVariablesT::i)[0] = rel_tol * isc_;
      return 0;
    }

    /**
     * @brief Current of the curve, whose segments meet in smooth corners.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] v Terminal voltage [V].
     * @return Current at the irradiance of the curve [A].
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] T PvArray<scalar_type, index_type>::current(T v) const
    {
      T i = isc_ + slope_ * v;
#pragma clang loop unroll(full)
      for (size_t corner = 0; corner < CORNERS; ++corner)
      {
        i += bend_[corner] * voc_ * Math::ramp((v - v_[corner]) / voc_);
      }
      return i;
    }

    /**
     * @brief Write the residual of the current.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in PvArrayInternalVariables order.
     * @param[in] yp,wp Unused.
     * @param[in] w Terminal voltages, in PvArrayBuses order, then `irradiance`.
     * @param[out] f Internal residuals, at the indices of `y`.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    PvArray<scalar_type, index_type>::internalResidual(const T* y, const T*, const T* w, const T*, T* f) const
    {
      f[I] = -y[I] + w[IRRADIANCE] * current(w[VPOS] - w[VNEG]);
    }

    /**
     * @brief Write the current to the residuals of the terminal voltages.
     *
     * @tparam T Scalar type of the kernel.
     * @param[in] y Internal values, in PvArrayInternalVariables order.
     * @param[in] yp,w,wp Unused.
     * @param[out] f External residuals, in PvArrayBuses order.
     */
    template <typename scalar_type, typename index_type>
    template <typename T>
    [[gnu::always_inline]] void
    PvArray<scalar_type, index_type>::externalResidual(const T* y, const T*, const T*, const T*, T* f) const
    {
      f[VPOS] = y[I];
      f[VNEG] = -y[I];
    }
  } // namespace EMT
} // namespace GridKit
