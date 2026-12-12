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

#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZ.hpp>
#include <GridKit/Model/EMT/ComponentImpl.hpp>

namespace GridKit
{
  namespace EMT
  {
    /**
     * @brief Construct an impedance load with `N` phases.
     *
     * Layout: internal variable `i` of size `N`, bus `bus` of size `N`.
     * Submodel `z` reads `i` as its input, and its output is added to the
     * residual of `i`.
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

      // An impedance that is not N by N does not connect, which `verify` reports
      auto& z = this->template addSubmodel<VectorFitT>(LoadZSubmodels::z, data.Z);
      z.connectInput(VectorFitInputs::u, *this, current);
      z.connectOutput(VectorFitOutputs::y, *this, current);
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
     * @brief Check that `N` is positive and that the impedance is `N` by `N`.
     *
     * @return The failed checks.
     */
    template <typename scalar_type, typename index_type>
    Model::ConfigurationChecks LoadZ<scalar_type, index_type>::verify() const
    {
      Model::ConfigurationChecks checks("LoadZ");
      checks.check(num_phases_ > 0, "N must be positive");

      const auto& z = ComponentT::template submodel<VectorFitT>(LoadZSubmodels::z);
      checks.check(z.numOutputs() == num_phases_ && z.numInputs() == num_phases_, "Z must be N by N");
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
