/**
 * @file VoltageSource.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT sinusoidal voltage source.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `VoltageSource`
    enum class VoltageSourceInternalVariables : size_t
    {
      u, ///< Branch voltage e - v [V]
      i, ///< Current injected into each bus phase [A]
      y, ///< Memory states of the terminal admittance
    };

    /// Polyphase sinusoidal source behind its terminal admittance
    template <typename scalar_type, typename index_type>
    class VoltageSource final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;
      using VectorFitT  = VectorFit<RealT, IdxT>;

    public:
      using ModelDataT            = VoltageSourceData<RealT, IdxT>;
      using InternalVariablesT    = VoltageSourceInternalVariables;
      using BusesT                = VoltageSourceBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = VoltageSourceMonitorableVariables;

      static constexpr const auto&      MANIFEST   = VOLTAGESOURCE_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      explicit VoltageSource(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;
      int                        evaluateResidual() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;
      int checkInitialState(std::span<InitialState> state) override;

      void initializeMonitor();
      void setInitialValues(const ModelDataT& data);

      InitialValue<RealT> i_;
      InitialValue<RealT> u_; ///< Branch voltage at the bus and source voltages

      VectorFitT  admittance_;         ///< Terminal admittance
      IdxT        num_phases_{0};      ///< Number of phases
      RealVectorT E_;                  ///< RMS source voltages [V]
      RealVectorT phi_;                ///< Source phase offsets [rad]
      RealT       omega_{ZERO<RealT>}; ///< Source angular frequency [rad/s]

      IdxT u_offset_{0};   ///< First local index of `u`
      IdxT i_offset_{0};   ///< First local index of `i`
      IdxT y_offset_{0};   ///< First local index of `y`
      IdxT bus_offset_{0}; ///< First external value of `bus`
    };
  } // namespace EMT
} // namespace GridKit
