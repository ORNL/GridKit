/**
 * @file VoltageSource.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT voltage source.
 */

#pragma once

#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Source/VoltageSource/VoltageSourceData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Submodels of a `VoltageSource`
    enum class VoltageSourceSubmodels : size_t
    {
      y, ///< Terminal admittance
    };

    /// Polyphase sinusoidal source behind its terminal admittance
    template <typename scalar_type, typename index_type>
    class VoltageSource final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;
      using VectorFitT  = VectorFit<scalar_type, index_type>;

    public:
      using ModelDataT         = VoltageSourceData<RealT, IdxT>;
      using InternalVariablesT = VoltageSourceInternalVariables;
      using BusesT             = VoltageSourceBuses;
      using InputsT            = Utilities::EmptyEnum;
      using OutputsT           = Utilities::EmptyEnum;
      using SubmodelsT         = VoltageSourceSubmodels;

      static constexpr std::string_view CLASS_NAME = VOLTAGESOURCE_MANIFEST.class_name;

      explicit VoltageSource(const ModelDataT& data);

      VectorFitT& submodel(SubmodelsT symbol);

      int                        initialize() override;
      Model::ConfigurationChecks verify() const override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

      int evaluateResidual() override;

      template <typename T>
      void internalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

      template <typename T>
      void externalResidual(const T* y, const T* yp, const T* w, const T* wp, T* f) const;

    private:
      using InitialState = typename ComponentT::InitialState;

      void setInitialValues(const ModelDataT& data);
      int  initializeSignals(std::span<InitialState> state) override;

      InitialValue<RealT> i_;
      InitialValue<RealT> u_;
      InitialValue<RealT> current_;

      IdxT        num_phases_{0};      ///< Number of phases
      IdxT        u_offset_{0};        ///< First local index of `u`
      IdxT        i_offset_{0};        ///< First local index of `i`
      IdxT        bus_offset_{0};      ///< First external value of `bus`
      RealVectorT E_;                  ///< RMS source voltages [V]
      RealVectorT phi_;                ///< Source phase offsets [rad]
      RealT       omega_{ZERO<RealT>}; ///< Source angular frequency [rad/s]
    };
  } // namespace EMT
} // namespace GridKit
