/**
 * @file LoadZ.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT impedance load.
 */

#pragma once

#include <array>
#include <cstddef>
#include <string_view>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadZ/LoadZData.hpp>
#include <GridKit/Model/EMT/Operators/Rational/VectorFit/VectorFit.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LoadZ`
    enum class LoadZInternalVariables : size_t
    {
      i, ///< Current injected into each bus phase [A]
      z, ///< Memory states of the impedance
    };

    /// Polyphase impedance load
    template <typename scalar_type, typename index_type>
    class LoadZ final : public Component<scalar_type, index_type>
    {
      using ComponentT = Component<scalar_type, index_type>;
      using IdxT       = index_type;
      using RealT      = typename ComponentT::RealT;
      using VectorFitT = VectorFit<RealT, IdxT>;

    public:
      using ModelDataT            = LoadZData<RealT, IdxT>;
      using InternalVariablesT    = LoadZInternalVariables;
      using BusesT                = LoadZBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = LoadZSignalOutputs;
      using MonitorableVariablesT = LoadZMonitorableVariables;

      static constexpr const auto&      MANIFEST   = LOADZ_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;
      static constexpr std::array       SIGNAL_OUTPUTS{InternalVariablesT::i};

      explicit LoadZ(const ModelDataT& data);

      Model::ConfigurationChecks verify() const override;
      int                        initialize() override;
      int                        tagDifferentiable() override;
      int                        setAbsoluteTolerance(RealT rel_tol) override;
      int                        allocate() override;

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
      InitialValue<RealT> q_;

      VectorFitT z_;             ///< Impedance
      IdxT       num_phases_{0}; ///< Number of phases
      IdxT       i_offset_{0};   ///< First local index of `i`
      IdxT       z_offset_{0};   ///< First local index of `z`
      IdxT       bus_offset_{0}; ///< First external value of `bus`
    };
  } // namespace EMT
} // namespace GridKit
