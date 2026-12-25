/**
 * @file LoadRLC.hpp
 * @author Luke Lowery (lukel@tamu.edu)
 * @brief Declaration of an EMT parallel RLC load.
 */

#pragma once

#include <cstddef>
#include <string_view>
#include <vector>

#include <GridKit/Model/EMT/Bus/Bus.hpp>
#include <GridKit/Model/EMT/Component.hpp>
#include <GridKit/Model/EMT/Component/Load/LoadRLC/LoadRLCData.hpp>

namespace GridKit
{
  namespace EMT
  {
    /// Internal variables of a `LoadRLC`
    enum class LoadRLCInternalVariables : size_t
    {
      i_l, ///< Inductor current injection of each phase with an inductor, in phase order [A]
    };

    /// Polyphase load with parallel RLC branches per phase
    template <typename scalar_type, typename index_type>
    class LoadRLC final : public Component<scalar_type, index_type>
    {
      using ComponentT  = Component<scalar_type, index_type>;
      using IdxT        = index_type;
      using RealT       = typename ComponentT::RealT;
      using RealVectorT = typename ComponentT::RealVectorT;

    public:
      using ModelDataT            = LoadRLCData<RealT, IdxT>;
      using InternalVariablesT    = LoadRLCInternalVariables;
      using BusesT                = LoadRLCBuses;
      using SignalInputsT         = Utilities::EmptyEnum;
      using SignalOutputsT        = Utilities::EmptyEnum;
      using MonitorableVariablesT = LoadRLCMonitorableVariables;

      static constexpr const auto&      MANIFEST   = LOADRLC_MANIFEST;
      static constexpr std::string_view CLASS_NAME = MANIFEST.class_name;

      explicit LoadRLC(const ModelDataT& data);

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

      template <typename T>
      T current(IdxT phase, const T* y, const T* v, const T* vp) const;

      InitialValue<RealT> i_;

      IdxT              num_phases_{0};      ///< Number of phases
      IdxT              bus_offset_{0};      ///< First external value of `bus`
      IdxT              i_l_offset_{0};      ///< First local index of `i_l`
      RealVectorT       G_;                  ///< Conductance by phase, zero without a resistor [S]
      RealVectorT       L_;                  ///< Inductance by phase, zero without an inductor [H]
      RealVectorT       C_;                  ///< Capacitance by phase, zero without a capacitor [F]
      std::vector<IdxT> i_l_;                ///< Entry of `i_l` by phase, or INVALID_INDEX without an inductor
      bool              sizes_valid_{true};  ///< Whether each supplied array has one entry per phase
      bool              values_valid_{true}; ///< Whether each entry of R, L and C is positive and finite
    };
  } // namespace EMT
} // namespace GridKit
